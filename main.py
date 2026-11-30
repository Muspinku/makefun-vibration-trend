"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input) with
keys "timestamps" (elapsed days, strictly increasing) and "values" (positive
amplitudes), and writes one JSON line per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output) with keys "label" and "onset_time".

Method (all in log space, so level changes are ratios):
  1. Drop low "floor" readings logged while the sensor is inactive: the
     lowest cluster of log-values, split off at the lowest large log gap,
     when it interleaves with the active readings in time or sits far
     below them in level.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data no matter the shape.
  3. Drop isolated sensor glitches (a reading far from both its preceding
     and following neighbours while those neighbours agree).
  4. Build a binned-median profile of the clean series and compare the
     early level, the late level and the peak: a peak well above both ends
     that recovers is a spike; a late level well above the early one that
     keeps rising is a sustained rise; one that flattens is a step; none
     of those is no change.
  5. A clear upward departure confined to the last 2-5 readings, starting
     under 7 days before the end, is rule C insufficient_data.
  6. Onset is the midpoint between the last at-baseline reading and the
     first reading that departs from the pre-change baseline and stays
     departed, searched around the coarse change found in the profile.
Only the Python 3.13 standard library is used. Deterministic: no clock,
no randomness, so two runs write identical bytes.
"""

import bisect
import json
import math
import os
import sys
from statistics import median

# Log-space (natural log) thresholds.
GAP_FLOOR = 0.30        # smallest log gap that can split off a floor cluster
RATIO_FLOOR = 0.15      # floor median must be below this fraction of active
GLITCH_DEV = 0.40       # log distance from both neighbours that marks a glitch
ONSET_MIN = 0.10        # smallest log departure counted as a change onset


def _mad_sigma(xs):
    """Robust sigma of a list via the median absolute deviation."""
    if not xs:
        return 0.0
    m = median(xs)
    return 1.4826 * median([abs(x - m) for x in xs])


def remove_floor(ts, ys):
    """Drop inactive floor readings. ts/ys are parallel lists (log values).

    Returns the kept (ts, ys). Repeats while a lowest log-gap split looks
    like a floor cluster: it either interleaves with the active readings
    in time, or its median level is far below the active median.
    """
    ts = list(ts)
    ys = list(ys)
    for _ in range(3):
        n = len(ys)
        if n < 4:
            break
        order = sorted(range(n), key=lambda i: ys[i])
        sy = [ys[i] for i in order]
        cut = -1
        for i in range(n - 1):
            if sy[i + 1] - sy[i] > GAP_FLOOR:
                cut = i
                break
        if cut < 0:
            break
        low_idx = set(order[: cut + 1])
        low_t = [ts[i] for i in low_idx]
        high_t = [ts[i] for i in range(n) if i not in low_idx]
        low_y = [ys[i] for i in low_idx]
        high_y = [ys[i] for i in range(n) if i not in low_idx]
        # (a) interleaving: floor readings sit among active ones in time,
        # with several of each inside their shared time range (a split
        # that merely puts one or two high outliers above the whole series
        # has no shared range and is not a floor split)
        lo_t, hi_t = max(min(low_t), min(high_t)), min(max(low_t), max(high_t))
        n_low_in = sum(1 for t in low_t if lo_t <= t <= hi_t)
        n_high_in = sum(1 for t in high_t if lo_t <= t <= hi_t)
        inter = n_low_in >= 3 and n_high_in >= 3
        # (b) far below in level
        far_below = median(low_y) < math.log(RATIO_FLOOR) + median(high_y)
        # (c) the upper cluster must be a real active group, not one or two
        # high outliers: at least 5 readings spanning at least 2 days
        high_ok = (len(high_t) >= 5
                   and (max(high_t) - min(high_t)) >= 2.0)
        frac = len(low_idx) / n
        if not (high_ok and ((inter and frac <= 0.75) or far_below)):
            break
        keep = [i for i in range(n) if i not in low_idx]
        ts = [ts[i] for i in keep]
        ys = [ys[i] for i in keep]
    return ts, ys


def remove_glitches(ts, ys):
    """Drop isolated readings far from both neighbours (log space)."""
    n = len(ys)
    keep = [True] * n
    for i in range(n):
        prev = ys[max(0, i - 3):i]
        nxt = ys[i + 1:i + 4]
        if len(prev) >= 2 and len(nxt) >= 2:
            pm = median(prev)
            nm = median(nxt)
            if (abs(ys[i] - pm) > GLITCH_DEV and abs(ys[i] - nm) > GLITCH_DEV
                    and abs(pm - nm) < GLITCH_DEV):
                keep[i] = False
    return [t for t, k in zip(ts, keep) if k], [y for y, k in zip(ys, keep) if k]


def _pct(xs, q):
    """q-th percentile (0..1) of a non-empty list, deterministic."""
    s = sorted(xs)
    if len(s) == 1:
        return s[0]
    return s[min(len(s) - 1, int(q * (len(s) - 1)))]


def binned_profile(ts, ys, nbins=20):
    """Time-binned medians of the clean series.

    Returns (centers, medians, width, sigma_read) using only non-empty bins.
    """
    t0, t1 = ts[0], ts[-1]
    span = t1 - t0
    width = span / nbins if span > 0 else 1.0
    buckets = [[] for _ in range(nbins)]
    for t, y in zip(ts, ys):
        j = int((t - t0) / width)
        if j >= nbins:
            j = nbins - 1
        buckets[j].append(y)
    centers, meds = [], []
    bin_mads = []
    for j, b in enumerate(buckets):
        if not b:
            continue
        centers.append(t0 + (j + 0.5) * width)
        meds.append(median(b))
        if len(b) >= 3:
            bin_mads.append(_mad_sigma(b))
    sigma_read = median(bin_mads) if bin_mads else _mad_sigma(ys)
    return centers, meds, width, sigma_read


def find_onset(ts, ys, win_lo, win_hi, base_end, verify_days=10.0):
    """First sustained departure from the pre-change baseline in a window.

    base_end: readings before this time define the baseline. Two stages:
    a low trigger (baseline + max(0.10, 1 sigma)) that the readings over
    the next 3 days must also clear on median, then a verification that
    the readings over the next verify_days days sit above a higher line
    (baseline + max(0.12, 1.25 sigma)). The windows are in DAYS, not
    reading counts: with dense sampling a count window never leaves one
    operating-level block, while a time window outlasts it. The trigger
    reading itself is NOT part of either median: a lone high reading
    (one bounce at a recurring operating level) must be rejected by the
    readings that follow it, and including it would let it vote for
    itself. But a window is extended in time until it holds enough
    readings to take a median of (3 for the first stage, 2 for the
    verification), so a sparse stretch with one stray low reading cannot
    poison a two-value median, and a gap right after the trigger falls
    back to the next few readings by index. The low trigger catches the
    first departing readings; the verification rejects a run of readings
    at a recurring high operating level, which never climbs past the
    higher line for a whole verify_days window. Returns the onset time,
    or None when nothing departs inside the window.
    """
    base = [y for t, y in zip(ts, ys) if t < base_end]
    if len(base) < 3:
        base = ys[: max(3, len(ys) // 4)]
    level = median(base)
    sig = _mad_sigma(base)
    thr1 = level + max(0.10, 1.0 * sig)
    thr2 = level + max(0.12, 1.25 * sig)

    def after(i, days, min_n, extra_days):
        """Readings after i within `days`, extended up to
        days + extra_days until at least min_n are found. Binary search
        on the sorted timestamps, so this is O(window), not O(n): with
        dense sampling there can be thousands of trigger candidates and
        a full-list scan per candidate would blow the time cap."""
        t0 = ts[i]
        end = bisect.bisect_right(ts, t0 + days, i + 1)
        if end - (i + 1) < min_n:
            end = bisect.bisect_right(ts, t0 + days + extra_days, i + 1)
        return ys[i + 1:end]

    idx = [i for i, t in enumerate(ts) if win_lo <= t <= win_hi]
    for pos, i in enumerate(idx):
        if ys[i] <= thr1:
            continue
        t0 = ts[i]
        nxt1 = after(i, 3.0, 3, 4.0)
        if not nxt1:
            nxt1 = ys[i + 1:i + 4]
        if median(nxt1) <= thr1:
            continue
        nxt2 = after(i, verify_days, 2, 3.0)
        if not nxt2:
            nxt2 = ys[i + 1:i + 7]
        if median(nxt2) > thr2:
            prev_t = ts[i - 1] if i > 0 else ts[i]
            return 0.5 * (prev_t + ts[i])
    return None


def classify(ts, ys):
    """Full pipeline on the raw (time, log-value) series. Returns (label, onset)."""
    dbg = os.environ.get("VIB_DEBUG")
    # 1. floor readings out (glitches still in: rules A/B count them)
    ats, ays = remove_floor(ts, ys)
    if dbg:
        print(f"  floor: n {len(ts)} -> active {len(ats)}")
    # 2. rules A and B take precedence over any shape
    if len(ats) < 15 or (ats[-1] - ats[0]) < 14.0:
        if dbg:
            print(f"  -> insufficient via A/B: n={len(ats)} span={ats[-1] - ats[0] if ats else 0:.1f}")
        return "insufficient_data", None
    # 3. glitches out
    cts, cys = remove_glitches(ats, ays)
    if dbg:
        print(f"  glitch: active {len(ats)} -> clean {len(cts)}")
    if len(cts) < 15 or (cts[-1] - cts[0]) < 14.0:
        return "insufficient_data", None

    centers, meds, width, sig_read = binned_profile(cts, cys)
    nb = len(meds)
    if dbg:
        print(f"  bins: n={nb} width={width:.2f} sig_read={sig_read:.3f}")
        print("  meds:", [round(m, 3) for m in meds])
    t0, t1 = cts[0], cts[-1]
    span = t1 - t0
    if nb < 4:
        # too few bins: fall back to raw quarters
        half = max(1, len(cys) // 4)
        early = _pct(cys[:half], 0.25)
        late = median(cys[-half:])
        peak = max(cys)
        sig_bin = max(0.02, 1.2533 * sig_read / math.sqrt(max(1, half)))
    else:
        # early level: low quartile of the raw readings in the first third
        # (a median of binned medians is dragged by one small noisy bin,
        # and a restart transient inflates one early bin; the low quartile
        # stays at the true baseline while any confirmable change still
        # leaves at least a quarter of first-third readings pre-change).
        # late level: median of the bin medians in the last 15% of span.
        first_raw = [y for t, y in zip(cts, cys) if t <= t0 + span / 3.0]
        last = [m for c, m in zip(centers, meds) if c >= t1 - 0.15 * span]
        if len(first_raw) < 3:
            first_raw = cys[: max(3, len(cys) // 4)]
        if len(last) < 2:
            last = meds[-2:]
        early = _pct(first_raw, 0.25)
        late = median(last)
        peak = max(meds)
        # noise scale of the profile: the bin medians bounce more than the
        # within-bin scatter (noise is correlated over time), so measure it
        # from the first differences of the bin medians, robust to the one
        # big jump a change makes.
        diffs = [meds[j + 1] - meds[j] for j in range(nb - 1)]
        sig_bin = max(0.02, _mad_sigma(diffs) / math.sqrt(2.0))

    thr = max(0.12, 3.0 * sig_bin)
    change = (late - early) >= thr or (peak - early) >= max(0.18, 4.0 * sig_bin)
    small_o = None
    if not change and (late - early) >= 0.10:
        # Small but abrupt change: a step too small for the profile noise
        # scale. Test every bin boundary as a split of the raw readings:
        # the post-split median must sit clearly above the pre-split one
        # (a median-shift z-test), and the jump must be local to the split
        # (a gradual drift shifts the medians without any local jump, and
        # an operating-level bounce jumps locally without shifting the
        # medians). Both halves of the test must pass.
        for j in range(1, nb):
            t_split = centers[j] - width / 2.0
            pre = [y for t, y in zip(cts, cys) if t < t_split]
            post = [y for t, y in zip(cts, cys) if t >= t_split]
            if len(pre) < 15 or len(post) < 15:
                continue
            shift = median(post) - median(pre)
            if shift < 0.10:
                continue
            # standard error of the difference of the two medians, from
            # each side's own spread (a pooled spread would be inflated by
            # the very step being tested)
            se = 1.2533 * math.sqrt(
                _mad_sigma(pre) ** 2 / len(pre)
                + _mad_sigma(post) ** 2 / len(post))
            if shift < 3.0 * se:
                continue
            k = 0
            for t in cts:
                if t < t_split:
                    k += 1
            # eight readings a side: enough to average out the recurring
            # operating levels, which flip every few days and would
            # dominate a five-reading window
            pre_local = cys[max(0, k - 8):k]
            post_local = cys[k:k + 8]
            if len(pre_local) < 5 or len(post_local) < 5:
                continue
            if median(post_local) - median(pre_local) < 0.7 * shift:
                continue
            change = True
            small_o = j
            break
    if dbg:
        print(f"  early={early:.3f} late={late:.3f} peak={peak:.3f} sig_bin={sig_bin:.3f} thr={thr:.3f} change={change}")

    onset = None
    label = None
    if change:
        p = meds.index(peak)
        # spike? peak well above the late level, with a sustained elevation
        drop = peak - late
        thr_spike = max(0.18, 4.0 * sig_bin)
        if drop > max(0.20, 3.0 * sig_bin):
            # walk back from the peak bin to where the elevation starts
            s = p
            while s > 0 and meds[s - 1] > early + thr_spike:
                s -= 1
            # the elevation itself must be multi-day in the raw readings
            elev = [t for t, y in zip(cts, cys)
                    if centers[s] - width <= t <= centers[p] + width
                    and y > early + thr_spike]
            if elev and (elev[-1] - elev[0]) >= 2.0:
                win_lo = centers[s] - width
                win_hi = centers[p] + width
                # a spike's elevation lasts only a few days, so verify over
                # a short window (a long one would reach the recovery and
                # dilute the median below the line)
                onset = find_onset(cts, cys, win_lo, win_hi, win_lo,
                                   verify_days=2.5)
                if onset is not None:
                    # recovery: late level close to the pre-spike baseline
                    pre = [y for t, y in zip(cts, cys) if t < onset]
                    base_pre = median(pre) if len(pre) >= 3 else early
                    if (late - base_pre) < 0.40:
                        label = "spike_recovery"
                    onset = None if label is None else onset
        if label is None:
            # step / rise: coarse onset = first bin clearly above the early
            # level whose following bins stay elevated (a single bouncing
            # bin from recurring operating levels does not count)
            o = small_o
            if o is None:
                for j, m in enumerate(meds):
                    if m <= early + thr:
                        continue
                    foll = meds[j + 1:j + 3]
                    if foll and median(foll) > early + thr:
                        o = j
                        break
                    if not foll and j == nb - 1:
                        o = j
                        break
            if o is None:
                o = p
            win_lo = centers[o] - 3.0 * width
            win_hi = centers[o] + 2.0 * width
            onset = find_onset(cts, cys, win_lo, win_hi, win_lo)
            if onset is None:
                onset = centers[o]
            # step vs sustained rise: still climbing after the onset bin?
            # (the onset bin itself holds the transition, so skip it)
            post = meds[o + 1:]
            if len(post) >= 3:
                third = max(1, len(post) // 3)
                first_third = median(post[:third])
                last_third = median(post[-third:])
                if last_third - first_third > max(0.20, 2.0 * sig_bin):
                    label = "sustained_rise"
                else:
                    label = "step_stable"
            else:
                label = "step_stable" if (late - early) < (peak - early) else "sustained_rise"

        if label == "step_stable" and (late - early) < 0.35 and small_o is None:
            # A modest step found by the main profile test must fit a
            # two-level model clearly better than a straight line; a
            # gradual drift fits the line and is no_change, however large
            # late-minus-early looks. (Steps found by the small-change
            # path skip this: that path already proved the step on the
            # raw readings, and the binned profile is too noisy to
            # re-litigate a step barely bigger than the bin bounce.)
            n = len(centers)
            mx = sum(centers) / n
            my = sum(meds) / n
            sxx = sum((c - mx) ** 2 for c in centers)
            sxy = sum((c - mx) * (m - my) for c, m in zip(centers, meds))
            slope = sxy / sxx if sxx > 0 else 0.0
            rms_lin = math.sqrt(
                sum((m - (my + slope * (c - mx))) ** 2
                    for c, m in zip(centers, meds)) / n)
            best_step = None
            for j in range(1, n):
                lo = median(meds[:j])
                hi = median(meds[j:])
                rms = math.sqrt(
                    (sum((m - lo) ** 2 for m in meds[:j])
                     + sum((m - hi) ** 2 for m in meds[j:])) / n)
                if best_step is None or rms < best_step:
                    best_step = rms
            if best_step is not None and best_step > 0.9 * rms_lin:
                label = None
                onset = None

        # confirmation: enough readings on both sides of the onset
        ok = False
        if onset is not None:
            pre = [t for t in cts if t < onset]
            post = [t for t in cts if t >= onset]
            ok = (len(pre) >= 6 and len(post) >= 7
                  and (pre[-1] - pre[0]) >= 10.0 and (post[-1] - post[0]) >= 14.0)
            if label == "spike_recovery":
                ok = ok and (peak - early) >= max(0.18, 4.0 * sig_bin)
        if dbg:
            print(f"  label={label} onset={onset} ok={ok}")
        if not ok:
            if dbg:
                print(f"  -> confirmation failed, falling to rule C / no_change")
            label = None
            onset = None

    if label is None:
        # rule C: clear upward departure confined to the last 2-5 readings
        base_ys = cys[:-5] if len(cys) > 10 else cys
        base_level = median(base_ys)
        base_sig = _mad_sigma(base_ys)
        tail_thr = base_level + max(0.25, 2.5 * base_sig)
        k = 0
        for y in reversed(cys):
            if y > tail_thr:
                k += 1
            else:
                break
        if 2 <= k <= 5:
            t_first = cts[-k]
            pre_t = [t for t in ats if t < t_first]
            if dbg:
                print(f"  rule C check: k={k} t_first={t_first:.2f} t_last={ats[-1]:.2f} pre_n={len(pre_t)}")
            if len(pre_t) >= 6 and (pre_t[-1] - pre_t[0]) >= 10.0:
                mid = 0.5 * (pre_t[-1] + t_first)
                if (ats[-1] - mid) < 7.0:
                    # not a return to an earlier high regime
                    tail_med = median(cys[-k:])
                    earlier_peak = max(meds[:-1]) if len(meds) > 1 else base_level
                    # not a restart transient: one that follows a real
                    # inactive stretch (several floor readings in a row
                    # right before the tail), not a lone floor blip among
                    # active readings
                    restart = False
                    before = [(t, y) for t, y in zip(ts, ys) if t < t_first]
                    last3 = before[-3:]
                    if len(last3) == 3 and all(
                            y < base_level - 1.0 for _, y in last3):
                        restart = True
                    if dbg:
                        print(f"  rule C: mid={mid:.2f} last-mid={ats[-1] - mid:.2f} tail_med={tail_med:.3f} earlier_peak={earlier_peak:.3f} restart={restart}")
                    if (tail_med > earlier_peak + max(0.10, 2.0 * sig_bin)
                            and not restart):
                        return "insufficient_data", None
        return "no_change", None

    onset = min(max(onset, ts[0]), ts[-1])
    return label, round(onset, 4)


def solve_case(data):
    ts = [float(x) for x in data["timestamps"]]
    vs = [float(x) for x in data["values"]]
    # Fail-fast on malformed input (the kit guarantees valid cases, so
    # this never fires on real input — it guards against silent garbage).
    if len(ts) != len(vs):
        raise ValueError("timestamps and values must have equal length")
    if any(v <= 0 for v in vs):
        raise ValueError("values must be positive amplitudes")
    if any(b <= a for a, b in zip(ts, ts[1:])):
        raise ValueError("timestamps must be strictly increasing")
    ys = [math.log(v) if v > 0 else -30.0 for v in vs]
    label, onset = classify(ts, ys)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    except OSError:
        names = []
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        ans = solve_case(data)
        # Parent verification log (stderr only — never touches /output).
        print(f"{stem}: n={len(data['timestamps'])} label={ans['label']} "
              f"onset={ans['onset_time']}", file=sys.stderr)
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(ans) + "\n")


if __name__ == "__main__":
    main()
