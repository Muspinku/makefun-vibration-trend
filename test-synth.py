#!/usr/bin/env python3
"""Synthetic stress tests for vibration-trend main.py.

Mimics the kit generator's observed patterns: lognormal noise, two
operating levels, weekly cycle, floor readings (inactive), isolated
glitches, restart transients, gaps, and a dense end cluster. Each case
names the expected label; the checker is run the same way as the dev
tests (label + onset within the bracket +-4 days is checked by hand here
via the reference onset we construct).
"""
import json, math, os, random, subprocess, sys

PY = os.path.expanduser("~/workspace/tools/cpython-3.13.18/python/bin/python3.13")
MAIN = os.path.expanduser("~/workspace/goals/makefun-token-radar/builds/vibration-trend/main.py")
TMP = "/tmp/vib-synth"


def gen(seed, span=90.0, n=90, base=2.0, shape=None, floor_frac=0.15,
        gap=None, end_cluster=8):
    """shape: list of (t_start, t_end, level_fn) segments; level_fn(t)->mult.
    Returns (ts, vs, onset_or_None)."""
    rng = random.Random(seed)
    ts = []
    t = 0.0
    while t < span:
        ts.append(round(t, 4))
        t += rng.uniform(0.4, 1.6)
    # dense end cluster
    for _ in range(end_cluster):
        ts.append(round(span - rng.uniform(0.0, 0.15), 4))
    ts = sorted(set(ts))
    if gap:
        g0, g1 = gap
        ts = [x for x in ts if not (g0 <= x < g1)]
    vs = []
    for x in ts:
        mult = 1.0
        if shape:
            for (a, b, fn) in shape:
                if a <= x < b:
                    mult = fn(x)
                    break
        # weekly cycle +-8% + two operating levels (blocks of ~4 days)
        cyc = 1.0 + 0.08 * math.sin(2 * math.pi * x / 7.0)
        op = 1.25 if (int(x // 4) % 2 == 0) else 1.0
        v = base * mult * cyc * op * math.exp(rng.gauss(0, 0.05))
        # heavy tail: 2% of readings jump
        if rng.random() < 0.02:
            v *= rng.choice([3.0, 0.25])
        vs.append(v)
    # floor readings: random subset -> floor level
    out_t, out_v = [], []
    for x, v in zip(ts, vs):
        if rng.random() < floor_frac:
            out_t.append(x)
            out_v.append(round(rng.uniform(0.02, 0.08), 4))
        else:
            out_t.append(x)
            out_v.append(round(v, 4))
    return out_t, out_v


def step_fn(onset, lo, hi, ramp=0.0):
    def fn(x):
        if x < onset:
            return lo
        if ramp and x < onset + ramp:
            return lo + (hi - lo) * (x - onset) / ramp
        return hi
    return fn


def run_case(name, ts, vs, exp_label, exp_onset=None):
    os.makedirs(f"{TMP}/in", exist_ok=True)
    os.makedirs(f"{TMP}/out", exist_ok=True)
    for f in os.listdir(f"{TMP}/in"):
        os.remove(f"{TMP}/in/{f}")
    for f in os.listdir(f"{TMP}/out"):
        os.remove(f"{TMP}/out/{f}")
    with open(f"{TMP}/in/case.in", "w") as f:
        f.write(json.dumps({"timestamps": ts, "values": vs}) + "\n")
    env = dict(os.environ, MAKEFUN_INPUT_DIR=f"{TMP}/in",
               MAKEFUN_OUTPUT_DIR=f"{TMP}/out")
    r = subprocess.run([PY, MAIN], env=env, capture_output=True, text=True, timeout=30)
    if r.returncode != 0:
        print(f"{name}: CRASH {r.stderr.strip()[-200:]}")
        return False
    got = json.load(open(f"{TMP}/out/case.out"))
    ok = got["label"] == exp_label
    onset_note = ""
    if exp_onset is not None and got["onset_time"] is not None:
        d = abs(got["onset_time"] - exp_onset)
        onset_note = f" onset_err={d:.2f}d"
        ok = ok and d <= 4.5
    elif exp_onset is not None:
        onset_note = " onset=None!"
        ok = False
    print(f"{name}: {'PASS' if ok else 'FAIL'} got={got['label']} onset={got['onset_time']} exp={exp_label} {exp_onset}{onset_note}")
    return ok


def main():
    results = []
    # S1 abrupt step 2->3 at 45
    ts, vs = gen(1, shape=[(45, 999, step_fn(45, 1.0, 1.5))])
    results.append(run_case("S1 abrupt step", ts, vs, "step_stable", 45.0))
    # S2 step with 3-day ramp 2->4 at 50
    ts, vs = gen(2, shape=[(50, 999, step_fn(50, 1.0, 2.0, ramp=3.0))])
    results.append(run_case("S2 ramp step", ts, vs, "step_stable", 50.0))
    # S3 linear rise 2->8 from 40 (slope ~8.5%/day, like the kit's rise)
    ts, vs = gen(3, shape=[(40, 999, lambda x: 1.0 + (x - 40) / 35.0 * 3.0)])
    results.append(run_case("S3 linear rise", ts, vs, "sustained_rise", 40.0))
    # S4 accelerating rise from 35 (with an initial slope, so the departure
    # is detectable near onset like the kit's own rise example)
    ts, vs = gen(4, shape=[(35, 999, lambda x: 1.0 + (x - 35) / 55.0 * 0.8 + ((x - 35) / 55.0) ** 2 * 3.2)])
    results.append(run_case("S4 accel rise", ts, vs, "sustained_rise", 35.0))
    # S5 spike 2->6 (45-50) -> back to 2.1
    def spike(x):
        if x < 45: return 1.0
        if x < 50: return 1.0 + (x - 45) / 5.0 * 2.0
        if x < 55: return 3.0 - (x - 50) / 5.0 * 1.95
        return 1.05
    ts, vs = gen(5, shape=[(45, 999, spike)])
    results.append(run_case("S5 spike full recovery", ts, vs, "spike_recovery", 45.0))
    # S6 spike partial recovery (back to 2.6 = 1.3x)
    def spike2(x):
        if x < 45: return 1.0
        if x < 50: return 1.0 + (x - 45) / 5.0 * 2.0
        if x < 55: return 3.0 - (x - 50) / 5.0 * 1.7
        return 1.3
    ts, vs = gen(6, shape=[(45, 999, spike2)])
    results.append(run_case("S6 spike partial recovery", ts, vs, "spike_recovery", 45.0))
    # S7 no change, drift 2->2.15, floors + glitches
    ts, vs = gen(7, shape=[(0, 999, lambda x: 1.0 + x / 90.0 * 0.075)])
    results.append(run_case("S7 no-change drift", ts, vs, "no_change"))
    # S8 rule C: flat, the LAST 3 readings elevated 2x (departure only at
    # the very end, under 7 days before the end)
    ts, vs = gen(8, shape=[])
    for i in range(len(vs) - 3, len(vs)):
        vs[i] = vs[i] * 2.0
    results.append(run_case("S8 rule C tail x3", ts, vs, "insufficient_data"))
    # S9 rule C with the last 5 readings elevated
    ts, vs = gen(9, shape=[])
    for i in range(len(vs) - 5, len(vs)):
        vs[i] = vs[i] * 1.8
    results.append(run_case("S9 rule C tail x5", ts, vs, "insufficient_data"))
    # S10 rule B: active span 10 days (span 90 but active only 80-90)
    ts, vs = gen(10, span=90)
    vs = [0.05 if t < 80 else v for t, v in zip(ts, vs)]
    results.append(run_case("S10 rule B short span", ts, vs, "insufficient_data"))
    # S11 rule A: only 12 active readings over 60 days
    ts = [float(x) for x in range(0, 60, 5)]
    vs = [2.0 * (1 + 0.05 * math.sin(x)) for x in ts]
    results.append(run_case("S11 rule A few readings", ts, vs, "insufficient_data"))
    # S12 late step at 70, 20 days of post readings
    ts, vs = gen(12, shape=[(70, 999, step_fn(70, 1.0, 1.6))])
    results.append(run_case("S12 late step", ts, vs, "step_stable", 70.0))
    # S13 restart transient at very end after floor stretch
    ts, vs = gen(13, shape=[])
    for i, t in enumerate(ts):
        if 80 <= t < 87:
            vs[i] = 0.05
        if t >= 87:
            vs[i] = vs[i] * 1.5  # transient-like elevation, 3 readings
    results.append(run_case("S13 end transient (no C)", ts, vs, "no_change"))
    # S15 big-n performance: 30000 readings, span 3650, step at 2000
    import time
    ts, vs = gen(15, span=3650.0, n=30000, shape=[(2000, 99999, step_fn(2000, 1.0, 2.0))], floor_frac=0.1)
    t0 = time.time()
    ok = run_case("S15 big-n step (n=%d)" % len(ts), ts, vs, "step_stable", 2000.0)
    print(f"    big-n runtime {(time.time()-t0):.2f}s total incl. harness")
    results.append(ok)
    # S16 no-change with operating levels + weekly cycle (built into gen)
    ts, vs = gen(16, shape=[])
    results.append(run_case("S16 no-change op levels", ts, vs, "no_change"))
    # S17 two-stage rise (first stage steep enough to depart near onset)
    def two_stage(x):
        if x < 30: return 1.0
        if x < 45: return 1.0 + (x - 30) / 15.0 * 1.0
        return 2.0 + (x - 45) / 45.0 * 2.0
    ts, vs = gen(17, shape=[(30, 999, two_stage)])
    results.append(run_case("S17 two-stage rise", ts, vs, "sustained_rise", 30.0))
    # S18 step across a gap (onset inside the gap; post-onset span 35d,
    # so the change is confirmable per the rules)
    ts, vs = gen(18, shape=[(45, 999, step_fn(45, 1.0, 1.8))], gap=(40, 55))
    results.append(run_case("S18 step across gap", ts, vs, "step_stable", 45.0))
    # S19 spike with recovery after a long gap
    def spike3(x):
        if x < 40: return 1.0
        if x < 45: return 3.0
        return 1.05
    ts, vs = gen(19, shape=[(40, 999, spike3)], gap=(45, 82))
    results.append(run_case("S19 spike + gap recovery", ts, vs, "spike_recovery", 40.0))
    # S20 tiny step 1.15x (hardest small step)
    ts, vs = gen(20, shape=[(45, 999, step_fn(45, 1.0, 1.15))])
    results.append(run_case("S20 tiny 1.15x step", ts, vs, "step_stable", 45.0))
    print(f"\nTOTAL: {sum(results)}/{len(results)} pass")


if __name__ == "__main__":
    main()
