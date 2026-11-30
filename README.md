# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Muspinku/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Muspinku/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A vibration-trend classifier for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty. One program, `main.py` (Python 3.13, standard library only), reads one JSON line per `.in` file (`timestamps` in elapsed days, `values` as positive amplitudes) and writes one JSON line per `.out` file with `label` and `onset_time`. Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## How it works

All analysis is in natural-log space, so level changes are ratios:

1. **Floor readings out.** Inactive sensor readings sit far below the active level. The lowest cluster of log-values is split off at the lowest large log gap, when it interleaves with the active readings in time or sits far below them in level.
2. **Rules A/B.** Fewer than 15 active readings, or an active span under 14 days, is `insufficient_data` no matter the shape.
3. **Glitches out.** A reading far from both its preceding and following neighbours, while those neighbours agree, is an isolated sensor glitch.
4. **Binned profile.** A 20-bin median profile of the clean series gives an early level (low quartile of the first third), a late level, and a peak. The profile noise scale comes from the first differences of the bin medians, which measures the correlated bin-to-bin bounce of recurring operating levels rather than within-bin scatter.
5. **Shape.** A peak well above both ends that recovers is a spike; a late level well above the early one that keeps rising is a sustained rise; one that flattens is a step; none of those is no change. A step too small for the profile noise scale gets a second chance: a statistical split test on the raw readings (median-shift z-test with per-group spreads, plus a local jump over 8 readings a side so operating-level phase averages out). A modest step must also fit a two-level model clearly better than a straight line, or a gradual drift is `no_change`.
6. **Rule C.** A clear upward departure confined to the last 2–5 readings, starting under 7 days before the end, is `insufficient_data` — unless it is a restart transient after an inactive stretch or a return to an earlier high regime.
7. **Onset.** Two-stage search around the coarse change: a low trigger (baseline + max(0.10, 1σ)) that the readings over the next 3 days must also clear on median, then a verification over the next 10 days above a higher line (2.5 days for spikes, whose elevation is short). The windows are in days, not reading counts, and extend in time until they hold enough readings — so dense sampling and sparse stretches are both handled — and the trigger reading itself never votes in its own confirmation, so one bounce at a recurring operating level cannot fake an onset. Onset is the midpoint between the last at-baseline reading and the first departing reading, so it can fall inside a gap.
8. **Confirmation.** A change needs ≥6 readings before onset spanning ≥10 days and ≥7 at/after onset spanning ≥14 days, or it falls through to rule C / `no_change`.

**Deterministic**: no clock, no randomness, so two runs write identical bytes. **Fast**: 0.15–0.18 s per case at n = 30,424 readings (cap 1.2 s), via binary search on the sorted timestamps.

## Dev-set result

All 8 kit dev examples pass the reference checker (label + onset within the ±4-day tolerance):

| example | label | onset (got / expected) |
|---|---|---|
| dev-1 | sustained_rise | 42.0869 / 42.0869 |
| dev-2 | no_change | — |
| dev-3 | insufficient_data | — |
| dev-4 | step_stable | 72.59 / 74.088 |
| dev-5 | no_change | — |
| dev-6 | step_stable | 50.385 / 50.9925 |
| dev-7 | spike_recovery | 38.7081 / 38.9931 |
| dev-8 | no_change | — |

A 19-case synthetic stress suite (steps, ramps, rises, spikes, gaps, floor stretches, restart transients, rule A/B/C edges, a 1.15× step, and a 30k-reading case) passes 18/19; the one miss is an accelerating rise whose departure starts at zero slope and stays below the noise floor for a week, so no threshold method can place its onset within tolerance.

## Run it

```sh
mkdir -p out
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=out python3.13 main.py
```

`main.py` needs nothing installed and reads nothing outside its own file, the input dir, and the output dir.

## License

MIT. See [LICENSE](LICENSE).
