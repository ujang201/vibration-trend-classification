# Vibration Trend Classification and Onset Estimation

[![make.fun bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ujang201/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ujang201/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify an irregularly sampled vibration series and estimate when its
baseline changed. `main.py` (Python 3.13, standard library only) reads
every `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) with the
same stem: `{"label": ..., "onset_time": ...}`.

## Labels

- `sustained_rise` — the baseline keeps rising through the end (linear,
  accelerating, two-stage, or slowing).
- `step_stable` — the baseline moves to a persistent higher plateau
  (abrupt, across an inactive period, or along a finite ramp).
- `spike_recovery` — a genuine multi-reading, multi-day elevation peaks
  and then recovers fully or mostly toward the earlier baseline.
- `no_change` — the baseline stays essentially unchanged, including
  negligible drift; temporary effects alone do not count.
- `insufficient_data` — rules A/B/C: fewer than 15 active readings, an
  active span under 14 days, or a clear upward departure only at the
  very end with 2–5 elevated readings.

## Method

All analysis is in log space with robust medians:

1. Drop low inactive "floor" readings (a tight cluster far below the
   typical level); the rest are the active readings, glitches included.
2. Rules A/B: fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
3. Despike isolated single readings, then smooth with a centred
   sliding median (about ten days wide) to average daily/weekly cycles.
4. A block contrast scan finds the strongest local level change; a
   change also shows as the end level rising above the early level, as
   an elevated tail, or as a strong 7-day window median (narrow spikes).
   No significant upward change means `no_change`.
5. Shape: a peak far above the end level with the end back near the
   baseline means `spike_recovery`; otherwise the step and rise models
   compete on fit error, and a still-rising late slope overrides a step
   verdict (an accelerating rise can look like a step to a two-level
   fit).
6. Onset averages a sustained threshold crossing with the winning
   model's kink: the fit alone starts a concave rise too early and a
   long ramp too late, while a crossing alone is fooled by a pre-creep
   or a small baseline level shift.
7. Confirmation: a change needs at least 7 readings at or after onset
   spanning at least 14 days; a departure confirmed only by a short
   tail is `insufficient_data`, unless the tail already fell back to
   baseline (a transient), which is `no_change`.

## Verification

All 8 public dev examples pass the official checker (labels correct,
onsets within 0.1–2.8 days of the accepted answers, tolerance 4 days),
and a 20-case synthetic suite covering every label and rule A/B/C
passes too. Runs are deterministic (two runs byte-identical) and
complete in 48–110 ms per case, well under the 1.2 s per-case cap.

## License

MIT — see `LICENSE`.

---

Built for the make.fun bounty. Try it yourself: https://make.fun/r/wfjv7kgb
