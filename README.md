[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ahmadzul/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ahmadzul/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

An entry for make.fun's [“Vibration Trend Classification and Onset Estimation”](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty.

`main.py` (Python 3.13, standard library only) reads one vibration case —
`{timestamps, values}`, an irregularly sampled series of elapsed days and
positive amplitudes — from the `.in` file in `MAKEFUN_INPUT_DIR` and writes
`{label, onset_time}` to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`.
The label is one of `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, `insufficient_data`; `onset_time` estimates when the baseline
first departed, for the three change labels.

## How it works

1. **Active vs inactive.** Low floor readings logged while the machine is
   inactive (≤ ~0.20) are separated from active readings.
2. **Rules A and B.** Fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data`.
3. **Glitches.** Isolated readings far from their neighbours' median are
   dropped for the shape analysis.
4. **Spike.** A bounded elevation built on a shoulder threshold (so one
   softer reading does not split it) that returns to the earlier baseline —
   checked both right after the spike and at the end of the series — is
   `spike_recovery`. A short burst that only decays from its first reading
   is a restart transient, not a spike.
5. **Transients.** Brief elevated bursts that decay back to the level the
   series settles at just after them (restart transients, step overshoots)
   are removed before the change scan.
6. **Persistent change.** A change-point scan in log space fits a constant
   pre segment plus a constant (step) or linear (rise) post segment with
   prefix sums, under the brief's confirmation limits (≥ 6 pre readings
   spanning ≥ 10 days, ≥ 7 post readings spanning ≥ 14 days). Because the
   gain curve is nearly flat for a gradual rise, the boundary is walked
   right from the peak while the gain stays within 0.5 % of it and the next
   reading is still near the old baseline — that lands the onset where the
   departure becomes evident. The post segment's shape (last third vs first
   third) separates `step_stable` from `sustained_rise`.
7. **Rule C.** A clear upward departure only at the very end (2–5 elevated
   readings, short span) is `insufficient_data`, unless an earlier change is
   confirmed on the series without the tail. Anything else is `no_change`.

The program is deterministic and fast: the largest legal input
(30,000 readings) classifies in well under a quarter of the 1.2 s per-case
cap.

## Local validation

- Public examples (kit dev pack): **8 / 8 passed** with the kit's own
  checker; estimated onsets land within a fraction of a day of the
  reference on the change cases.
- Synthetic stress cases (rule B bursts, rule C tails, steps across
  inactive gaps, ramp steps, two-stage and decelerating rises, restart
  transients, glitches, recurring operating levels, a 30,000-reading
  series): **16 / 16 passed**.
