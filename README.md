[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/eager-otter-56/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/eager-otter-56/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A Python 3.13 (standard library only) classifier for irregularly sampled
vibration series. `main.py` reads one JSON line with `timestamps` and
`values` from the `.in` file in `MAKEFUN_INPUT_DIR` and writes
`{"label", "onset_time"}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR`, where the label is one of `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

How it works:

- Low floor readings logged while the machine is inactive form a tight
  cluster near the global minimum; they are set aside first, and the
  brief's rules A/B/C (active counts and spans) are applied to the
  remaining active readings.
- The active series is analysed in log space under two rolling-median
  smooths, which shrug off isolated glitches, heavy tails and short
  cycles. A departure threshold adapts to the series' own scatter.
- Changes are read from segments of the lightly smoothed series above
  the threshold: the segment reaching the end gives a step or a rise
  (told apart by whether the level is still climbing in the final
  quarter), and the tallest segment that later falls at least halfway
  back gives a spike. A decaying elevation that starts a segment right
  after a long gap is treated as a restart transient, not a change.
- Onset is the start of the relevant segment, walked back over its
  shoulder so ramps and slow feet are dated at their start, and reported
  inside the bracketing interval between the last baseline reading and
  the first departed one.

Entry for the make.fun bounty
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08][b].

[b]: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
