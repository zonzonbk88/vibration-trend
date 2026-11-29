# vibration-trend

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/zonzonbk88/vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/zonzonbk88/vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies a machine-vibration series into one of five trend labels — sustained_rise, step_stable, spike_recovery, no_change, insufficient_data — and estimates the change onset time. main.py (pure Python 3 standard library, fully deterministic) reads each .in file in MAKEFUN_INPUT_DIR (a JSON object {"timestamps": [...], "values": [...]}) and writes the matching .out file ({"label": ..., "onset_time": ...}) in MAKEFUN_OUTPUT_DIR. Method: drop low inactive (floor) readings, apply the brief's insufficient-data rules on the active readings, approximate the log series by flat level segments, then walk the segments with re-basing so baseline wander and operating levels are absorbed and only the dominant departure (or an earlier confirmed spike) is reported; onset is the midpoint between the last pre-change and first post-change active readings. It reproduces the reference outputs on all 8 provided dev examples (verified with the kit's own checker).

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=zsd0j1r8&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
