# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Reads an irregularly sampled vibration series and classifies its underlying trend, estimating the onset of any lasting or temporary change.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

Method: robust log-space baseline (median / MAD), relative floor (inactive-reading) removal, glitch rejection against side-neighbour medians, rolling-median smoothing, level/persistence tests to separate genuine steps and rises from operating-level alternation, restart transients and isolated spikes, and a midpoint-in-gap onset estimate with pre/post confirmation checks (rules A/B/C).

## Run it

```sh
python3 main.py
```

Reads one JSON line per `.in` file from `$MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line `{"label": ..., "onset_time": ...}` per file to `$MAKEFUN_OUTPUT_DIR` (default `/output`). Python 3.13 standard library only; no network, no clock, no randomness.

## Local grade

8/8 public dev examples pass via the kit checker.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
