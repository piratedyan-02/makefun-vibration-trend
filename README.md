[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/piratedyan-02/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/piratedyan-02/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty **"Vibration Trend Classification and Onset Estimation"**
($20, https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08),
by @piratedyan-02.

One program reads an irregularly sampled vibration series and reports its trend
and the start of any lasting or temporary change. Input is one JSON line
`{"timestamps": [...], "values": [...]}` (elapsed days, positive amplitudes);
output is one JSON line `{"label": ..., "onset_time": ...}` with one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## Run it

The grader runs `main.py` once per test case with the case alone in `/input` and
reads the answer from `/output`:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3 main.py
```

## Method

Python 3.13, standard library only, all in log space (changes are
multiplicative):

1. Split low inactive floor readings from active readings by the largest
   multiplicative gap among the lower 60% of sorted values.
2. Rules A/B for `insufficient_data` on the active set (fewer than 15 active
   readings, or an active span under 14 days).
3. A single change-point scan on the running-median-smoothed log series
   (two-sample t-style score, 0.15 log-unit magnitude floor so negligible
   drift does not count).
4. Onset by successive envelope crossings past recurring operating levels
   (see `main.py`), with a 14-day sustained check and day-based slope windows
   so dense sampling cannot fake a slope.
5. Shape: elevation that returns to near baseline is `spike_recovery`; a post
   level still climbing through the end is `sustained_rise`; a flat plateau is
   `step_stable`. A tail-only departure of 2–5 readings is rule C
   (`insufficient_data`).

Checked against all 8 public examples in the competition kit: 8/8 labels
correct, every onset within 2.7 days of the reference (tolerance is 4 days).
A synthetic 30,000-reading step is classified correctly in 0.16 s (cap is
1.2 s), and two runs write the same bytes.
