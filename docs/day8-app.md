# Day 8 — Interactive ADPLL Modeling App

## Overview

The Streamlit app provides an interactive interface to the all-digital PLL (ADPLL) model, covering a 40 MHz reference and a 2.4–5 GHz output range.

The app exposes 17 parameters across five tabs for exploring modeled performance and operating-point trade-offs.

## Key results

| Metric | Result |
|---|---:|
| Configurable parameters | 17 |
| Tabs | 5 |
| App tests | 19 |
| Sweep rows | 14,760 |
| Bad sweep rows | 0 |
| Latency, p50 | 10.6 ms |
| Latency, p95 | 81 ms |

## Jitter operating points

| Configuration | Loop bandwidth \(f_c\) | RMS jitter |
|---|---:|---:|
| Default — good reference, LC DCO, 1 ps TDC | 600 kHz | 208 fs |
| Best at 2.4 GHz — good reference, LC DCO, 1 ps TDC | ~532 kHz | ~203 fs |
| Best modeled — premium reference, 0.5 ps TDC | ~956 kHz | 112 fs |

Reference quality is the first lever for reducing modeled jitter. With a good reference, LC DCO, and 1 ps TDC, the bandwidth sweep reaches approximately 203 fs at 2.4 GHz.

## Caveats

- All performance results come from modeling. No silicon measurements are claimed.
- Jitter integration spans 100 Hz–20 MHz unless otherwise stated.
- PSD-integrated jitter, spur tones, and dead-zone limit cycles are reported side by side and never combined by root-sum-square (RSS).
- The app is available for local use. There is no public demo.

## How to reproduce

Launch the app from the repository root.

```bash
streamlit run src/adpll_app.py
```

Run the app tests.

```bash
python3 tests/test_adpll_app.py  # no Streamlit needed
```

| Artifact | Location |
|---|---|
| Streamlit app | `src/adpll_app.py` |
| App tests | `tests/test_adpll_app.py` |
| Preview | `figures/day8_fig1_app_preview.png` |
| Sweep summary | `data/day8_sweep_summary.json` |
