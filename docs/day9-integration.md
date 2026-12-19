# Day 9 — ADPLL Integration and Model Validation

## Overview

This study integrates operating-point optimization, Monte Carlo analysis, lock verification, and published-reference comparisons for an all-digital PLL (ADPLL) model with a 40 MHz reference and a 2.4–5 GHz output range.

The default operating point is within 1.1% of the grid optimum. Reference quality remains the first lever for reducing modeled jitter.

## Key results

| Metric | Modeled result |
|---|---:|
| Operating-point grid | 10,980 points |
| Default operating point relative to optimum | Within 1.1% |
| Monte Carlo samples | 16,000 |
| Lock Monte Carlo trials | 72,000 |
| Lock rate | 99.87% |
| Settling time | 1.03 µs |
| TDC in-band floor, formula/model agreement | Within 0.01 dB |
| TDC in-band floor at 3.6 GHz, 1 ps TDC | −119.72 dBc/Hz |

## Jitter operating points

| Configuration | Loop bandwidth \(f_c\) | RMS jitter |
|---|---:|---:|
| Default — good reference, LC DCO, 1 ps TDC | 600 kHz | 208 fs |
| Best modeled — premium reference, 0.5 ps TDC | ~956 kHz | 112 fs |

## Published GRO-TDC comparison

The white-noise model is approximately 2.7× optimistic relative to the published GRO-TDC part under the good-reference comparison.

| Comparison | RMS jitter |
|---|---:|
| White-noise model | 351 fs |
| Published GRO-TDC part | 940 fs |

The analytical TDC floor agrees closely with the model. The published-part comparison highlights the importance of preset calibration when estimating practical jitter.

## Caveats

- All repository results come from modeling. The published comparison provides a calibration reference and does not establish silicon performance.
- Preset calibration determines how closely the model represents a particular implementation.
- Jitter integration spans 100 Hz–20 MHz unless otherwise stated.
- PSD-integrated jitter, spur tones, and dead-zone limit cycles are reported side by side and never combined by root-sum-square (RSS).

## How to reproduce

Run the integration sweep and analysis from the repository root.

```bash
python3 src/sweep_day9.py --out data/day9
python3 src/analyze_day9.py
```

| Artifact | Location |
|---|---|
| Integration sweep | `src/sweep_day9.py` |
| Analysis script | `src/analyze_day9.py` |
| Figures | `figures/day9_fig1_paper_gap.png`, `figures/day9_fig2_sensitivity.png` |
| Sweep summary | `data/day9_sweep_summary.json` |
| Published-reference anchors | `data/day9_paper_anchors.json` |
