# Day 7 — ADPLL Lock and Transient Modeling

## Overview

This study evaluates acquisition, capture range, and settling behavior in an all-digital PLL (ADPLL) model with a 40 MHz reference and a 2.4–5 GHz output range.

The fractional-TDC wrap range limits capture, while a saturating TDC trades acquisition time for a wider capture range. Gear shifting improves acquisition reliability.

## Key results

| Metric | Modeled result |
|---|---:|
| Fractional-TDC wrap range | 500 ps |
| Capture boundary at \(f_c = 600\) kHz | ~4.2 MHz |
| Saturating TDC pull-in | All modeled cases |
| Lock time, clip100, 1 MHz initial offset | ~3 µs |
| Lock time, clip100, 10 MHz initial offset | ~33 µs |
| Lock time, clip100, 20 MHz initial offset | ~120 µs |
| Gear-shift acquisition bandwidth \(f_{c,\mathrm{acq}}\) | ≤1.5 MHz |
| Gear-shift Monte Carlo lock rate | ~100% |
| Median simulated/pole settling-time ratio | 1.05 |
| Transient summary rows | 14,542 |

The fractional-TDC capture boundary scales with loop bandwidth \(f_c\). For a saturating TDC, lock time follows the approximate scaling relationship

\[
t_{\mathrm{lock}} \sim
\frac{\Delta f_0}{f_c^2 \cdot \mathrm{clip}}.
\]

## Jitter context

| Operating point | RMS jitter |
|---|---:|
| Default — good reference, LC DCO, 1 ps TDC, \(f_c = 600\) kHz | 208 fs |
| Best modeled — premium reference, 0.5 ps TDC, \(f_c \approx 956\) kHz | 112 fs |

Reference quality is the first lever for reducing modeled jitter.

## Caveats

- All results come from modeling. No silicon measurements are claimed.
- Capture and pull-in results apply to the modeled conditions.
- Jitter integration spans 100 Hz–20 MHz unless otherwise stated.
- PSD-integrated jitter, spur tones, and dead-zone limit cycles are reported side by side and never combined by root-sum-square (RSS).

## How to reproduce

Run the transient sweep from the repository root.

```bash
python3 src/sweep_transient.py ABCDEFGH data/day7_sweep.jsonl  # blocks A-H; long run
```

| Artifact | Location |
|---|---|
| Transient model | `src/transient_model.py` |
| Sweep script | `src/sweep_transient.py` |
| Figures | `figures/day7_fig1_lock_waveforms.png` … `day7_fig4_mc.png` |
| Summary data | `data/day7_transient_summary.json` |
