# Reference tier vs optimal loop bandwidth: analytic cross-check

Behavioral model (`src/ref_bandwidth_model.py` on top of
`src/noise_model.py`), pure standard library. All numbers are model
estimates under the stated assumptions, not silicon measurements.
Jitter is integrated 100 Hz-20 MHz at f0 = 3.6 GHz, TDC dt = 1 ps,
unless noted. Reproduce with `python3 src/ref_bandwidth_model.py`.

## The brick-wall identity

Replace the real transfer functions by a brick wall at fc:
`|H_lp|^2 = 1` below fc and 0 above, `|H_hp|^2` the complement.
With output-referred PSDs `L_in = N^2 L_ref + L_tdc` (low-pass side)
and `L_hp = L_dco + L_quant + L_dlf` (high-pass side),

```
J^2(fc) ~ int_{f_lo}^{fc} L_in df + int_{fc}^{f_hi} L_hp df
dJ^2/dfc ~ L_in(fc) - L_hp(fc)
```

so the brick-wall optimum is exactly the PSD crossing
`L_in(fc) = L_hp(fc)`. Every piece has a closed-form integral
(power-law reference segments, flat TDC floor, Leeson DCO
1/f^2 + 1/f^3 + floor, 1/f^2 frequency quantization), so
`brickwall_jitter_fs` is exact for the brick-wall model; tests pin
its minimum at the crossing and its value against a numeric PSD
integral.

The brick wall is optimistic as a jitter predictor: at the default
point (good reference, LC DCO, fc = 600 kHz) it gives 183.4 fs
against 208.5 fs through the real transfer functions
(100 Hz-20 MHz, good tier) -- the PI zero at fc/4, closed-loop
peaking and the one-cycle pipeline delay cost ~14%. Use the
crossing to *place* fc, the real integral to *quote* jitter.

## Tier table (fc search capped at the 2 MHz design limit)

| Ref tier | DCO | PSD crossing | True fc_opt | Jitter at opt (ref/tdc/dco/quant) | Penalty at crossing | Penalty at fixed 600 kHz | PM at opt | fc range within +1% |
|---|---|---|---|---|---|---|---|---|
| premium | LC | 627 kHz | 661 kHz | 134.1 fs (74/75/70/46) | +0.08% | +0.27% | 73 deg | 549-800 kHz |
| good | LC | 503 kHz | 558 kHz | 208.3 fs (174/68/78/49) | +0.16% | +0.08% | 74 deg | 433-728 kHz |
| cheap | LC | 246 kHz | 350 kHz | 630.2 fs (615/54/109/62) | +0.42% | +0.73% | 74 deg | 207-660 kHz |
| premium | ring | 3788 kHz | 2000 kHz (cap) | 352.4 fs (101/137/307/28) | n/a, crossing above cap | +112% | 68 deg | 1947-2000 kHz (truncated at cap) |
| good | ring | 3175 kHz | 2000 kHz (cap) | 397.8 fs (210/137/307/28) | n/a, crossing above cap | +92% | 68 deg | 1923-2000 kHz (truncated at cap) |
| cheap | ring | 2136 kHz | 2000 kHz (cap) | 743.8 fs (663/137/307/28) | n/a, crossing above cap | +31% | 68 deg | 1648-2000 kHz (truncated at cap) |

Reading the table:

- **LC DCO: the crossing places fc well enough.** Designing at the
  PSD crossing instead of the true optimum costs at most +0.42%
  jitter (cheap tier), even though the crossing itself sits at
  0.70-0.95x of the true optimum. The shift is the real loop's
  shape: closed-loop noise bandwidth is ~2.0x fc with ~1.3 dB
  peaking (measured at the three LC optima), not a wall at fc, so
  the marginal trade at the crossing still favors widening --
  most strongly for the cheap tier, whose reference PSD falls
  steepest through the crossing region. The optimum is
  flat: the +1% fc range spans roughly 0.78x-1.31x of fc_opt
  (good tier), which is why the fixed 600 kHz recommendation
  costs only +0.08% (good) to +0.73% (cheap) and why fc_opt
  quoted to three digits overstates its own precision.
- **Ring DCO: the optimum is outside the design range.** All three
  tiers want fc above the 2 MHz cap (crossings 2.1-3.8 MHz at
  f_ref = 40 MHz); the capped optimum is a boundary, not a
  stationary point, and the +1% range is truncated there. The
  fixed 600 kHz LC recommendation must not be carried over to the
  ring preset (+31% to +112% penalty). A ring-DCO design needs
  either a wider-bandwidth loop architecture review (delay/PM at
  fc/f_ref = 0.05 and above) or a quieter DCO; the table reports
  the cap explicitly instead of presenting a multi-MHz crossover
  as a design point.
- **Reference tier is still the first lever.** At their optima,
  premium/good/cheap give 134/208/630 fs (LC, 100 Hz-20 MHz);
  re-optimizing fc per tier recovers only the small penalties
  above, it does not close the tier gap. The default operating
  point is unchanged: 208 fs class at fc = 600 kHz, good tier.

## Sensitivity (good tier, LC DCO)

- Reference template shifted -3 / 0 / +3 dB: crossing
  600 / 503 / 395 kHz, fc_opt 637 / 558 / 464 kHz, jitter at opt
  168 / 208 / 270 fs (100 Hz-20 MHz). A 3 dB reference error moves
  fc_opt by ~+/-15% but, per the flatness above, holding the
  nominal fc = 600 kHz under a +/-3 dB reference surprise costs
  only +0.07% / +0.71% against re-optimizing -- far less than the
  reference change itself (168 -> 270 fs).
- TDC resolution dt = 0.5 / 1 / 2 ps: crossing 602 / 503 / 353 kHz,
  fc_opt 669 / 558 / 396 kHz, jitter at opt 199 / 208 / 234 fs.
  A coarser TDC raises the flat in-band floor, so the crossing --
  and the optimum -- move down; bandwidth cannot compensate a
  TDC floor, it can only stop admitting it.

## Caveats

- Presets are behavioral assumptions calibrated to public typical
  values, not a specific crystal or DCO; a real design re-runs the
  table with measured L_ref(f) and DCO spectra.
- Fractional-spur tones and the TDC dead-zone limit cycle are not
  in this PSD (see `docs/dsm-model-notes.md`); they are reported
  side by side with jitter, never RSS-added.
- fc_opt here is the jitter optimum only. Lock time, spur
  placement (alpha near integer), and PVT gain-error margin pull
  fc in other directions; the flat +1% range is the budget those
  constraints can spend almost for free.
