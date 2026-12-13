# Digital loop filter model notes

Baseline: 40 MHz reference, 2.4-5 GHz output (default 3.6 GHz), 1 ps TDC,
10 kHz nominal DCO fine step at 3.6 GHz. All numbers below are
behavioral-model estimates under the stated assumptions, not silicon
measurements. Run `python3 src/loop_model.py` to reproduce the tables.

## Normalization

`src/loop_model.py` (pure stdlib) designs a discrete-time PI loop filter
in the z-domain. Phase error is in picoseconds (time units), the TDC
output is in 1 ps LSBs, and the loop-filter output is in DCO codes, with
one update per reference cycle -- the same normalization as
`hdl/adpll_rnm.sv`. The open loop is

```
L(z) = (Kp + Ki / (1 - z^-1)) * g / (1 - z^-1) * z^-delay
```

where the plant gain `g` is the time-error drift per DCO code per
reference sample: `g = step_hz / f0 / f_ref` (in ps). At 3.6 GHz with a
10 kHz step, `g = 0.06944 ps/code/sample`.

## Gain scheduling: the span is 4.3x, not 9x

The capacitor-bank cubic law makes the DCO step itself vary 9x over
2.4-5 GHz (`df ~ f0^3`). But the loop plant divides the step by the
carrier (`g ~ df / f0 ~ f0^2`), so in time-error units the loop gain
span is only 4.34x:

| Carrier | DCO step | Plant gain g | Ratio vs 3.6 GHz |
|---|---|---|---|
| 2.4 GHz | 2.96 kHz | 0.03086 ps/code/sample | 0.444 |
| 3.6 GHz | 10.0 kHz | 0.06944 ps/code/sample | 1.000 |
| 5.0 GHz | 26.8 kHz | 0.13396 ps/code/sample | 1.929 |

Scheduling `Kp` and `Ki` by `(3.6 GHz / f0)^2` therefore aligns the
crossover across the band. Without scheduling, a design centered at
771 kHz drifts from about 373 kHz at 2.4 GHz to about 1.46 MHz at
5.0 GHz, and closed-loop peaking swings from about 2.37 dB to 0.80 dB.
If you switch to FCW-normalized phase units, re-derive the scheduling
law instead of reusing this one.

## PI design table

PI zero at `fc/4`, one sample of loop delay, 3.6 GHz. `Kp` is solved
exactly for `|L(fc)| = 1`. Jitter uses the real transfer functions
(TDC floor through the low-pass `L/(1+L)`; DCO phase noise and unshaped
frequency-quantization noise through the high-pass `1/(1+L)`),
integrated from 100 Hz to `f_ref/2`, with no reference noise and no
DSM shaping.

| fc | Kp | Ki | Phase margin | Peaking | Noise BW | Real-TF total jitter |
|---|---|---|---|---|---|---|
| 300 kHz | 0.655 | 0.0077 | 74.7 deg | 1.30 dB | 588 kHz | 148.6 fs |
| 500 kHz | 1.087 | 0.0213 | 73.9 deg | 1.31 dB | 996 kHz | 118.3 fs |
| 650 kHz | 1.409 | 0.0360 | 73.2 deg | 1.32 dB | 1311 kHz | 112.1 fs |
| 771 kHz | 1.667 | 0.0505 | 72.7 deg | 1.32 dB | 1570 kHz | 111.0 fs |
| 1 MHz | 2.153 | 0.0845 | 71.8 deg | 1.34 dB | 2075 kHz | 113.7 fs |

At 771 kHz the components are TDC / DCO / frequency-quantization =
80.9 / 63.1 / 42.4 fs rms.

## Key findings

1. **Brick-wall bandwidth budgeting is optimistic.** The brick-wall
   estimate at 771 kHz is about 78 fs; integrating through the real
   second-order transfer functions gives about 111 fs (+43%), because
   the noise bandwidth is about 2.04x the crossover and the high-pass
   roll-off is slow. The optimum stays on a broad 650-850 kHz plateau,
   so the bandwidth prior survives -- the jitter expectation does not.
2. **About 1.3 dB of peaking is intrinsic** to the PI zero at `fc/4`
   here; a 73 deg phase margin does not remove it. Adding an extra
   pole to suppress peaking costs margin and can make peaking worse
   (a 2 MHz pole: margin 58 deg, peaking 1.67 dB in this model), so
   budget the peaking instead of filtering it away.
3. **Latency budget:** each extra sample of loop delay costs about
   7 deg of phase margin at 771 kHz (0/1/2/3 samples:
   79.7 / 72.7 / 65.8 / 58.8 deg); the loop stays stable at 3 samples.
   Sweep delay as its own dimension when the TDC/DLF pipeline depth is
   not yet frozen.
4. **Check legacy coefficients against the model, not their comments.**
   Coefficients carried over from a time-domain model can land far
   from their annotated bandwidth once delay is included; the design
   table above is the reference for this normalization.

## Caveats

- No reference-clock noise, no DSM noise shaping, and no TDC
  dead-zone/gain-collapse effect (see `docs/tdc-model-notes.md`) are
  included in the jitter integrals.
- DCO presets are model assumptions calibrated to publicly reported
  typical values; jitter figures move with them.
- The frequency-domain analysis assumes the loop stays in the linear
  regime; lock/transient behavior needs the time-domain models.
