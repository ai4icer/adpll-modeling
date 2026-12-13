# DCO model notes

Baseline: 40 MHz reference, 2.4–5 GHz output (default 3.6 GHz), 1 ps TDC,
10 kHz nominal DCO fine step. Presets are **model assumptions** calibrated
against publicly reported typical values, not measurements of any specific
chip. All jitter numbers are behavioral-model estimates.

## What is modeled

`src/dco_model.py` (pure stdlib): Leeson three-segment phase-noise spectrum
(1/f³ flicker upconversion + 1/f² white FM + flat floor, power-summed,
closed-form integrals), LC and ring presets, KDCO nonlinearity (bow shape +
LC capacitor-bank cubic law), exact tuning curve f(code) and its inverse,
frequency-quantization noise, and brick-wall-bandwidth jitter budgeting with
optimal-bandwidth search. `src/sweep_dco.py` runs a deterministic grid,
parameter-uncertainty Monte Carlo, capacitor-bank mismatch Monte Carlo,
time-domain phase-noise synthesis with Welch-PSD validation, and
tuning-range / sub-band arithmetic (408,292 rows in the reference run).

Anchor definition: `pn_1mhz_db` is the **total** L(1 MHz) of the 1/f²+1/f³
part (what a datasheet plot reads at 1 MHz offset); the flat floor is
power-summed on top.

| Preset | L(1 MHz) | 1/f³ corner | Floor | Basis (public typical values) |
|---|---|---|---|---|
| LC | −124 dBc/Hz | 300 kHz | −160 dBc/Hz | LC tanks reported ≈ −125 dBc/Hz @1 MHz near 3.6 GHz; far-out floors ≈ −157…−160 |
| Ring | −105 dBc/Hz | 1 MHz | −150 dBc/Hz | Published ring DCOs span roughly −80…−115 @1 MHz; this is a sweep center, not a typical chip |

## Key findings

1. **Brick-wall prior (LC preset, 3.6 GHz, 10 kHz step):** optimal loop
   bandwidth ≈ 771 kHz with ≈ 78 fs total jitter including unshaped
   frequency-quantization noise (648 kHz / 70 fs if DSM dithering shapes
   quantization noise out of band). This is a prior for loop design, not a
   final spec: no reference noise, no DSM shaping, no real loop transfer
   function. The ring preset pushes optimal bandwidth to the 2 MHz spec
   limit at ≈ 213 fs.
2. **Unshaped frequency quantization is the steepest knob.** A 10 kHz step
   updated at 40 MHz gives L_q ≈ −106.8 dBc/Hz at 100 kHz offset, far above
   the −119.7 dBc/Hz TDC floor — DSM dithering is mandatory, consistent with
   classic DCO practice (ΣΔ dithering to extend effective resolution).
3. **KDCO cubic law:** for an LC tank, df/dC ∝ f³, so the same unit
   capacitor gives 2.96 / 10.0 / 26.8 kHz steps at 2.4 / 3.6 / 5.0 GHz
   (9× span). Loop gain must be normalized by the local step (gain
   scheduling), otherwise bandwidth drifts ~±half a decade across channels.
   Capacitor mismatch is second-order by comparison: at σ_u = 1% unit-cap
   mismatch, step DNL rms is 0.010 LSB (unary) to 0.026 LSB (binary), and
   only binary banks at σ_u = 3% show non-monotonicity (2.0% of devices).
4. **Tuning range:** one fine bank cannot cover 2.4–5 GHz (≈312k codes);
   coarse/fine sub-banding is required (e.g. 4096-code fine bank + 2×
   overlap → 127 sub-bands).
5. **Time-domain validation:** frequency-domain Gaussian synthesis + Welch
   PSD estimate matches the analytic spectrum within ≤0.25 dB over
   100 kHz–10 MHz offsets; closed-form vs numeric jitter integrals agree to
   printed precision (77.271 fs both ways at 300 kHz bandwidth, LC preset).

## Caveats

- With L(1 MHz) anchoring, the 1/f³ corner is weakly identifiable from a
  single datasheet number; expose both PN@1 MHz and corner, with the anchor
  convention stated.
- Brick-wall bandwidth approximation ignores loop peaking and slow
  roll-off; real-transfer-function results supersede these priors.
- Supply pushing / tempco parameters exist but are uncalibrated (default 0).
