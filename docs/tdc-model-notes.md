# TDC model notes

Baseline: 40 MHz reference, 3.6 GHz output (also swept at 2.4 / 5.0 GHz),
TDC resolution 0.5–10 ps, range ≈ one DCO period (≈278 codes at 1 ps).
All numbers below are behavioral-model results under the stated assumptions,
not silicon measurements.

## What is modeled

`src/tdc_model.py` (pure stdlib): uniform quantization plus an INL lookup
table (bow / cubic / sine systematic shapes + random-DNL accumulation),
gain error and offset; closed-form in-band phase-noise floor, integrated
jitter contribution, and error-tone-to-spur conversion.
`src/sweep_tdc.py` runs five blocks: (A) white "busy" input PSD floor vs INL,
(B) effective gain under small Gaussian residual, (C) fractional-sawtooth
error tone / spur level, (D) random-INL device Monte Carlo, (E) sine-input
distortion. Rows stream to JSONL, so a deadline stop still leaves usable data.

## Key findings (24,075 sweep rows, deterministic seeds)

1. **White-input floor matches theory.** Ideal TDC simulated floor
   −119.73 ± 0.01 dBc/Hz (1 ps, 3.6 GHz) vs −119.72 dBc/Hz theory;
   error-variance ratio 0.999 vs 1/12 LSB². INL raises the floor as
   `Var = 1/12 + Var(INL)`: bow 1 LSB peak → −117.4 dBc/Hz (+2.3 dB),
   sine 0.5 LSB → −115.5 dBc/Hz (+4.2 dB). Peak INL alone is not enough —
   shape matters, so the model keeps the full INL profile.
2. **White-noise model breaks for σ_in ≲ 0.5 LSB.** With the operating point
   at a code center, effective gain collapses (σ = 0.05/0.1/0.2/0.35/0.5 LSB
   → gain 0/0/0.18/0.82/0.99); at a threshold it goes bang-bang (gain ≈ 8 at
   σ = 0.05 LSB). Integer-N lock therefore needs the time-domain quantizer,
   not the frequency-domain floor formula. Fractional-N sawtooth phase error
   naturally sweeps the full range and returns to the busy-input regime.
3. **Fractional sawtooth spur ≈ −48.9 dBc for an ideal 1 ps TDC**
   (detector-equivalent, before loop transfer / DSM shaping), essentially
   independent of the fractional word α — α sets the spur *position*
   (α × f_ref), resolution and INL set its *size* (−6 dB per halving of dt).
   Without DSM dithering / quantization-error cancellation this is >12 dB
   away from published DTC-assisted results (−61…−75 dBc), which motivates
   the planned DSM + spur study.
4. **Random-INL Monte Carlo** (660 devices per group): INL peak grows as
   σ_DNL·√N_codes; σ_DNL = 0.1 at 1 ps → INL peak mean/p95 = 1.39/2.24 LSB,
   spur mean/p95 = −45.7/−39.8 dBc. Missing codes appear at σ_DNL = 0.5.
5. **Sine distortion:** ideal-TDC SINAD 47.9 dB in range; sine-shaped INL is
   the most harmful shape in every block (THD −43.7 dB at 2 LSB peak).

## Interfaces to later stages

- Frequency-domain loop model: TDC term = floor formula with INL variance
  correction `L = 10·log10[(2πf_out·dt)²·(1+12·Var(INL))/(12·f_ref)]`.
- Spur model = sawtooth error tone × DSM shaping × loop transfer.
- Time-domain lock simulation uses `TDC.quantize()` sample by sample, which
  includes dead-zone / limit-cycle behavior automatically.
- Not yet modeled: TDC input-referred jitter, metastability, PVT drift.
