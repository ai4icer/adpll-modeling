# DSM model notes: noise shaping and fractional tones

Behavioral model (`src/dsm_model.py`), pure standard library.
All numbers below are model estimates under the stated assumptions,
not silicon measurements. Reproduce with `python3 src/dsm_model.py`.

## What is modeled

The delta-sigma modulator dithers the feedback divider so the average
division is `N + alpha` (`0 <= alpha < 1`), shaping its quantization
error as `(1 - z^-1)^L`: first-order error feedback (`L = 1`, divider
increments in {0, 1}) and MASH 1-1-1 (`L = 3`, increments in [-3, 4] —
the wider swing is the price of third-order shaping and sizes the
divider/DTC range).

## In-band shaped-noise suppression

Average shaped-noise power gain inside the loop bandwidth, relative to
unshaped white quantization noise of the same variance (f_ref = 40 MHz;
excludes quantizer variance, loop transfer and detector/DTC
cancellation, so this is a relative figure, not an output dBc/Hz):

| Loop BW | Order-1 | MASH 1-1-1 |
|---|---|---|
| 100 kHz | -40.8 dB | -116.7 dB |
| 600 kHz | -25.3 dB | -70.0 dB |
| 1 MHz | -20.9 dB | -56.7 dB |

The shaped noise piles up near f_ref/2 (+6.02 dB per order at
Nyquist); the loop must reject it there. Widening the loop bandwidth
admits shaped noise fast — between 100 kHz and 1 MHz the MASH in-band
gain rises by 60 dB — which is one reason the ~600 kHz fixed LC
bandwidth recommended in the README should not be widened casually.

## Fractional tones and the near-integer problem

A first-order DSM with rational alpha is periodic: its error is tones,
not white noise, on a grid of `f_ref * min(alpha, 1 - alpha)`.
Near-integer division (alpha -> 0 or 1) puts that grid at a low
offset, inside the loop bandwidth, where shaping is weakest.
Measured on 8192-cycle sequences (peak tone at offset <= 1 MHz,
dB relative to one divider LSB, sequence domain before loop transfer):

| alpha | Tone grid | Order-1 peak | MASH 1-1-1 peak |
|---|---|---|---|
| 0.25 | 10 MHz | none in band | none in band |
| 0.10 | 4 MHz | -85.4 dB/LSB | -86.2 dB/LSB |
| 0.01 | 400 kHz | -34.2 dB/LSB @ 400 kHz | -67.7 dB/LSB @ 801 kHz |
| 0.99 | 400 kHz | -34.1 dB/LSB @ 400 kHz | -67.6 dB/LSB @ 801 kHz |

So at alpha = 0.01 / 0.99 with a ~600 kHz loop bandwidth, the
first-order tone sits in-band at only ~34 dB below one divider LSB,
while MASH 1-1-1 suppresses the in-band peak by a further ~33 dB.
These are sequence-domain levels: apply the loop transfer (and any
DTC cancellation) before quoting an output spur in dBc. FFT levels
are approximate when the sequence period does not divide the FFT
length (spectral leakage); see `peak_tone` docstring.

## Caveats

- White-quantization-error assumption behind the shaping integral;
  the periodic-tone measurement above is the corrective for rational
  alpha. Dithering the DSM input would break the tones up at the cost
  of a higher white floor — not modeled here.
- No DTC cancellation, no divider-delay mismatch, no TDC dead-zone
  interaction. Those set the residual spur in a real design once the
  shaped sequence is this clean.

## DTC residual, spur budget, and dual reporting (Day 6)

`src/dsm_spur_model.py` separates the two DSMs. The divider DSM above
leaves a detector sawtooth (pp = T_DCO) that a DTC cancels; gain-error
residual beta gives an in-band fractional spur of about
20*log10(beta*|H_lp(f_tone)|) dBc at f_tone = f_ref*min(alpha,1-alpha).
Near-integer alpha < fc/f_ref (~0.014 at fc = 556 kHz) is the danger
zone: beta = 1% -> -39.8 dBc at alpha = 0.001, and -60 dBc needs
beta <= ~0.1%. MASH 1-1-1 division shapes the residual too: same
beta = 1% gives -59.2 dBc and 165 fs dead-zone residual (vs 878 fs
first-order). Below beta ~ 0.1% the floor is the TDC dead-zone limit
cycle (~297 fs, -47 dBc), not the DTC.

The DCO frequency-quantization DSM is different: its shaped noise
exits through H_hp ~ 1 at high offsets, so Nyquist pile-up (4^L)
punishes high order. Integrated 100 Hz-20 MHz (good reference tier,
fc = 556 kHz, 3.6 GHz) the quant component is 49.6 / 18.0 / 23.8 /
39.5 fs for order 0/1/2/3 -- first order is optimal, total linear
jitter 208.3 -> 203.1 fs. Linear PSD jitter, dead-zone residual, and
spur level are reported side by side and never RSS-combined.

## Background DTC calibration: holding beta under drift (LMS)

The -60 dBc budget above (beta <= ~0.1%) cannot be held by a one-time
foreground trim if beta drifts with temperature/supply, so
`src/dtc_cal_model.py` models background LMS calibration: correlate
the TDC residual against the digitally known fractional sawtooth
s[n] in [-0.5, 0.5) cycles, beta_hat += mu*y[n]*s[n]/T_DCO. With
observation noise sigma_w (ps, uncorrelated with s; near-integer
alpha so |H_lp| ~ 1, other loop dynamics lumped into sigma_w):

- convergence tau = 12/mu reference cycles (mu = 1e-3 -> 0.30 ms at
  40 MHz; settles from beta = 1% to under the 0.1% budget in
  ~32k cycles = 0.8 ms, Monte Carlo);
- steady-state Var(beta_err) = mu*sigma_w^2/(2*T_DCO^2) with the TDC
  quantization dt^2/12 included in sigma_w^2: mu = 1e-3,
  sigma_w = 0.3 ps gives beta_rms = 0.0034% analytic / 0.0044%
  simulated -- 25x under the 0.1% budget, i.e. the DTC spur line
  drops from -39.8 dBc (fixed beta = 1%) to below the TDC dead-zone
  limit-cycle floor (~-47 dBc), which then binds instead;
- the catch is the dead zone: undithered, the residual sawtooth fits
  inside +-dt/2 once |beta_err| < dt/T_DCO = 0.36%, the LMS gradient
  vanishes, and calibration stalls at -48.7 dBc -- failing -60 dBc.
  Monte Carlo dither sweep (mu = 1e-3): sigma_w = 0 / 0.05 / 0.10 /
  0.15 / 0.20 ps -> spur -48.7 / -51.2 / -55.1 / -63.2 / -87.3 dBc,
  so ~0.15-0.2 ps of detector noise (reference/DCO jitter plus the
  loop limit cycle already present) is enough to linearize the
  quantizer and break through; more dither only raises beta_rms;
- drift tracking is free at any plausible rate: lag =
  12*r/(mu*f_ref), so even r = 36%/h lags by 0.000003% at mu = 1e-3.
  The binding constraint is dither, not bandwidth.

Spur tones remain excluded from the PSD integral (dual reporting):
the default operating point (208 fs, 100 Hz-20 MHz, good reference
tier) is unchanged; calibration moves only the spur line. Model
estimates under the stated assumptions, not silicon measurement.
