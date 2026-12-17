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
