# DCO Phase Noise and $K_{\mathrm{DCO}}$ Nonlinearity

*中文摘要：本文用 Leeson 与 Hajimiri–Lee 框架解释 DCO 相位噪声三段谱（1/f³、1/f²、平坦底），给出 LC/ring 预设与电容阵列三次律导致的步长 9 倍跨度，并推导频率量化噪声谱。预设值为假设，非实测。*

**Abstract**—The digitally controlled oscillator (DCO) contributes
the high-offset phase noise of the ADPLL and, through its tuning
nonlinearity, a carrier-dependent loop gain. We summarize the Leeson
and Hajimiri–Lee views, define the three-segment spectrum used in
`src/dco_model.py` (LC preset $-124$ dBc/Hz at 1 MHz offset, an
assumption calibrated to public typical values, not a measurement),
derive the capacitor-bank cubic law $\Delta f \propto f_0^3$ (9$\times$
step span over 2.4–5 GHz), and the unshaped frequency-quantization
noise spectrum.

**Index Terms**—Digitally controlled oscillator, phase noise, Leeson
model, impulse sensitivity function, $K_{\mathrm{DCO}}$, quantization
noise.

## I. Introduction

Outside the loop bandwidth the output spectrum is the DCO spectrum
(Part 5), so the DCO model must be right in shape even where its
absolute level is an assumption. Inside the loop, what matters is
the local tuning step $\Delta f$ (Hz/LSB), which sets the plant gain
$g$ of Part 1 and varies strongly with carrier.

## II. Leeson and Hajimiri–Lee Models

Leeson's model [1] writes the single-sideband phase noise at offset
$f$ schematically as

$$
\mathcal{L}(f) \approx
\frac{F k T}{2 P_{\mathrm{sig}}}
\left[1 + \left(\frac{f_0}{2 Q f}\right)^{\!2}\right]
\left(1 + \frac{f_{\mathrm{corner}}}{f}\right),
\tag{1}
$$

with noise factor $F$, signal power $P_{\mathrm{sig}}$, tank quality
factor $Q$, and flicker corner $f_{\mathrm{corner}}$. It predicts the
three canonical regions: $1/f^3$ (upconverted flicker), $1/f^2$
(white noise integrated into phase), and a flat floor.
Hajimiri and Lee [2] explain *which* device noise reaches the phase:
noise injected near the waveform zero crossings, weighted by the
impulse sensitivity function (ISF) $\Gamma(\theta)$, converts to
phase; the dc component of $\Gamma$ upconverts flicker noise, so
waveform symmetry suppresses the $1/f^3$ region. For behavioral
modeling we keep the spectral shape and anchor the level.

## III. Three-Segment Spectrum and Presets

The model spectrum (`src/dco_model.py:pn_linear`) is anchored at the
*total* $\mathcal{L}(1\ \mathrm{MHz})$:

$$
\mathcal{L}(f) =
10^{\mathcal{L}_{1\mathrm{M}}/10}
\left(\frac{10^6}{f}\right)^{\!2}
\frac{1 + f_{\mathrm{corner}}/f}{1 + f_{\mathrm{corner}}/10^6}
+ 10^{\mathcal{L}_{\mathrm{floor}}/10}.
\tag{2}
$$

![DCO spectra](../../figures/theory/fig06_dco_spectra.png)

**Fig. 1.** LC and ring DCO presets from (2), with the LC $1/f^3$ and
$1/f^2$ components. Presets are assumptions, not measurements.

**TABLE I. DCO presets (model assumptions)**

| Preset | $\mathcal{L}$(1 MHz) | $f_{\mathrm{corner}}$ | Floor |
|---|---|---|---|
| LC | $-124$ dBc/Hz | 300 kHz | $-160$ dBc/Hz |
| Ring | $-105$ dBc/Hz | 1 MHz | $-150$ dBc/Hz |

The LC level is calibrated to publicly reported typical values for
GHz LC oscillators; the ring preset is an order-of-magnitude sweep
center (published ring DCOs span a wide range with power and
topology). Jitter figures move with these presets and must be quoted
with them. At fixed offset, phase noise scales roughly as $f_0^2$
for the same resonator and power, i.e. $\pm20\log_{10}(f_0/3.6\
\mathrm{GHz})$ dB across the band (`with_f0` in the model).

Integrated free-running jitter between offsets $f_1$ and $f_2$
follows from $\sigma_\phi^2 = 2\int \mathcal{L}(f)\,df$ (Part 5);
the model evaluates the integral of (2) in closed form and
cross-checks it numerically.

## IV. Tuning Curve and the Cubic Law

For an LC tank, $f = 1/\sqrt{LC}$, so

$$
\frac{df}{dC} = -\frac{f}{2C} \propto f^3,
\tag{3}
$$

and one fixed unit capacitor produces a frequency step

$$
\Delta f(f_0) = \Delta f_{\mathrm{nom}}
\left(\frac{f_0}{f_{\mathrm{nom}}}\right)^{\!3}.
\tag{4}
$$

![KDCO versus carrier](../../figures/theory/fig07_kdco_vs_f0.png)

**Fig. 2.** Fine step $\Delta f \propto f_0^3$ (9$\times$ span) and
plant gain $g = \Delta f\,T_{\mathrm{ref}}/f_0 \propto f_0^2$
(4.34$\times$ span) over 2.4–5 GHz.

With $\Delta f = 10$ kHz at 3.6 GHz, the step is 2.96 kHz at
2.4 GHz and 26.8 kHz at 5 GHz. Real DCOs split coarse/fine banks
and sub-bands to contain this span, but the loop sees the local step
either way; Part 4 turns (4) into the gain-scheduling law. The exact
code-to-frequency map consistent with (3),

$$
f(\mathrm{code}) = \frac{f_0}{\sqrt{1 - \mathrm{code}\cdot
2\Delta f/f_0}},
\tag{5}
$$

and its inverse are implemented in the model. A bow-shaped
$K_{\mathrm{DCO}}$ variation across the fine range,
$K(x) = K_0\big(1 + \epsilon(1-x^2)\big)$, $x\in[-1,1]$, is
available for mismatch studies.

## V. Frequency-Quantization Noise

The DCO code is an integer updated at $f_{\mathrm{ref}}$; treating
the step error as white with variance $\Delta f^2/12$, the one-sided
frequency-noise PSD and its phase-noise equivalent are

$$
S_f = \frac{\Delta f^2/12}{f_{\mathrm{ref}}/2},
\qquad
\mathcal{L}_q(f) = \frac{S_f}{2f^2}
= \frac{\Delta f^2}{12 f_{\mathrm{ref}} f^2}.
\tag{6}
$$

At $\Delta f = 10$ kHz, $\mathcal{L}_q(1\ \mathrm{MHz}) =
-126.8$ dBc/Hz, falling at $-20$ dB/decade. This is the *unshaped*
(no delta-sigma dither) worst case; it contributes $\approx$42 fs
of the 111 fs linear jitter budget (Part 5). Deterministic
quantization can instead produce limit cycles and tones, violating
the white assumption (Part 6).

## VI. Conclusion

The DCO enters the loop twice: as a noise source with the
three-segment spectrum (2), and as a nonlinear actuator whose step
obeys the cubic law (4). Both effects are first-order in the jitter
budget and in loop-gain variation across the band.

## References

[1] D. B. Leeson, "A simple model of feedback oscillator noise
spectrum," *Proc. IEEE*, 1966.

[2] A. Hajimiri and T. H. Lee, "A general theory of phase noise in
electrical oscillators," *IEEE J. Solid-State Circuits*, 1998.

[3] B. Razavi, "A study of phase noise in CMOS oscillators,"
*IEEE J. Solid-State Circuits*, 1996.
