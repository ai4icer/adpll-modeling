# TDC Quantization, Integral Nonlinearity, and Dead-Zone Gain Collapse

*中文摘要：本文推导 TDC 量化噪声地板、INL 对误差方差的贡献，以及锁定残差小于约 0.5 LSB 时死区导致的检测器增益塌陷（描述函数），并给出 1 ps 时 −119.72 dBc/Hz 的核对数字。*

**Abstract**—The time-to-digital converter (TDC) sets the in-band
phase-noise floor of the ADPLL and, through its dead zone, the
nonlinear behavior near lock. We derive the white-quantization floor
($-119.72$ dBc/Hz for a 1 ps TDC at 3.6 GHz out, 40 MHz reference,
matching simulation at $-119.73$ dBc/Hz), the integral-nonlinearity
(INL) correction $1/12 + \mathrm{Var}(\mathrm{INL})$, and the
describing-function gain collapse that invalidates the white-noise
model when the locked residual falls below $\approx$0.5 LSB.

**Index Terms**—Time-to-digital converter, quantization noise, INL,
DNL, dead zone, describing function, bang-bang phase detector.

## I. Introduction

The TDC measures the time error $e[n]$ (Part 1) with resolution
$\Delta t \approx 1$ ps, i.e. about 278 codes across one 3.6 GHz
period. Two regimes must be distinguished: a *busy* input, where
quantization error is well modeled as white noise, and the *locked*
regime, where the residual is smaller than one LSB and the detector
is effectively a three-level device with a dead zone.

## II. Quantization Noise Floor

![TDC transfer and INL](../../figures/theory/fig03_tdc_transfer_inl.png)

**Fig. 1.** (a) TDC transfer characteristic with 0.5 LSB peak bow INL.
(b) INL and the resulting differential nonlinearity (DNL).

For a uniform quantizer with busy input, the error is uniform on
$[-\Delta t/2, \Delta t/2]$ with variance [1]

$$
\sigma_q^2 = \frac{\Delta t^2}{12}.
\tag{1}
$$

Sampled at $f_{\mathrm{ref}}$, the one-sided time-error PSD is
$\sigma_q^2/(f_{\mathrm{ref}}/2)$. Converting time to phase at the
carrier ($\delta\phi = 2\pi f_0\,\delta t$) and using the
single-sideband convention $\mathcal{L} = S_\phi/2$ gives the in-band
floor

$$
\mathcal{L}_{\mathrm{TDC}}
= 10\log_{10}\!\left[\frac{(2\pi f_0 \Delta t)^2}
{12\,f_{\mathrm{ref}}}\right] \ \mathrm{dBc/Hz}.
\tag{2}
$$

![Floor versus resolution](../../figures/theory/fig04_tdc_floor_vs_dt.png)

**Fig. 2.** In-band TDC floor versus resolution from (2). The slope is
20 dB/decade in both $\Delta t$ and $f_0$.

At $\Delta t = 1$ ps, $f_0 = 3.6$ GHz, $f_{\mathrm{ref}} = 40$ MHz,
(2) gives $-119.72$ dBc/Hz; the time-domain model
(`src/tdc_model.py`) simulates $-119.73$ dBc/Hz. Integrated over a
brick-wall loop bandwidth $B$, the TDC jitter contribution is

$$
\sigma_{t,\mathrm{TDC}} = \frac{\Delta t}{\sqrt{12}}
\sqrt{\frac{2B}{f_{\mathrm{ref}}}},
\tag{3}
$$

e.g. 57.7 fs at $B = 800$ kHz. Equation (3) is a prior only: the real
loop noise bandwidth is $\approx$2.04$\times$ the crossover, raising
the true contribution to $\approx$82 fs (Part 5).

## III. INL and DNL

Let $\mathrm{INL}[k]$ (LSB) shift the actual center of code $k$;
thresholds are midpoints of adjacent centers and the decoder returns
the nominal center, so INL appears directly as measurement error
(`src/tdc_model.py:TDC`). DNL$[k]$ is the code width minus 1 LSB.
For a busy input visiting codes uniformly, quantization and INL
errors add in variance:

$$
\sigma_e^2 \;=\; \frac{1}{12} + \mathrm{Var}(\mathrm{INL})
\qquad [\mathrm{LSB}^2],
\tag{4}
$$

so the floor (2) rises by
$10\log_{10}\!\big(1 + 12\,\mathrm{Var}(\mathrm{INL})\big)$ dB.
Shape matters more than peak: a 0.5 LSB-peak bow and a 0.5 LSB-peak
sine have different variances and different spur signatures. A code
with DNL $\le -1$ LSB is missing and breaks monotonicity assumptions
in calibration loops.

## IV. Dead Zone and Gain Collapse

![Gain collapse](../../figures/theory/fig05_gain_collapse.png)

**Fig. 3.** Effective detector gain versus input residual $\sigma$.
The multi-bit TDC gain collapses in the dead zone; an ideal
bang-bang detector (BBPD) gain $\sqrt{2/\pi}/\sigma$ diverges instead.
Markers: time-domain sweep.

When the locked residual $\sigma \lesssim 0.5$ LSB, the input rarely
leaves the central bin: the TDC output is zero most of the time
(88.5% in the baseline simulation at $\sigma \approx 0.32$ ps) and
the incremental gain collapses. For Gaussian input of standard
deviation $\sigma$ (LSB), the describing-function (expected-slope)
gain of the multi-bit quantizer is the sum of the input density at
every threshold,

$$
K_{\mathrm{DF}}(\sigma)
= \sum_{k=-\infty}^{\infty}
\frac{1}{\sigma\sqrt{2\pi}}\,
\exp\!\left[-\frac{(k+\tfrac12)^2}{2\sigma^2}\right]
\qquad [\mathrm{LSB/LSB}].
\tag{5}
$$

Equation (5) reproduces the swept gain point-by-point
($\sigma = 0.2/0.35/0.5$ LSB $\rightarrow$ $K = 0.18/0.82/0.99$;
Table I). At the locked operating point $\sigma \approx 0.318$ ps,
$K_{\mathrm{DF}} \approx 0.73$: the effective loop bandwidth shrinks
by roughly a quarter relative to the linear design, an effect no
white-noise model predicts. The contrast with an ideal BBPD,
$K_{bb} = \sqrt{2/\pi}/\sigma$ [2], is qualitative: BBPD gain grows
as noise shrinks, dead-zone gain vanishes. Applying BBPD
linearization to a multi-bit TDC at this operating point therefore
underestimates the residual systematically (Part 6).

**TABLE I. Detector gain versus residual (model)**

| $\sigma$ (ps) | 0.05 | 0.10 | 0.20 | 0.318 | 0.35 | 0.50 | 1.0 |
|---|---|---|---|---|---|---|---|
| $K_{\mathrm{DF}}$, Eq. (5) | 0 | 0 | 0.18 | 0.73 | 0.82 | 0.99 | 1.00 |
| Time-domain sweep | 0 | 0 | 0.18 | — | 0.82 | 0.99 | $\approx$1 |

## V. Periodic Error and Spurs

A periodic time error of fundamental peak amplitude $e_1$ phase-
modulates the carrier with index $\beta = 2\pi f_0 e_1$; for
$\beta \ll 1$ each first-order sideband is

$$
P_{\mathrm{spur}} \approx 20\log_{10}\!\left(\frac{\beta}{2}\right)
= 20\log_{10}\!\left(\pi f_0 e_1\right) \ \mathrm{dBc},
\tag{6}
$$

before loop shaping. The fractional sawtooth (Part 5) has
peak-to-peak amplitude $\Delta t$, hence $e_1 = \Delta t/\pi$ and
$P_{\mathrm{spur}} = 20\log_{10}(f_0 \Delta t) \approx -48.9$ dBc
at 3.6 GHz, 1 ps — a detector-equivalent level set by resolution and
INL, positioned in frequency by the fractional word.

## VI. Conclusion

Equation (2) budgets the TDC floor when the input is busy; (4) prices
INL; (5) marks where both stop applying. A 1 ps TDC at this operating
point lives in the dead-zone regime, so jitter must be reported in
two currencies: linear-model jitter and limit-cycle residual
(Parts 5–6).

## References

[1] W. R. Bennett, "Spectra of quantized signals," *Bell Syst. Tech.
J.*, 1948.

[2] M. H. Perrott, bang-bang PLL modeling literature; see also
digital PLL reviews citing $K_{bb}=\sqrt{2/\pi}/\sigma_{\Delta t}$
for the random-noise regime.

[3] R. B. Staszewski et al., "All-digital PLL and transmitter for
mobile phones," *IEEE J. Solid-State Circuits*, 2005.
