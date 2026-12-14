# Nonlinear Limit Cycles, Phase Ambiguity, and Failure Boundaries

*中文摘要：本文分析死区极限环残差（约 0.30 ps）、相位模糊与捕获范围（约 ±3 MHz）、以及反例扫描得到的失效边界（延迟 +9 采样临界、KDCO 单独 ×8 不失稳、α 近整数残差约 3 倍）；DSM/DTC 部分为明确标注的理论预测，尚未实现。*

**Abstract**—Near lock the ADPLL is a nonlinear sampled system: the
TDC dead zone sustains a limit cycle with $\approx$0.30 ps rms
residual that dwarfs the 111 fs linear jitter prediction, fractional
words near an integer triple the residual, and stability fails first
under combined gain-and-delay stress rather than any single
parameter. We summarize the counterexample sweep that maps these
boundaries and state delta-sigma (DSM) and digital-to-time converter
(DTC) mitigation as clearly labeled theory predictions — neither is
implemented in the current model.

**Index Terms**—Limit cycle, dead zone, false lock, capture range,
delta-sigma modulation, digital-to-time converter.

## I. Introduction

Parts 1–5 linearized. This part reports where linearization fails,
using a fixed-seed time-domain sweep ($\approx$230 operating points,
20,000 reference cycles each) around the 800 kHz design point.
Failure criteria: instability (tail residual rms $>10$ ps or cycle
slipping), limit cycle (periodic tail, peak-to-peak $>0.2$ ps),
phase ambiguity (correct frequency, phase offset by $kT_{\mathrm{DCO}}$,
$k\neq0$), and capture failure. All results are behavioral-model
results under the stated assumptions, not silicon data.

## II. Dead-Zone Limit Cycle

With a $\pm0.5$ ps dead zone and a half-code fractional frequency
drift, the loop cannot rest at zero error: the integrator winds
until the error exits the dead zone, corrects, and repeats. The
baseline orbit has

$$
\sigma_{\mathrm{LC}} \approx 0.297\text{–}0.322\ \mathrm{ps\ rms},
\qquad \text{period} \approx 56\ \text{samples},
\tag{1}
$$

depending on coefficient set. A floor argument explains the scale:
residual confined to a $\Delta t$ dead zone has rms at least of
order $\Delta t/\sqrt{12} = 289$ fs. The residual scales linearly
with the levers that widen the dead zone:

$$
\sigma_{\mathrm{LC}} \approx 0.26\,\Delta t
\qquad\text{and}\qquad
\sigma_{\mathrm{LC}} \approx 0.53\,w_{\mathrm{dz}},
\tag{2}
$$

for TDC resolution $\Delta t$ and dead-zone half-width
$w_{\mathrm{dz}}$ (swept: $\Delta t = 0.25$–$8$ ps $\rightarrow$
0.101–2.055 ps; $w_{\mathrm{dz}} = 0.5$–$4$ ps $\rightarrow$
0.297–2.139 ps). Narrower loop bandwidth worsens the dead-zone
residual (longer in-zone wander) even as it improves linear jitter:
the linear optimum is not the dead-zone optimum. Report both
currencies separately.

## III. Fractional Word Near an Integer

![Residual versus alpha](../../figures/theory/fig12_residual_vs_alpha.png)

**Fig. 1.** Limit-cycle residual versus fractional word $\alpha$ for
assumed residual-sawtooth factors $\beta = 1\%$ and $10\%$
(uncompensated fraction of the sawtooth; assumption, to be replaced
by a real DSM/DTC model).

At $\beta = 1\%$, $\alpha = 0.001$ gives 0.883 ps rms
($\approx$3$\times$ baseline), $\alpha = 0.01$ gives 0.800 ps,
while $\alpha = 0.5$ gives 0.052 ps (the sawtooth averages out).
At $\beta = 10\%$ (poor DTC compensation), $\alpha = 0.001$ reaches
8.26 ps, near the instability criterion. This is the time-domain
face of Part 5's in-band spur condition $\alpha \lesssim 0.02$:
near-integer channels are the design corner.

## IV. Stability and Capture Boundaries

![Stability boundary](../../figures/theory/fig13_stability_fc_delay.png)

**Fig. 2.** Linear phase margin (deg) over design crossover and loop
delay; X marks time-domain instability. The box is the design point
(800 kHz, $d=1$, PM $72.6^\circ$).

**TABLE I. Margins at the 800 kHz design point (model)**

| Stress | Boundary | Design-point margin |
|---|---|---|
| Extra loop delay | $d=10$ critical (7.85 ps), $d=12$ unstable | $\approx$+9 samples |
| $K_{\mathrm{DCO}}$ error alone | $\times8$ still stable (2.35 ps) | $\times8$ |
| Gain $\times$ delay | $\times2{+}d6$, $\times3{+}d4$, $\times4{+}d3$ unstable | combined stress fails first |
| Initial frequency offset | capture $\approx\pm3$ MHz; 3.5 MHz phase-ambiguous; 4 MHz fails | $\approx3.75 f_c$ |
| TDC resolution | no instability to 8 ps; residual $\propto\Delta t$ | jitter-limited, not stability |

Linear PM predicts the boundary well (instability for
PM $\lesssim 15^\circ$), with one quantization-advanced exception
(4 MHz, $d=2$, PM $23.4^\circ$, unstable). Capture at narrower
bandwidth degrades sharply: at $f_c = 200$ kHz a 1 MHz offset
settles phase-ambiguous ($4T_{\mathrm{DCO}}$) and 2 MHz fails.
Phase-ambiguous lock has correct frequency and is indistinguishable
from true lock in a real PLL; harmonic false lock does not occur in
this model, which has no harmonic phase-detection characteristic —
a stated model boundary.

## V. DSM and DTC: Theory Predictions (Not Implemented)

*The following is prediction, not model output. DSM noise shaping
and DTC cancellation are roadmap items; no numbers in this
repository yet include them.*

An $m$-th-order delta-sigma modulator driving the fractional word
shapes quantization error by

$$
\mathrm{NTF}(z) = \left(1-z^{-1}\right)^{m},
\qquad
\left|\mathrm{NTF}\!\left(e^{j2\pi f/f_{\mathrm{ref}}}\right)\right|
= \left[2\sin\!\left(\frac{\pi f}{f_{\mathrm{ref}}}\right)\right]^{m},
\tag{3}
$$

pushing quantization noise out of band where $|S|$ (Part 5) must
then suppress it; realized spectra depend on modulator topology,
input sequence, and idle tones, so (3) alone establishes no spur
level. A DTC instead cancels the predicted fractional timing error
with a programmable delay; its residual is set by calibration,
DTC quantization/INL, and timing alignment — parameterized above
by $\beta$. The sweep's message for both: near-integer $\alpha$
plus imperfect cancellation ($\beta$) is the first-order risk, and
any future implementation must be validated at $\alpha \to 0$, not
only at $\alpha = 0.5$.

## VI. Conclusion

The design point is robust in stability (delay +9 samples,
$K_{\mathrm{DCO}}$ $\times8$, capture $\pm3$ MHz) and fragile in
residual: dead zone, TDC resolution, and near-integer fractional
words scale the limit-cycle error linearly. Linear jitter (111 fs)
and limit-cycle residual ($\approx$300 fs) are different currencies;
confusing them is the main modeling error this series warns against.

## References

[1] R. B. Staszewski et al., "All-digital PLL and transmitter for
mobile phones," *IEEE J. Solid-State Circuits*, 2005.

[2] S. R. Norsworthy, R. Schreier, and G. C. Temes, *Delta-Sigma
Data Converters*. IEEE Press, 1997.

[3] F. M. Gardner, *Phaselock Techniques*. Wiley.
