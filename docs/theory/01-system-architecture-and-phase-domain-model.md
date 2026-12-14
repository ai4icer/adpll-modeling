# System Architecture and Phase-Domain Model of a Fractional-N All-Digital PLL

*中文摘要：本文给出全数字分数分频锁相环的系统架构与相位域（时间误差）模型，定义植物增益与开环传递函数，作为后续五篇的共同记号基础。所有数字均为行为级模型假设下的结果，非流片实测。*

**Abstract**—This note defines the architecture and the discrete-time
phase-domain model used throughout this repository: a fractional-N
all-digital phase-locked loop (ADPLL) composed of a time-to-digital
converter (TDC), a digital proportional–integral (PI) loop filter, and a
digitally controlled oscillator (DCO). Phase error is carried in
time units (picoseconds), which makes the plant gain, the gain-scheduling
law, and the detector dead zone explicit. The baseline is a 40 MHz
reference, a 2.4–5 GHz output (default 3.6 GHz, $N=90$), a $\approx$1 ps
TDC, a $\approx$10 kHz DCO fine step at 3.6 GHz, and a loop crossover
near 800 kHz. All results are behavioral-model estimates under stated
assumptions, not silicon measurements.

**Index Terms**—All-digital PLL, fractional-N synthesis, phase-domain
model, time-to-digital converter, digitally controlled oscillator.

## I. Introduction

Replacing the analog phase detector, charge pump, and loop filter of a
conventional PLL with a TDC, a digital filter, and a DCO removes the
large passive filter, makes the loop programmable, and ports across
process nodes [1]. The price is quantization: the TDC quantizes phase,
the DCO quantizes frequency, and the fractional divider injects a
periodic timing error. This series treats each mechanism analytically
and checks it against the runnable models in `src/`.

## II. Architecture

![Architecture](../../figures/theory/fig01_architecture.png)

**Fig. 1.** Fractional-N ADPLL architecture. The feedback path is a
variable-phase resampling of the DCO edge rather than a physical divider
chain; the fractional word $\alpha$ sets the average division ratio.

The output frequency is

$$
f_0 = N f_{\mathrm{ref}}, \qquad N = N_{\mathrm{int}} + \alpha,
\quad 0 \le \alpha < 1,
\tag{1}
$$

with $f_{\mathrm{ref}} = 40$ MHz and $N = 90$ at the 3.6 GHz default
point. Table I lists the baseline.

**TABLE I. Model baseline (assumptions, not silicon)**

| Parameter | Value |
|---|---|
| Reference $f_{\mathrm{ref}}$ | 40 MHz ($T_{\mathrm{ref}}=25$ ns) |
| Output $f_0$ | 2.4–5 GHz, default 3.6 GHz |
| TDC resolution $\Delta t$ | $\approx$1 ps (swept 0.25–10 ps) |
| DCO fine step $\Delta f$ | $\approx$10 kHz at 3.6 GHz |
| Loop crossover $f_c$ | $\approx$800 kHz design (771 kHz optimum) |
| Loop delay $d$ | 1 reference sample (baseline) |

## III. Phase-Domain Model

![Phase-domain signal flow](../../figures/theory/fig02_phase_domain.png)

**Fig. 2.** Discrete-time phase-domain model in time-error units.
One update occurs per reference cycle.

Let $e[n]$ be the sampled time error in picoseconds (reference edge
minus resampled DCO edge, wrapped to one DCO period). The TDC reports
$e[n]$ quantized to $\Delta t$; the PI filter converts it to a DCO code;
the DCO integrates frequency into phase. A one-code frequency step
$\Delta f$ held for one reference period drifts the time error by

$$
g \;=\; \frac{\Delta f}{f_0}\,T_{\mathrm{ref}}
\qquad [\mathrm{ps/code/sample}],
\tag{2}
$$

the *plant gain*. At 3.6 GHz with $\Delta f = 10$ kHz,
$g = 0.06944$ ps/code/sample (`src/loop_model.py:plant_gain_ps`).
The linearized open loop is therefore

$$
L(z) = \left(K_p + \frac{K_i}{1-z^{-1}}\right)
       \frac{g}{1-z^{-1}}\, z^{-d},
\tag{3}
$$

where $K_p$ has units of code/ps, $K_i$ is the per-sample integral
coefficient, and $d$ counts every pipeline delay exactly once
(TDC conversion, filter computation, DCO update). Equation (3) is the
single most reused relation in this series: stability (Part 4), noise
transfer (Part 5), and failure boundaries (Part 6) are all statements
about it or about where it breaks.

Time units are a deliberate choice. In phase (radian) units the
detector gain scales with $f_0$ and the scheduling law changes form;
in time units the TDC gain is unity by construction and all carrier
dependence sits in $g$ (Part 4, Sec. IV).

## IV. Where the Linear Model Applies

Equation (3) assumes (i) the TDC input is "busy" enough that
quantization error is white and uncorrelated, (ii) the DCO step is
locally constant, and (iii) $e[n]$ stays inside one DCO period so no
cycle slips occur. Each assumption has a named failure regime treated
later: dead-zone gain collapse when the locked residual
$\sigma \lesssim 0.5$ LSB (Part 2), $K_{\mathrm{DCO}}$ variation across
the band (Part 3), and limit cycles, phase ambiguity, and capture
limits (Part 6).

## V. Conclusion

The ADPLL is modeled as a sampled feedback loop in time-error units
with plant gain (2) and open loop (3). Every subsequent part either
designs a block of Fig. 2 or quantifies a way the linearization fails.

## References

[1] R. B. Staszewski et al., "All-digital PLL and transmitter for
mobile phones," *IEEE J. Solid-State Circuits*, 2005.

[2] F. M. Gardner, *Phaselock Techniques*. Wiley.

[3] B. Razavi, *Design of Analog CMOS Integrated Circuits*.
McGraw-Hill. (PLL chapter.)
