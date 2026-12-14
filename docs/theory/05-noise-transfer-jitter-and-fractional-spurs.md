# Noise Transfer, Jitter Integration, and Fractional Spurs

*中文摘要：本文推导各噪声源的传递函数与抖动积分，说明砖墙近似为何低估约 43%（78 fs 先验 vs 真实传递函数 111 fs），并给出分数杂散位置 α·fref 与 −48.9 dBc 幅度的推导。*

**Abstract**—Each noise source reaches the ADPLL output through a
known transfer function: TDC and reference noise through the
low-pass $L/(1+L)$, DCO phase noise and frequency-quantization noise
through the high-pass $1/(1+L)$. Integrating through the real
transfer functions gives 111 fs rms total jitter at the 771 kHz
optimum (TDC/DCO/quantization $= 81/63/42$ fs), superseding the
optimistic 78 fs brick-wall prior. The fractional sawtooth spur sits
at $\alpha f_{\mathrm{ref}}$ with detector-equivalent level
$\approx-48.9$ dBc for a 1 ps TDC.

**Index Terms**—Noise transfer function, jitter integration,
fractional spur, sensitivity function.

## I. Introduction

Bandwidth selection is the central ADPLL trade-off: widen the loop
to suppress DCO noise, narrow it to reject TDC noise. This part
makes the trade-off quantitative and corrects the brick-wall
shortcut that the early design prior relied on.

## II. Transfer Functions

With $L(z)$ from Part 4, define the complementary sensitivity and
sensitivity

$$
T(z) = \frac{L(z)}{1+L(z)}, \qquad
S(z) = \frac{1}{1+L(z)}, \qquad T + S = 1.
\tag{1}
$$

![Noise transfer functions](../../figures/theory/fig09_noise_transfer.png)

**Fig. 1.** $|T|$ (TDC/reference path) and $|S|$ (DCO path) for the
800 kHz design. Note the $\approx$1.3 dB peaking of $|T|$ near
$f_c/3$ and the slow roll-off of both functions.

Input-referred TDC noise and reference noise are shaped by $T$;
free-running DCO phase noise and DCO frequency-quantization noise
(Part 3, Eq. (6)) are shaped by $S$, the latter after its
$1/f^2$ frequency-to-phase conversion. For uncorrelated sources the
output spectrum is the power sum

$$
\mathcal{L}_{\mathrm{out}}(f) =
|T|^2 \mathcal{L}_{\mathrm{TDC}}
+ |S|^2 \left[\mathcal{L}_{\mathrm{DCO}}(f)
+ \mathcal{L}_q(f)\right]
\quad (+\ |T|^2 \mathcal{L}_{\mathrm{ref}}\ \text{if modeled}).
\tag{2}
$$

![Output spectrum](../../figures/theory/fig14_output_spectrum.png)

**Fig. 2.** Output phase-noise budget from (2) at $f_c = 800$ kHz,
LC preset. Reference noise is not included in the current model.

## III. Jitter Integration and the Brick-Wall Correction

RMS timing jitter from a single-sideband spectrum is

$$
\sigma_t = \frac{1}{2\pi f_0}
\sqrt{2 \int_{f_1}^{f_2} \mathcal{L}_{\mathrm{out}}(f)\,df},
\tag{3}
$$

with $\mathcal{L}$ in linear units; integration limits and spur
inclusion must always be stated (here 100 Hz to $f_{\mathrm{ref}}/2$,
spurs excluded). The brick-wall approximation replaces $|T|^2$ by a
rectangle of width $f_c$ and $|S|^2$ by its complement. It errs
twice: the true noise bandwidth is $\approx$2.04$f_c$ (Part 4), and
$|S|^2$ rolls off slowly below $f_c$, admitting DCO noise the
rectangle rejects.

![Jitter versus bandwidth](../../figures/theory/fig10_jitter_vs_fc.png)

**Fig. 3.** Real-transfer-function jitter components versus
crossover. The optimum is a broad 650–850 kHz plateau.

**TABLE I. Jitter budget at the optimum ($f_c = 771$ kHz, LC preset)**

| Source | Brick-wall | Real TF |
|---|---|---|
| TDC (1 ps) | — | 80.9 fs |
| DCO (LC preset) | — | 63.1 fs |
| Frequency quantization | — | 42.4 fs |
| **Total (RSS)** | **$\approx$78 fs** | **111.0 fs** |

The optimum *bandwidth* survives the correction (771 kHz, broad
plateau); the jitter *expectation* does not (+43%). At the 800 kHz
design point the total is 111.1 fs (82.5/61.6/41.7 fs), so the
design point is effectively optimal. These are linear-model numbers:
the dead-zone limit-cycle residual ($\approx$0.30 ps, Part 6) is a
separate, larger currency and must not be RSS-combined with (3)
without justification.

## IV. Fractional Spurs

The fractional divider advances the resampled phase by $\alpha$
cycles per reference period, producing a sawtooth timing error of
peak-to-peak amplitude $\Delta t$ (one TDC LSB in the idealized
model) at fundamental offset

$$
f_{\mathrm{spur}} = \alpha f_{\mathrm{ref}}
\quad\text{(folded: } \min(\alpha, 1-\alpha) f_{\mathrm{ref}}\text{)}.
\tag{4}
$$

![Spur offset versus alpha](../../figures/theory/fig11_spur_offset_vs_alpha.png)

**Fig. 4.** Spur offset versus fractional word. For
$\alpha < f_c/f_{\mathrm{ref}} \approx 0.02$ the spur falls inside
the loop bandwidth, where $|T| \approx 1$ passes it unsuppressed.

A zero-mean sawtooth of peak-to-peak $A_{\mathrm{pp}}$ has
fundamental peak amplitude $A_{\mathrm{pp}}/\pi$; with
$A_{\mathrm{pp}} = \Delta t = 1$ ps, Part 2 Eq. (6) gives the
detector-equivalent level

$$
P_{\mathrm{spur}} = 20\log_{10}\!\left(f_0 \Delta t\right)
\approx -48.9\ \mathrm{dBc} \quad (3.6\ \mathrm{GHz},\ 1\ \mathrm{ps}),
\tag{5}
$$

independent of $\alpha$ in level, positioned by $\alpha$ in
frequency. The output spur adds $20\log_{10}|T(f_{\mathrm{spur}})|$
and any delta-sigma shaping (not yet implemented, Part 6). INL
(Part 2) modulates the sawtooth shape and redistributes spur power
among harmonics; resolution and INL, not the loop, set the level.

## V. Conclusion

Noise budgeting in this ADPLL is transfer-function bookkeeping:
(1)–(3) with real $|T|$ and $|S|$, never brick walls, and spur
accounting by (4)–(5) with the in-band condition
$\alpha \lesssim 0.02$ flagged as the dangerous corner.

## References

[1] R. B. Staszewski et al., "All-digital PLL and transmitter for
mobile phones," *IEEE J. Solid-State Circuits*, 2005.

[2] A. Hajimiri and T. H. Lee, "A general theory of phase noise in
electrical oscillators," *IEEE J. Solid-State Circuits*, 1998.

[3] F. M. Gardner, *Phaselock Techniques*. Wiley.
