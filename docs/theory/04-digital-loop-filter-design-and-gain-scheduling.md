# Digital Loop Filter Design, Stability, and Gain Scheduling

*中文摘要：本文给出数字 PI 环路滤波器的 z 域设计方程（零点置于 fc/4、Kp 由 |L(fc)|=1 精确求解）、相位裕度与延迟的关系，以及时间误差单位下 ∝(3.6GHz/f0)² 的增益调度律。*

**Abstract**—We design the digital proportional–integral (PI) loop
filter in the $z$-domain for the time-error plant of Part 1. With
the PI zero at $f_c/4$ and $K_p$ solved exactly for $|L(f_c)| = 1$,
the 800 kHz design at 3.6 GHz gives $K_p = 1.729$, $K_i = 0.0543$,
phase margin $72.6^\circ$, and 1.33 dB closed-loop peaking at one
sample of loop delay. Because the plant gain scales as $f_0^2$,
scheduling $K_{p,i} \propto (3.6\ \mathrm{GHz}/f_0)^2$ holds the
crossover fixed across the 2.4–5 GHz band.

**Index Terms**—Digital loop filter, $z$-domain design, phase
margin, gain scheduling, loop delay.

## I. Introduction

The loop filter is the one block that is exactly known: its
coefficients are numbers in a register. Design therefore means
choosing crossover, zero placement, and scheduling so that stability
and noise bandwidth survive carrier, delay, and $K_{\mathrm{DCO}}$
variation.

## II. PI Structure and Design Equations

The filter and open loop (Part 1, Eq. (3)) are

$$
C(z) = K_p + \frac{K_i}{1-z^{-1}}, \qquad
L(z) = C(z)\,\frac{g}{1-z^{-1}}\,z^{-d}.
\tag{1}
$$

The PI zero sits at $z_0 = K_p/(K_p+K_i)$. Placing it at
$f_z = f_c/4$ with the low-frequency approximation
$1-z^{-1} \approx j2\pi f/f_{\mathrm{ref}}$ gives

$$
\frac{K_i}{K_p} = \frac{2\pi f_z}{f_{\mathrm{ref}}}
= \frac{\pi f_c}{2 f_{\mathrm{ref}}} \equiv r,
\tag{2}
$$

(the exact matched-zero form $r = e^{2\pi f_z/f_{\mathrm{ref}}}-1$
differs by $\approx$1.6% at $f_c = 800$ kHz; the model uses (2) and
then removes the magnitude error exactly). Solving $|L(f_c)| = 1$
on the unit circle,

$$
K_p = \frac{\left|1-e^{-j\Omega_c}\right|}
{g\,\left|1 + r\big/\left(1-e^{-j\Omega_c}\right)\right|},
\qquad K_i = r K_p, \qquad
\Omega_c = \frac{2\pi f_c}{f_{\mathrm{ref}}}.
\tag{3}
$$

![Loop Bode plot](../../figures/theory/fig08_loop_bode.png)

**Fig. 1.** Open- and closed-loop magnitude (top) and open-loop
phase (bottom) for the 800 kHz design, $d=1$, evaluated on
$z = e^{j2\pi f/f_{\mathrm{ref}}}$.

**TABLE I. PI design table (3.6 GHz, zero at $f_c/4$, $d=1$)**

| $f_c$ | $K_p$ | $K_i$ | PM | Peaking | Noise BW |
|---|---|---|---|---|---|
| 300 kHz | 0.655 | 0.0077 | $74.7^\circ$ | 1.30 dB | 588 kHz |
| 500 kHz | 1.087 | 0.0213 | $73.9^\circ$ | 1.31 dB | 996 kHz |
| 650 kHz | 1.409 | 0.0360 | $73.2^\circ$ | 1.32 dB | 1311 kHz |
| 771 kHz | 1.667 | 0.0505 | $72.7^\circ$ | 1.32 dB | 1570 kHz |
| 800 kHz | 1.729 | 0.0543 | $72.6^\circ$ | 1.33 dB | 1633 kHz |
| 1 MHz | 2.153 | 0.0845 | $71.8^\circ$ | 1.34 dB | 2075 kHz |

Two features are intrinsic, not tuning errors. First, $\approx$1.3 dB
of closed-loop peaking accompanies the $f_c/4$ zero at
$\approx$73$^\circ$ phase margin; adding a pole to suppress it costs
margin and can make peaking worse in this model (a 2 MHz pole:
PM $58^\circ$, peaking 1.67 dB). Budget the peaking. Second, the
noise bandwidth $\int_0^{f_{\mathrm{ref}}/2}|L/(1+L)|^2 df$ is
$\approx$2.04$\times f_c$, which is why brick-wall jitter budgeting
underestimates (Part 5).

## III. Delay and Phase Margin

Pure delay rotates phase without changing magnitude, so each extra
sample costs

$$
\Delta\mathrm{PM} = 360^\circ\,\frac{f_c}{f_{\mathrm{ref}}}
\quad\text{per sample},
\tag{4}
$$

i.e. $7.2^\circ$ at $f_c = 800$ kHz (measured in the model:
$d = 0/1/2/3 \rightarrow$ PM $79.8/72.6/65.4/58.2^\circ$ at
800 kHz). The design stays stable at $d=3$ with margin to spare;
the nonlinear failure boundary in the $(f_c, d)$ plane is mapped in
Part 6. The practical rule is accounting: count TDC conversion,
filter pipeline, and DCO update delay exactly once in $d$ — an
off-by-one here is a $7^\circ$ margin error.

## IV. Gain Scheduling Across the Band

From Part 3, $\Delta f \propto f_0^3$ and $g = \Delta f
T_{\mathrm{ref}}/f_0 \propto f_0^2$: the plant gain spans
$4.34\times$ over 2.4–5 GHz (0.03086 / 0.06944 / 0.13396
ps/code/sample), not the $9\times$ of the step alone. Holding $L(z)$
invariant therefore requires

$$
K_{p,i}(f_0) = K_{p,i}(3.6\ \mathrm{GHz})
\left(\frac{3.6\ \mathrm{GHz}}{f_0}\right)^{\!2}.
\tag{5}
$$

Without scheduling, the 771 kHz design drifts to $\approx$373 kHz
at 2.4 GHz and $\approx$1.46 MHz at 5 GHz, with peaking swinging
2.37 dB to 0.80 dB; with (5) the crossover stays at $\approx$773 kHz
at all three band points. Equation (5) is tied to time-error units:
in FCW-normalized phase units the exponent changes and the law must
be re-derived. For an arbitrary measured $K_{\mathrm{DCO}}(f_0)$ the
general form is $K_{p,i} \propto f_0/K_{\mathrm{DCO}}(f_0)$.

## V. Coefficient Quantization Note

$K_i \approx 0.05$ demands enough fractional bits that rounding does
not move the zero: a relative $K_i$ error $\delta$ shifts $f_z$ by
the same fraction. The behavioral model keeps coefficients in
floating point; a fixed-point implementation should verify PM and
peaking after rounding, especially at the band edges where (5)
scales $K_i$ by $2.25\times$ (2.4 GHz) to $0.52\times$ (5 GHz).

## VI. Conclusion

Equations (2)–(3) design the PI filter exactly at the chosen
crossover, (4) prices pipeline delay, and (5) holds the design
across a $4.34\times$ plant-gain span. The remaining question —
which $f_c$ — is a noise question, answered next.

## References

[1] R. B. Staszewski et al., "All-digital PLL and transmitter for
mobile phones," *IEEE J. Solid-State Circuits*, 2005.

[2] F. M. Gardner, *Phaselock Techniques*. Wiley.

[3] R. E. Best, *Phase-Locked Loops: Design, Simulation, and
Applications*. McGraw-Hill.
