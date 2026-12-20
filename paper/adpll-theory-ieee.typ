// adpll-theory-ieee.typ
// PREPRINT in IEEE Transactions style. Independent open-source
// technical manuscript; NOT published by IEEE, not peer reviewed.
// Build: typst compile adpll-theory-ieee.typ
// (LaTeX source with identical content: adpll-theory-ieee.tex)
#set document(
  title: "Behavioral Modeling of a Fractional-N All-Digital PLL: Phase-Domain Theory, Noise Transfer, and Nonlinear Failure Boundaries (Preprint)",
  author: "ai4icer",
  keywords: ("ADPLL", "fractional-N", "phase noise", "jitter", "preprint"),
)
#set page(
  paper: "us-letter",
  margin: (top: 0.75in, bottom: 0.85in, left: 0.65in, right: 0.65in),
  columns: 2,
  header: align(center, text(size: 8pt, tracking: 0.4pt)[
    PREPRINT --- OPEN-SOURCE TECHNICAL MANUSCRIPT
    (IEEE TRANSACTIONS STYLE, NOT PEER REVIEWED)]),
  footer: context align(center, text(size: 9pt)[#counter(page).display()]),
)
#set columns(gutter: 0.25in)
#set text(font: ("New Computer Modern", "Libertinus Serif", "Times New Roman"),
          size: 10pt, lang: "en")
#set par(justify: true, leading: 0.62em, spacing: 0.85em,
         first-line-indent: 1em)
#set heading(numbering: "I.A.", supplement: [])
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em,
  align(center, text(size: 10pt, weight: "regular")[
    #smallcaps[#if it.numbering != none [#counter(heading).display(it.numbering) ]#it.body]]))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em,
  text(size: 10pt, style: "italic", weight: "regular")[
    #counter(heading).display(it.numbering) #it.body])
#set math.equation(numbering: "(1)", supplement: [])
#set figure(supplement: [Fig.], placement: top)
#show figure.caption: it => block(above: 0.4em,
  text(size: 8.5pt)[#it.supplement #it.counter.display(it.numbering).
  #it.body])
#show figure.where(kind: table): set figure(supplement: [Table])
#set table(stroke: none, inset: (x: 4pt, y: 2.5pt))
#show table: set text(size: 8.5pt)
#show raw: set text(size: 8.5pt)

// ---- title block spanning both columns ----
#place(top, scope: "parent", float: true, clearance: 1.2em)[
  #align(center)[
    #text(size: 23pt)[Behavioral Modeling of a Fractional-$N$
    All-Digital PLL: Phase-Domain Theory, Noise Transfer, and
    Nonlinear Failure Boundaries]
    #v(0.9em)
    #text(size: 11pt)[ai4icer]
    #v(0.5em)
    #text(size: 8pt)[PREPRINT. Independent open-source technical
    work in IEEE Transactions style; not published by IEEE and not
    peer reviewed. Author identified by GitHub handle
    `ai4icer`; models, data, and figure scripts:
    https://github.com/ai4icer/adpll-modeling. All results are
    behavioral-model simulations under stated assumptions, not
    silicon measurements.]
  ]
  #v(0.8em)
  #par(first-line-indent: 0pt, justify: true)[
    #text(weight: "bold", style: "italic")[Abstract]---This paper
    presents an open-source, phase-domain behavioral model of a
    fractional-$N$ all-digital phase-locked loop (ADPLL)---time-to-digital
    converter (TDC), digital proportional--integral loop filter, and
    digitally controlled oscillator (DCO)---operating from a 40~MHz
    reference over a 2.4--5~GHz output range (3.6~GHz default,
    $N = 90$). Linear $z$-domain noise-transfer analysis is combined
    with time-domain nonlinear simulation so that both the jitter
    budget and the failure boundaries of the same design point are
    quantified. With a 1~ps TDC (in-band floor $-119.73$~dBc/Hz) and
    an LC DCO preset of $-124$~dBc/Hz at 1~MHz offset (an assumption
    calibrated to public typical values), the reference source---not
    the TDC---is the largest jitter contributor. Integrating from
    100~Hz to 20~MHz, total rms jitter is 134~fs at an optimal loop
    bandwidth of 663~kHz for a premium reference tier, 208~fs at
    556~kHz for a good reference tier (components: reference 174~fs,
    DCO 78~fs, TDC 68~fs, unshaped frequency quantization 50~fs), and
    630~fs at 357~kHz for a cheap reference tier; the earlier
    no-reference result of 111~fs at 777~kHz is retained only as an
    idealized comparison case. A fixed loop bandwidth near 600~kHz is
    recommended for the LC preset. Integration validation confirms
    the default 208~fs point (good tier, 600~kHz) within 1.1% of
    the grid optimum; the best modeled configuration---premium tier
    with a 0.5~ps TDC at $approx$956~kHz---reaches 112~fs over the
    same 100~Hz--20~MHz band, a different configuration from the
    134~fs premium/1~ps point above. Nonlinear simulation further gives
    a $-48.9$~dBc detector-equivalent fractional spur, a
    0.30--0.32~ps rms dead-zone limit cycle, a delay margin of nine
    additional reference samples, standalone $K_("DCO")$ $times 8$
    gain stability, $plus.minus 3$~MHz capture, and a 0.88~ps
    residual at fractional word $alpha = 0.001$. Every number is a
    model result conditioned on stated assumptions, and jitter figures
    are always quoted with their integration band and reference tier.
  ]
  #v(0.4em)
  #par(first-line-indent: 0pt, justify: true)[
    #text(weight: "bold", style: "italic")[Index Terms]---All-digital
    phase-locked loop (ADPLL), behavioral modeling, fractional-$N$
    synthesis, phase noise, jitter, time-to-digital converter,
    digitally controlled oscillator, limit cycle.
  ]
]

= Introduction
<introduction>
Prior art and foundations are reviewed in [1], [2], [12]–[15].
The all-digital phase-locked loop replaces the charge pump, analog loop
filter, and voltage-controlled oscillator of the classical PLL with a
time-to-digital converter (TDC), a digital loop filter, and a digitally
controlled oscillator (DCO) [1][2]. The
architecture is attractive in scaled CMOS because the loop dynamics
become programmable numbers in registers, the design ports across
processes, and fractional-$N$ operation is obtained by dithering the
division ratio rather than by analog phase interpolation. The same
digitization, however, moves the dominant nonidealities into places
where classical analog intuition misleads: TDC quantization and integral
nonlinearity (INL) set an in-band phase-noise floor and a deterministic
fractional spur; the DCO contributes a Leeson-shaped spectrum
[3][4] plus frequency-quantization noise; and the
discrete-time loop, sampled at the reference rate, has delay and
coefficient-quantization effects with no analog counterpart.

Published ADPLL know-how is split between papers, which give equations
and silicon results but rarely runnable models, and proprietary EDA
flows, which give models that cannot be inspected. This manuscript
documents the middle ground built in the `adpll-modeling` open-source
project: small, readable, pure-Python behavioral models of each block,
validated against closed-form theory, Monte Carlo sweeps, and
time-domain simulation, with every assumption stated next to the number
it produces. The contribution is not a new circuit; it is a reproducible
analysis chain whose failure modes are mapped as carefully as its
nominal operating point.

Three results organize the paper. First, the phase-domain model
(Sections~II--V) is exact enough to design the loop in the $z$-domain
and to schedule its gain across a 2.4--5~GHz band. Second, once
reference phase noise is included at realistic tiers, it---not the
TDC---dominates the jitter budget, and the optimal loop bandwidth moves
down by roughly 200~kHz relative to the commonly quoted no-reference
optimum (Section~VI). Reporting a jitter number without its integration
band and reference tier is, in this design space, a category error: the
same loop measures 134, 208, or 630~fs depending only on which crystal
is assumed. Third, the linear model is silent about the effects that
actually break lock---TDC dead-zone limit cycles, near-integer
fractional words, excess delay, and gain error---so Section~VIII maps
those boundaries by direct time-domain counterexample search.

Table~@tab:baseline fixes the baseline. Two honesty rules apply
throughout. (i)~Presets (DCO spectrum, reference tiers) are assumptions
calibrated to publicly reported typical values, not measurements of a
specific device; sensitivity to them is reported wherever it matters.
(ii)~Where a simplified approximation is known to be
optimistic---brick-wall noise bandwidth, no-reference jitter---the paper
says so and gives the corrected number.

#figure(
  align(center)[#table(
    columns: 2,
    align: (left,left,),
    table.header([Parameter], [Value (assumption unless noted)],),
    table.hline(),
    [Architecture], [Fractional-$N$ ADPLL: TDC + digital PI filter +
    DCO],
    [Reference $f_(upright(r e f))$], [40~MHz],
    [Output $f_0$], [2.4--5~GHz, default 3.6~GHz ($N = 90$)],
    [TDC resolution $Delta t$], [$approx$1~ps (swept 0.5--10~ps)],
    [DCO fine step], [$approx$10~kHz at 3.6~GHz, cubic law in $f_0$],
    [LC DCO
    preset], [$cal(L) \( 1 thin upright(M H z) \) = - 124$~dBc/Hz,
    $1 \/ f^3$ corner 300~kHz, floor $- 160$~dBc/Hz],
    [Loop], [Type-II PI, zero at $f_c \/ 4$, delay $d = 1$ sample],
    [Jitter band], [100~Hz--20~MHz ($f_(upright(r e f)) \/ 2$) unless
    stated],
    [Reference tiers], [premium / good (default) / cheap templates,
    Section~@sec:noise],
  )]
  , caption: [Behavioral-Model Baseline and Assumptions]
  , kind: table
  ) <tab:baseline>
= Architecture and Phase-Domain Model
<sec:arch>
The phase-domain formulation follows Staszewski and Balsara [2] and Perrott et al. [10], [16].
Fig.~@fig:arch shows the loop. The TDC measures the time error
$e \[ n \]$ between the reference edge and the resampled DCO phase, in
picoseconds; the digital loop filter (DLF) converts $e \[ n \]$ to a DCO
frequency code; fractional division $N = N_(upright(i n t)) + alpha$ is
realized by accumulating $alpha$ and advancing the feedback phase
accordingly (variable-phase feedback in the sense of [2]).
Working in time-error units rather than phase units is a deliberate
choice: the TDC output, the dead zone, and the limit cycle are all
naturally expressed in picoseconds, and the conversion to phase is a
single factor $2 pi f_0$ applied at the output.

#figure(image("../figures/theory/fig01_architecture.png", width: 92.0%),
  caption: [
    All-digital fractional-$N$ PLL studied here. The TDC reports time
    error $e \[ n \]$ in picoseconds; the digital PI filter drives the
    DCO; fractional division is obtained by variable-phase feedback with
    $N = N_(upright(i n t)) + alpha$.
  ]
, placement: top, scope: "parent")
<fig:arch>

Linearizing about lock, one DCO code step of size $Delta f$ applied for
one reference period advances the output timing by
$Delta f \/ f_(upright(r e f))$ cycles, i.e.~by
$ g #h(0em) = #h(0em) frac(Delta f, f_(upright(r e f)) thin f_0) times 10^12 quad upright(p s \/ c o d e \/ s a m p l e) $<eq:plantgain>
at the detector. At the baseline ($Delta f = 10$~kHz, $f_0 = 3.6$~GHz),
$g = 0.0694$~ps/code/sample. With the PI filter
$ C \( z \) = K_p + frac(K_i, 1 - z^(- 1)) \, $<eq:pi> the open loop,
including $d$ samples of pipeline delay, is
$ L \( z \) = C \( z \) thin frac(g, 1 - z^(- 1)) thin z^(- d) . $<eq:openloop>
The two integrators (one in $C \( z \)$, one the DCO phase accumulation)
make the loop type-II: static phase error to a frequency step is zero,
and the DCO-noise transfer function rolls off as $f^2$ toward the
carrier (Section~@sec:noise). Equations (@eq:plantgain)--(@eq:openloop)
are the entire linear plant; everything else in this paper is either a
noise source injected into it or a nonlinearity that invalidates it.

Because $Delta f$ itself follows a cubic law in $f_0$
(Section~@sec:dco), $g prop f_0^2$ in time-error units: across
2.4--5~GHz the plant gain changes by a factor $\( 5 \/ 2.4 \)^2 = 4.34$.
A fixed-coefficient DLF would therefore let the crossover wander by more
than an octave; Section~@sec:loop schedules
$K_p \, K_i prop \( 3.6 med upright(G H z) \/ f_0 \)^2$ to hold it
fixed. This $f_0^2$ law, not the $9 times$ variation of the raw
frequency step, is the correct scheduling exponent in time-error
units---a distinction that is easy to get wrong and that the model
checks explicitly at three band points.

#figure(image("../figures/theory/fig02_phase_domain.png"),
  caption: [
    Phase-domain signal flow corresponding to (@eq:openloop): detector,
    PI filter, DCO integrator, and pipeline delay $z^(- d)$, with noise
    injection points used in Section~@sec:noise.
  ]
)
<fig:phasedomain>

= TDC Quantization, INL, and Dead Zone
<sec:tdc>
Quantization-noise modeling follows Bennett [5]; bang-bang/TDC dead-zone analysis follows Tasca et al. [17] and Vo and Ho [18].
== Quantization Floor
<quantization-floor>
An ideal TDC with step $Delta t$ quantizes the time error with variance
$Delta t^2 \/ 12$, white over the Nyquist band $f_(upright(r e f)) \/ 2$
under the usual busy-signal assumption [5]. Referred to output
phase noise through the low-pass transfer function of
Section~@sec:noise, the in-band single-sideband floor is
$ cal(L)_(upright(T D C)) = frac(\( 2 pi f_0 \)^2 thin Delta t^2, 12) dot.op 2 / f_(upright(r e f)) quad arrow.r.double quad cal(L)_(upright(T D C)) #scale(x: 120%, y: 120%)[\|]_(upright(d B c \/ H z)) = 10 log_10 #h(-1em) [frac(\( 2 pi f_0 Delta t \)^2, 6 f_(upright(r e f)))] . $<eq:tdcfloor>
At $f_0 = 3.6$~GHz, $Delta t = 1$~ps, $f_(upright(r e f)) = 40$~MHz,
(@eq:tdcfloor) gives $- 119.72$~dBc/Hz; Monte Carlo simulation of the
quantizer gives $- 119.73$~dBc/Hz, closing the loop between theory and
model to 0.01~dB. The floor scales as
$f_0^2 Delta t^2 \/ f_(upright(r e f))$: halving $Delta t$ buys 6~dB,
doubling $f_(upright(r e f))$ buys 3~dB, and---because the same $f_0^2$
appears in the phase-to-time conversion---the TDC #emph[time] jitter is
carrier-invariant, a fact used in Section~@sec:noise.

== Integral Nonlinearity
<integral-nonlinearity>
Real TDCs (delay-line, Vernier, gated-ring, or SAR-assisted
[2][6]) have code-dependent thresholds. Writing the
INL profile as $upright(I N L) \( x \)$ in LSB units, the
quantization-error variance generalizes to
$ sigma_e^2 = Delta t^2 (1 / 12 + upright(V a r) #scale(x: 120%, y: 120%)[\[] upright(I N L) #scale(x: 120%, y: 120%)[\]]) \, $<eq:inlvar>
so the floor rises by the INL #emph[variance], not its peak: a smooth
bow profile and a random-DNL accumulation with the same peak INL produce
measurably different floors, with shape mattering more than peak.
Fig.~@fig:tdc shows representative transfer curves. The model implements
bow, cubic, and sine INL profiles plus random-DNL accumulation, gain
error, and offset, so that (@eq:inlvar) can be checked profile by
profile rather than trusted.

#figure(image("../figures/theory/fig03_tdc_transfer_inl.png"),
  caption: [
    TDC transfer characteristic and INL profiles. The in-band floor
    follows the INL variance, Eq.~(@eq:inlvar), so profile shape matters
    more than peak INL.
  ]
)
<fig:tdc>

== Dead Zone and Gain Collapse
<dead-zone-and-gain-collapse>
The white-noise model above fails precisely where the loop spends its
life: locked, with residual error $sigma lt.tilde Delta t$. A quantizer
driven by Gaussian noise of rms $sigma$ (in LSB) has describing-function
gain
$ K_(upright(D F)) \( sigma \) = frac(2, sigma sqrt(2 pi)) sum_(k = 0)^oo exp #h(-1em) [- frac(\( k + 1 / 2 \)^2, 2 sigma^2)] #h(0em) arrow.r_(sigma arrow.r 0)^() #h(0em) 0 \, $<eq:dfgain>
evaluated numerically in the model; the scan reproduces
$K_(upright(D F)) = 0.18 \, 0.82 \, 0.99$ at
$sigma = 0.20 \, 0.35 \, 0.50$~LSB and $0.73$ at the locked residual
$sigma = 0.318$~LSB (Fig.~@fig:collapse). Below $sigma approx 0.5$~LSB
the effective detector gain collapses, the loop enters a bang-bang /
dead-zone regime, and frequency-domain white-noise predictions become
invalid---in early exploration the simulated in-band spectrum sat
$approx$5~dB above the TDC floor for exactly this reason. The paper
therefore treats steady-state small-signal jitter with the linear model
(Section~@sec:noise) and the dead zone separately as a limit cycle
(Section~@sec:nonlinear), and never root-sum-squares the two blindly.

#figure(image("../figures/theory/fig05_gain_collapse.png"),
  caption: [
    TDC effective (describing-function) gain versus locked residual
    $sigma$. Below $sigma approx 0.5$~LSB the gain collapses and the
    loop operates at the bang-bang edge.
  ]
)
<fig:collapse>

= DCO Phase Noise and $K_(upright(D C O))$ Nonlinearity
<sec:dco>
Oscillator noise models follow Leeson [3], Hajimiri and Lee [4], and Razavi [6], [19].
== Three-Segment Spectrum
<three-segment-spectrum>
Oscillator phase noise is modeled in the Leeson tradition [3],
with the impulse-sensitivity viewpoint of [4] explaining the
$1 \/ f^3$ region as upconverted device flicker noise. The model uses
the standard three-segment form, anchored at 1~MHz:
$ cal(L)_("DCO") (f) = A (1/f^2 + f_("corner")/f^3) + cal(L)_("floor"), \ A = frac(10^(cal(L)(1 "MHz")\/10) (10^6)^2, 1 + f_("corner")\/10^6). $ <eq:leeson>
Two presets are provided. The LC preset ($- 124$~dBc/Hz at 1~MHz, corner
300~kHz, floor $- 160$~dBc/Hz) is the design baseline; a ring preset
($approx$20~dB worse) is kept as a stress case. Both are assumptions
calibrated to publicly reported typical values, and Section~@sec:noise
reports how the conclusions move when the 1~MHz anchor moves by
$plus.minus 3$~dB (total jitter 200--220~fs around the 208~fs
default)---the anchor, not the corner or the floor, is the DCO parameter
that matters. Time-domain synthesis of (@eq:leeson) reproduces the
analytic spectrum to within 0.25~dB, and $cal(L)_(upright(D C O))$ is
scaled as $f_0^2$ with carrier (Leeson), which together with the TDC and
reference scalings makes ref/TDC/DCO #emph[time] jitter
carrier-invariant (Section~@sec:noise).

#figure(image("../figures/theory/fig06_dco_spectra.png"),
  caption: [
    DCO phase-noise presets, Eq.~(@eq:leeson): LC (baseline,
    $- 124$~dBc/Hz at 1~MHz) and ring (stress case). Presets are
    assumptions, not device measurements.
  ]
)
<fig:dco>

== Tuning Curve and the Cubic Law
<tuning-curve-and-the-cubic-law>
A capacitor-bank DCO tunes as $f prop 1 \/ sqrt(C)$\; with uniform unit
capacitors the frequency step of the fine bank follows
$ Delta f \( f_0 \) = Delta f_(upright(r e f)) (frac(f_0, 3.6 med upright(G H z)))^3 \, $<eq:cubic>
so the step varies $9 times$ over 2.4--5~GHz (Fig.~@fig:kdco). Combined
with (@eq:plantgain) this is the origin of the $g prop f_0^2$ plant law.
The model also includes a $K_(upright(D C O))$ bow (gain variation
across the fine-tuning range) and the inverse tuning curve needed for
frequency preloading. The practical consequence is at the band edge: at
5~GHz the unshaped frequency-quantization jitter component grows to
86~fs and becomes the second-largest source, strengthening the case for
delta--sigma shaping or a finer sub-band there (Section~@sec:spur).

#figure(image("../figures/theory/fig07_kdco_vs_f0.png"),
  caption: [
    DCO fine step and plant gain versus carrier. The cubic step law,
    Eq.~(@eq:cubic), makes the step vary $9 times$ and the time-error
    plant gain $4.34 times$ over 2.4--5~GHz.
  ]
)
<fig:kdco>

== Frequency-Quantization Noise
<frequency-quantization-noise>
The DCO code is an integer; the fractional part of the demanded
frequency is truncated (unshaped case) with variance $Delta f^2 \/ 12$,
white over $f_(upright(r e f)) \/ 2$. As phase noise at offset $f$ this
is
$ cal(L)_(upright(q u a n t)) \( f \) = frac(Delta f^2 \/ 12, f_(upright(r e f)) \/ 2) dot.op frac(1, 2 f^2) \, $<eq:quant>
shaped by the high-pass transfer function in Section~@sec:noise. At the
baseline it contributes 50~fs at the good-tier optimum---not negligible,
and the explicit target of delta--sigma modulation (DSM) in
Section~@sec:spur. Shaping it entirely out of band would improve total
jitter by only $approx$6~fs at 3.6~GHz in the good reference tier (more
at 5~GHz); its larger value is breaking the dead-zone limit cycle.

= Digital Loop Filter Design and Gain Scheduling
<sec:loop>
Loop design background: Gardner [7], Best [8], and Gao et al. [20].
== Design Equations
<design-equations>
Place the PI zero at $f_z = f_c \/ 4$ (zero ratio $z_r = 4$). With
$1 - z^(- 1) approx j 2 pi f \/ f_(upright(r e f))$ near the zero,
$ K_i / K_p = frac(2 pi f_z, f_(upright(r e f))) = frac(pi f_c, 2 f_(upright(r e f))) equiv r \, $<eq:kiratio>
(the exact matched-zero form
$r = e^(2 pi f_z \/ f_(upright(r e f))) - 1$ differs by $approx$1.6% at
$f_c = 800$~kHz; the model uses (@eq:kiratio) and then removes the
magnitude error exactly). Solving $\| L \( f_c \) \| = 1$ on the unit
circle,
$ K_p = frac(|1-e^(-j Omega_c)|, g |1 + r\/(1-e^(-j Omega_c))|), \ K_i = r K_p, quad Omega_c = frac(2 pi f_c, f_("ref")). $ <eq:kpkisol>
At $f_c = 800$~kHz, 3.6~GHz, $d = 1$: $K_p = 1.729$, $K_i = 0.0543$,
phase margin $72.6^compose$, closed-loop peaking 1.33~dB
(Fig.~@fig:bode). Six fractional bits per coefficient suffice; the DLF
output needs $gt.eq$2 fractional code bits, below which truncation adds
a second unshaped quantization term (Section~@sec:noise). An extra
in-loop pole only consumes margin (jitter rises monotonically as the
pole approaches $f_c$) and is not used.

#figure(image("../figures/theory/fig08_loop_bode.png"),
  caption: [
    Open- and closed-loop response at the 800~kHz design point
    ($K_p = 1.729$, $K_i = 0.0543$, $d = 1$): phase margin
    $72.6^compose$, peaking 1.33~dB. The 800~kHz point is retained for
    loop-design illustration; the jitter-optimal fixed bandwidth with
    reference noise included is $approx$600~kHz (Section~@sec:noise).
  ]
)
<fig:bode>

== Delay, Zero Ratio, and Scheduling
<delay-zero-ratio-and-scheduling>
Each additional sample of pipeline delay costs $approx$4.4~fs of optimal
jitter and pulls the optimal $f_c$ down $approx$7% (Section~@sec:noise);
delay is a knob of the same order as TDC resolution and must be budgeted
as such. Increasing the zero ratio $z_r$ from 4 to 8 improves jitter by
only $approx$2~fs while slowing settling markedly, so $z_r = 4$ is
retained. Gain scheduling
$ K_(p \, i) \( f_0 \) = K_(p \, i) \( 3.6 med upright(G H z) \) (frac(3.6 med upright(G H z), f_0))^2 $<eq:schedule>
holds the crossover aligned across the band (773~kHz at all three band
points for the 800~kHz-class design). Residual gain error of
$times 0.5$--$times 2$ moves total jitter by only a few femtoseconds
near the optimum---the jitter surface is flat---but it moves the actual
crossover, so stability statements are made separately in
Section~@sec:nonlinear.

= Noise Transfer and Jitter
<sec:noise>
Noise-transfer and FoM conventions follow Gao et al. [20] and Hajimiri and Lee [4].
== Transfer Functions
<transfer-functions>
Linearizing (@eq:openloop) about lock, reference, TDC, and feedback-path
noise reach the output through the low-pass function and DCO-side noise
through the complementary high-pass function [7][8]:
$ H_(upright(l p)) = frac(L, 1 + L) \, #h(2em) H_(upright(h p)) = frac(1, 1 + L) . $<eq:transfer>
The output single-sideband phase noise (linear, per hertz) is
$ cal(L)_(upright(o u t)) \( f \) =  & N^2 cal(L)_(upright(r e f)) \( f \) lr(|H_(upright(l p))|)^2 + cal(L)_(upright(T D C)) lr(|H_(upright(l p))|)^2\
 & + cal(L)_(upright(D C O)) \( f \) lr(|H_(upright(h p))|)^2 + cal(L)_(upright(q u a n t)) \( f \) lr(|H_(upright(h p))|)^2 \, $<eq:lout>
with sources treated as mutually uncorrelated, and rms time jitter
$ sigma_t = frac(sqrt(2 integral_(f_(upright(l o)))^(f_(upright(h i))) cal(L)_(upright(o u t)) \( f \) thin d f), 2 pi f_0) . $<eq:jitter>
Fractional-spur tones and the dead-zone limit cycle are #emph[not] in
this PSD and must not be root-sum-squared into (@eq:jitter) without the
correlation analysis of Sections~@sec:spur and @sec:nonlinear. The shapes
matter: $\| H_(upright(l p)) \|^2$ peaks $+ 1.32$~dB near 300~kHz and
rolls off only first-order beyond $f_c$ (the PI proportional path), so
the noise bandwidth is $approx 2.03 thin f_c$, while
$\| H_(upright(h p)) \|^2$ is second-order high-pass in band
($- 63.7$~dB at 10~kHz, $- 24.2$~dB at 100~kHz for $f_c = 800$~kHz) and
slightly exceeds 0~dB at several megahertz because of the discrete delay
(Fig.~@fig:ntf). A brick-wall approximation misses all three effects and
underestimates jitter by 14--43% depending on reference tier; it is
retired to order-of-magnitude use only.

#figure(image("../figures/theory/fig09_noise_transfer.png"),
  caption: [
    Noise transfer functions, Eq.~(@eq:transfer): reference/TDC noise is
    low-pass shaped with 1.3~dB peaking, DCO and quantization noise
    high-pass shaped. The slow first-order rolloff makes the noise
    bandwidth $approx 2.03 thin f_c$.
  ]
)
<fig:ntf>

== Reference Tiers: The Dominant Source
<reference-tiers-the-dominant-source>
Reference phase noise enters (@eq:lout) multiplied by $N^2$ ($+ 39.1$~dB
at $N = 90$), yet it is the term most often omitted from behavioral
budgets. We model it as three log--log piecewise templates at the 40~MHz
carrier---premium (OCXO / high-end TCXO class), good (good crystal/TCXO,
the default), and cheap (ordinary XO)---calibrated to publicly reported
typical values, with a whole-template shift knob for sensitivity
studies. The tiers differ by 6--13~dB and are the largest uncertainty in
the model, which is precisely why the tier is a first-class parameter
rather than a buried constant. Two consequences follow immediately.
First, raising $f_(upright(r e f))$ does not by itself reduce the
reference term: if crystal phase noise scales with carrier squared,
$N^2 cal(L)_(upright(r e f))$ is invariant, and the benefit of a higher
reference appears in the TDC floor and DSM shaping instead. Second, the
integration lower limit becomes a first-order choice, because reference
close-in noise passes through $H_(upright(l p))$ unattenuated: in the
good tier, integrating from 100~Hz gives 212~fs at $f_c = 800$~kHz
versus 164~fs from 1~kHz and 155~fs from 10~kHz. Literature conventions
(1~kHz--10~MHz, 12~kHz--20~MHz, 100~Hz--40~MHz) therefore differ by
$>$30% on the same hardware. This paper integrates 100~Hz--20~MHz and
states the band with every jitter figure.

Fig.~@fig:spectrum shows the output spectrum at the recommended fixed
$f_c = 600$~kHz. In band, the reference dominates: at 100~kHz offset the
good-tier total is $- 112.7$~dBc/Hz, of which the reference contributes
$- 114.5$~dBc/Hz against $- 119.3$~dBc/Hz from the TDC and
$- 123.3$~dBc/Hz from the DCO. Switching tiers moves the whole in-band
spectrum ($- 115.0$ premium, $- 105.2$ cheap, $- 117.6$~dBc/Hz with no
reference noise at 100~kHz).

#figure(image("../figures/theory/fig15_output_spectrum_ref.png", width: 86.0%),
  caption: [
    Output phase-noise spectrum including reference noise (3.6~GHz,
    $f_c = 600$~kHz, $z_r = 4$, $d = 1$, 1~ps TDC, LC DCO preset).
    Component curves are for the good reference tier; total curves for
    the premium, cheap, and no-reference cases show that the reference
    tier sets the in-band spectrum. This figure supersedes the
    no-reference spectrum of the companion theory notes.
  ]
, placement: top, scope: "parent")
<fig:spectrum>

#figure(
  align(center)[#table(
    columns: 4,
    align: (left,center,center,center,),
    table.header([$f_(upright(l o))$], [Premium], [Good], [Cheap],),
    table.hline(),
    [100~Hz (this paper)], [135], [212], [641],
    [1~kHz], [131], [164], [354],
    [10~kHz], [129], [155], [286],
    [100~kHz], [124], [145], [241],
  )]
  , caption: [Integration-Band Sensitivity at $f_c = 800$~kHz (Total
  Jitter, fs, Integrated to 20~MHz)]
  , kind: table
  ) <tab:band>
Table~@tab:band quantifies the effect. The upper limit is comparatively
benign (good tier: 194/209/212~fs integrating to 1/5/20~MHz); the lower
limit is not, and any jitter comparison that does not state it is
meaningless at the precision claimed here.

== Jitter Budget and Optimal Bandwidth
<jitter-budget-and-optimal-bandwidth>
Table~@tab:jitter and Fig.~@fig:jitterfc give the central quantitative
result. The worse the reference, the narrower the optimal loop
(757$arrow.r$663$arrow.r$556$arrow.r$357~kHz from none to cheap),
because reference and TDC noise share the low-pass path and the
reference spectrum is still above the TDC floor near the band edge. In
the good tier the variance shares are reference $approx$70%, DCO 14%,
TDC 11%, quantization 6%; halving the TDC step from 1~ps to 0.5~ps then
buys only 208$arrow.r$199~fs, whereas in the premium tier the same
improvement buys 134$arrow.r$115~fs. The design order is therefore:
reference tier first, then DCO, then TDC, then quantization shaping. A
reference improvement of 6~dB (208$arrow.r$143~fs) outperforms every
other knob in the model. The jitter surface is flat near the optimum
(good tier: within 1% for $f_c = 446$--724~kHz), and a 100 000-sample
Monte Carlo over tier, preset, delay, gain error, and carrier spreads
finds the fixed-bandwidth regret minimized near 565--634~kHz for the LC
subset; we recommend a fixed $f_c approx 600$~kHz for LC designs, or
tier-linked values 660/560/360~kHz (premium/good/cheap) where the
reference is known. The ring preset wants the 2~MHz bandwidth ceiling in
all tiers (398~fs, good tier) and is not rescued by bandwidth choice at
this specification.

Carrier dependence is weak by the invariance noted earlier: good-tier
optima are 203~fs at 2.4~GHz, 208~fs at 3.6~GHz, and 222~fs at 5~GHz,
the difference being almost entirely the cubic-law quantization term
(23/50/86~fs). Validation is threefold: with the reference switched off
the model reproduces the earlier no-reference optimum (111.0~fs);
analytic integration of the reference templates agrees with 20 000-point
numerical integration to $< 1.1 times 10^(- 7)$ relative; and
time-domain noise injection (41 runs $times$ 300 000 samples per
configuration) matches the frequency-domain integral to $approx$0.1% for
TDC and reference paths and $approx$1% for the DCO path, the latter
being the known discrete-versus-continuous integrator difference near
Nyquist, which makes the frequency-domain DCO contribution $approx$1%
optimistic out of band.

#figure(
  align(center)[#table(
    columns: 7,
    align: (left,center,center,center,center,center,center,),
    table.header([Reference tier], [$f_c^(*)$ (kHz)], [Reference
      (fs)], [TDC (fs)], [DCO (fs)], [Quantization, unshaped
      (fs)], [Total (fs)],),
    table.hline(),
    [None (idealized comparison
    only)], [757], [0], [80], [64], [43], [111],
    [Premium], [663], [74], [75], [70], [46], [134],
    [#strong[Good
    (default)]], [#strong[556]], [#strong[174]], [#strong[68]], [#strong[78]], [#strong[50]], [#strong[208]],
    [Cheap], [357], [616], [54], [108], [61], [630],
  )]
  , caption: [RMS Jitter by Reference Tier at Each Tier's Optimal
    Bandwidth (3.6~GHz, 1~ps TDC, LC DCO Preset,
    100~Hz--20~MHz Integration)]
  , kind: table, placement: top, scope: "parent"
  ) <tab:jitter>
#figure(image("../figures/theory/fig16_jitter_vs_fc_ref.png", width: 86.0%),
  caption: [
    Total rms jitter (100~Hz--20~MHz) versus design crossover for each
    reference tier (3.6~GHz, 1~ps TDC, LC DCO preset). The optimum moves
    from 757~kHz (no reference noise, idealized) to 556~kHz (good tier)
    and 357~kHz (cheap tier); the vertical line marks the recommended
    fixed LC bandwidth of 600~kHz. This figure supersedes the
    no-reference jitter curve of the companion theory notes.
  ]
, placement: top, scope: "parent")
<fig:jitterfc>

== Robustness Across Parameter Spreads
<robustness-across-parameter-spreads>
The optima above are point designs. A 100 000-sample Monte Carlo
spreading reference tier (premium/good/cheap with probabilities
0.25/0.5/0.25, template shift $sigma = 3$~dB), DCO preset (LC/ring
0.8/0.2, phase-noise $sigma = 2$~dB), TDC step
($times \/ #h(-1em) 1.3$), frequency step ($times \/ #h(-1em) 1.4$),
delay (1/2/3 samples), gain error, and carrier (2.4--5~GHz) gives a
per-sample optimal jitter median of 257~fs (5th--95th percentile
129--873~fs); by tier the medians are 154/235/665~fs. Variance shares at
the per-sample optimum are reference 61%, DCO 16%, TDC 10%, quantization
3% (medians), and the correlation of log-jitter with reference-template
shift ($+ 0.32$) exceeds every other parameter by an order of magnitude:
the uncertainty budget, like the jitter budget, is dominated by the
reference. For a fixed (non-adaptive) bandwidth, regret relative to the
per-sample optimum is minimized near 565~kHz overall; on the LC subset,
fixing $f_c$ anywhere in 565--634~kHz costs $approx$1% median and 8--9%
at the 95th percentile, which is the basis for the 600~kHz
recommendation. These spreads are modeling assumptions, not process
data, and are reported so that the recommendation can be re-derived
under different spreads.

= Fractional Spurs and Delta--Sigma Shaping
<sec:spur>
Delta-sigma shaping follows Norsworthy et al. [9] and Perrott et al. [16]; DTC spur suppression follows Markulic et al. [11] and Ye et al. [21].
Fractional operation makes the TDC input a deterministic sawtooth: the
feedback phase slips by $alpha$ cycles per reference period, so the
quantizer error is periodic with fundamental offset
$ f_(upright(s p u r)) = alpha f_(upright(r e f)) quad \( upright(m o d) med f_(upright(r e f)) \, med upright(f o l d e d med t o) med \[ 0 \, f_(upright(r e f)) \/ 2 \] \) \, $<eq:spuroffset>
as mapped in Fig.~@fig:spur. For an ideal 1~ps TDC the sawtooth
peak-to-peak amplitude is $Delta t$, i.e.~a phase amplitude
$2 pi f_0 Delta t$\; the resulting detector-equivalent spur level is
$ "Spur" approx 20 log_10 (f_0 Delta t) \ = 20 log_10 (3.6 times 10^9 times 10^(-12)) approx -48.9 "dBc", $ <eq:spurlevel>
set by resolution and INL, positioned by $alpha$, and---for
$alpha < 0.025$---inside a 1~MHz-class loop bandwidth where the loop
cannot filter it. Equation~(@eq:spurlevel) is a detector-equivalent
behavioral metric: the RF output spur additionally depends on loop
transfer at $f_(upright(s p u r))$, DSM shaping, DCO bank mismatch, and
supply coupling, none of which are in the phase-domain model, so
$- 48.9$~dBc must not be quoted as a predicted measured spur.

#figure(image("../figures/theory/fig11_spur_offset_vs_alpha.png"),
  caption: [
    Fractional-spur offset $alpha f_(upright(r e f))$ (folded) versus
    fractional word $alpha$. Small $alpha$ places the spur inside the
    loop bandwidth, where only detector linearity, DTC cancellation, or
    DSM randomization can suppress it.
  ]
)
<fig:spur>

Delta--sigma modulation of the division ratio
[9][10] shapes the quantization sequence with noise
transfer function $\( 1 - z^(- 1) \)^m$ for order $m$, moving both the
DCO frequency-quantization noise of (@eq:quant) and the deterministic
sawtooth energy out of band; a digital-to-time converter (DTC) in the
feedback path can instead cancel the predictable sawtooth before the TDC
[11]. In this model DSM/DTC are #emph[predictions, not
implemented blocks]: the quantified targets are the 50~fs unshaped
quantization component at 3.6~GHz (86~fs at 5~GHz), worth $approx$6~fs
of total jitter in the good tier if shaped fully out of band, and---more
importantly---dithering of the dead-zone limit cycle of
Section~@sec:nonlinear. Near-integer $alpha$ remains the hard case for
both techniques, because the sawtooth period becomes long, the spur
approaches the carrier, and DTC gain error $beta$ leaves a residual
$beta$ times the full sawtooth amplitude.

= Nonlinear Dynamics and Failure Boundaries
<sec:nonlinear>
Nonlinear/bang-bang dynamics background: Tasca et al. [17], Dartizio et al. [22], and Vo and Ho [18].
The linear model predicts jitter at a design point; it does not predict
whether the loop stays there. We therefore ran a counterexample
search---roughly 230 operating points sweeping bandwidth, TDC step,
dead-zone width, $K_(upright(D C O))$ error, delay, fractional word, and
initial frequency offset in the time-domain model---recording
limit-cycle residual, cycle slips, false lock, and loss of lock. The
design point is self-consistent: the 800~kHz-class loop shows a
limit-cycle residual of 0.297~ps rms (period $approx$56 samples),
matching the 0.322~ps obtained in independent noisy real-number
simulation.

== Dead-Zone Limit Cycle
<dead-zone-limit-cycle>
With residual $sigma approx 0.32$~LSB the describing-function gain is
$K_(upright(D F)) approx 0.73$ (Section~@sec:tdc) and the loop hunts
around the quantizer dead zone instead of settling: a limit cycle of
0.30--0.32~ps rms that no amount of loop-filter redesign removes,
because its amplitude is set by $Delta t$ and the dead-zone width.
Doubling either roughly doubles the residual ($Delta t = 2$~ps: 0.54~ps;
dead zone 4~ps: 2.14~ps). The cures are architectural--- finer TDC, DSM
dithering, or DTC cancellation---not parametric.

== Near-Integer Fractional Word
<near-integer-fractional-word>
The worst fractional words are those near an integer. At $alpha = 0.001$
the limit-cycle residual grows to 0.88~ps, three times the baseline,
because the slow sawtooth dwells in the dead zone; with DTC compensation
at an assumed 10% gain error the residual reaches 8.26~ps, near loss of
lock (Fig.~@fig:residual). This, not raw stability margin, is the
binding constraint, and it is why Section~@sec:spur prioritizes
$alpha$-near-integer handling and DTC precision.

#figure(image("../figures/theory/fig12_residual_vs_alpha.png"),
  caption: [
    Limit-cycle residual versus fractional word $alpha$ (behavioral
    time-domain sweep). Near-integer $alpha$ is the worst case: 0.88~ps
    at $alpha = 0.001$, $approx 3 times$ the baseline.
  ]
)
<fig:residual>

== Stability and Capture Margins
<stability-and-capture-margins>
Against classical failure the design point is comfortable. Instability
requires nine additional samples of loop delay ($d = 10$ gives 7.85~ps
rms, $d = 12$ is unstable), consistent with the linear phase margin
crossing $approx 15^compose$ at the boundary (Fig.~@fig:stability).
$K_(upright(D C O))$ error alone is tolerated to $times 8$\; combined
errors fail first ($times 4$ gain with $d = 3$, $times 2$ with $d = 6$),
as linear analysis predicts. Capture from initial frequency offset
succeeds within $plus.minus 3$~MHz ($3.75 times f_c$ for the
800~kHz-class loop) and fails by sustained cycle slipping at 5~MHz; at
$f_c = 200$~kHz a 1~MHz offset parks at a phase-ambiguity point.
Harmonic false lock is outside the phase-domain model and is not
claimed. Table~@tab:failure summarizes the boundary map. The lesson is
asymmetric: margins against instability are large, while the residual is
amplified #emph[linearly] by $Delta t$, dead zone, and near-integer
$alpha$---the near-term risk is degraded residual, not dramatic unlock.

#figure(image("../figures/theory/fig13_stability_fc_delay.png"),
  caption: [
    Stability boundary in the $\( f_c \, d \)$ plane: cell values are
    linear phase margin in degrees, X marks time-domain instability, and
    the box marks the design point. The instability boundary tracks
    phase margin $approx 15^compose$.
  ]
)
<fig:stability>

#figure(
  align(center)[#table(
    columns: 2,
    align: (left,left,),
    table.header([Quantity], [Result],),
    table.hline(),
    [Fractional spur], [$- 48.9$~dBc detector-equivalent, at
    $alpha f_(upright(r e f))$],
    [Limit cycle], [0.30--0.32~ps rms at design point],
    [$Delta t$ / dead zone $times 2$], [residual $approx times 2$ (0.54
    \/ 2.14~ps)],
    [$alpha = 0.001$], [0.88~ps residual ($approx 3 times$ baseline)],
    [Delay margin], [$+ 9$ samples to criticality ($d = 12$ unstable)],
    [$K_(upright(D C O))$ error alone], [stable to $times 8$],
    [Combined error], [fails first: $times 4$+$d = 3$,
    $times 2$+$d = 6$],
    [Capture range], [$plus.minus 3$~MHz; sustained slipping at 5~MHz],
  )]
  , caption: [Nonlinear and Spur Boundary Summary (Behavioral Model)]
  , kind: table
  ) <tab:failure>
= Limitations
<sec:limits>
This is a behavioral model, and its numbers inherit its assumptions. The
LC DCO preset and the three reference templates are calibrated to public
typical values, not measured on a device; the reference tier alone
swings total jitter from 134 to 630~fs. Supply pushing, substrate and
supply coupling, capacitor-bank mismatch, TDC metastability, PVT drift,
and layout parasitics are not modeled. The linear jitter integral
excludes spur tones and the limit cycle by construction, is $approx$1%
optimistic on out-of-band DCO noise, and assumes uncorrelated
sources---an assumption DSM correlation will violate and must be
revisited when DSM is implemented. DSM and DTC results are quantified
targets, not implemented blocks. Compared with published ADPLLs (in-band
phase noise roughly $- 90$ to $- 108$~dBc/Hz and 0.5--2~ps jitter for
conventional designs; $approx - 119$ to $- 120$~dBc/Hz in band for
advanced work), the good-tier model point ($- 112.7$~dBc/Hz at 100~kHz,
208~fs over 100~Hz--20~MHz) sits on the optimistic side, which reflects
strong assumptions (1~ps TDC, $- 124$~dBc/Hz LC DCO, good reference)
rather than demonstrated performance; the cheap-tier point (630~fs,
$- 105.2$~dBc/Hz) is closer to conventional reported levels. Any
comparison with measured work must first align integration band,
reference tier, and carrier.

= Conclusion
<conclusion>
A fractional-$N$ ADPLL can be modeled end to end in the phase domain
with equations simple enough to check by hand---and the checking
matters, because the two most common simplifications (brick-wall
bandwidth and omitted reference noise) each flatter the result, by
14--43% and by nearly a factor of two in jitter respectively. With
reference noise included at a good-crystal tier, the 3.6~GHz baseline
(1~ps TDC, LC DCO preset) integrates to 208~fs rms over 100~Hz--20~MHz
at a 556~kHz optimal bandwidth, with the reference contributing 70% of
the variance; a fixed 600~kHz loop bandwidth is the robust LC choice
across tiers. The Day~9 integration sweep (10,980-point grid,
16,000-sample Monte Carlo, 72,000 lock trials at 99.87% lock rate)
confirms the default 208~fs point within 1.1% of the grid optimum;
the best modeled configuration, premium tier with a 0.5~ps TDC at
$approx$956~kHz, reaches 112~fs over 100~Hz--20~MHz---a
higher-specification configuration, not a revision of the 134~fs
premium/1~ps point. Nonlinear simulation shows large margins against
instability and capture failure, but a dead-zone limit cycle and
near-integer fractional words that amplify the residual linearly and
define the real design frontier, to be addressed by DSM shaping and DTC
cancellation. All models, sweeps, and figure scripts are open source, so
every number in this manuscript can be reproduced, challenged, and
re-derived under different assumptions.

#heading(level: 1, numbering: none)[Appendix: Reproducibility Checklist]
Every figure and number in this manuscript regenerates from the
repository: block models in `src/` (pure Python standard library),
theory figures by `tools/make_theory_figures.py` (matplotlib, optional),
and this manuscript from `paper/adpll-theory-ieee.tex` or the
identical-content `paper/adpll-theory-ieee.typ`. Headline numbers are
pinned by regression tests (`tests/test_models.py`). The two figures
that include reference noise (Figs.~@fig:spectrum and @fig:jitterfc)
supersede the no-reference spectrum and jitter curve in the companion
theory notes; the underlying model is `src/noise_model.py`, whose
default run reproduces Table~@tab:jitter. Deterministic seeds are used
in all Monte Carlo sweeps. A reader who disagrees with a
preset---reference tier, DCO anchor, integration band---can change that
one parameter and obtain the corresponding budget in seconds; that, more
than any single number, is the intended contribution.

#heading(level: 1, numbering: none)[Acknowledgment]
<acknowledgment>
The author thanks the open-source community whose published models,
datasheets, and typical-value data calibrated the presets used here.
Code and data availability: models (`src/tdc_model.py`,
`src/dco_model.py`, `src/loop_model.py`, `src/noise_model.py`), theory
notes (`docs/theory/`), figures (`figures/theory/`, regenerated by
`tools/make_theory_figures.py`), and this manuscript's source
(`paper/adpll-theory-ieee.tex`) are available at
#link("https://github.com/ai4icer/adpll-modeling") under the MIT
license.


#heading(level: 1, numbering: none)[References]
#set text(size: 8.5pt)
#par(hanging-indent: 1.2em)[[1] R.~B. Staszewski #emph[et al.], "All-digital PLL and transmitter for mobile phones," #emph[IEEE J. Solid-State Circuits], 2005.]

#par(hanging-indent: 1.2em)[[2] R.~B. Staszewski and P.~T. Balsara, #emph[All-Digital Frequency Synthesizer in Deep-Submicron CMOS]. Wiley, 2006.]

#par(hanging-indent: 1.2em)[[3] D.~B. Leeson, "A simple model of feedback oscillator noise spectrum," #emph[Proc. IEEE], 1966.]

#par(hanging-indent: 1.2em)[[4] A.~Hajimiri and T.~H. Lee, "A general theory of phase noise in electrical oscillators," #emph[IEEE J. Solid-State Circuits], 1998.]

#par(hanging-indent: 1.2em)[[5] W.~R. Bennett, "Spectra of quantized signals," #emph[Bell Syst. Tech. J.], 1948.]

#par(hanging-indent: 1.2em)[[6] B.~Razavi, "A study of phase noise in CMOS oscillators," #emph[IEEE J. Solid-State Circuits], 1996.]

#par(hanging-indent: 1.2em)[[7] F.~M. Gardner, #emph[Phaselock Techniques], 3rd~ed. Wiley, 2005.]

#par(hanging-indent: 1.2em)[[8] R.~E. Best, #emph[Phase-Locked Loops: Design, Simulation, and Applications], 6th~ed. McGraw-Hill, 2007.]

#par(hanging-indent: 1.2em)[[9] S.~R. Norsworthy, R.~Schreier, and G.~C. Temes, Eds., #emph[Delta-Sigma Data Converters: Theory, Design, and Simulation]. IEEE Press, 1997.]

#par(hanging-indent: 1.2em)[[10] M.~H. Perrott, T.~L. Tewksbury, and C.~G. Sodini, "A 27-mW CMOS fractional-$N$ synthesizer using digital compensation for $2.5$-Mb/s GFSK modulation," #emph[IEEE J. Solid-State Circuits], 1997.]

#par(hanging-indent: 1.2em)[[11] N.~Markulic #emph[et al.], fractional-$N$ digital PLL with DTC-based fractional-spur suppression, #emph[IEEE J. Solid-State Circuits], 2016.]
#par(hanging-indent: 1.2em)[[12] X. Gao, E. A. M. Klumperink, M. Bohsali, and B. Nauta, "A low noise sub-sampling PLL in which divider noise is eliminated and PD/CP noise is not multiplied by N²," #emph[IEEE J. Solid-State Circuits], 2009.]
#par(hanging-indent: 1.2em)[[13] D.-S. Kim and D.-K. Jeong, "A 1.35GHz all-digital fractional-N PLL with adaptive loop gain controller and fractional divider," #emph[IEEE A-SSCC], 2009.]
#par(hanging-indent: 1.2em)[[14] S. Gallucci #emph[et al.], "A Low-Noise Digital PLL With an Adaptive Common-Mode Resonance Tuning Technique for Voltage-Biased Oscillators," #emph[IEEE J. Solid-State Circuits], 2025.]
#par(hanging-indent: 1.2em)[[15] ai4icer, "Phase-Locked Loop Survey dataset (1,196 PLL designs, 2003–2026)," 2026, github.com/ai4icer/phase-locked-loop-survey.]
#par(hanging-indent: 1.2em)[[16] M. H. Perrott, M. D. Trott, and C. G. Sodini, "A modeling approach for Σ-Δ fractional-N frequency synthesizers allowing straightforward noise analysis," #emph[IEEE J. Solid-State Circuits], 2002.]
#par(hanging-indent: 1.2em)[[17] D. Tasca #emph[et al.], "A 2.9–4.0-GHz fractional-N digital PLL with bang-bang phase detector and 560 fs rms jitter at 4.5 mW power," #emph[IEEE J. Solid-State Circuits], 2011.]
#par(hanging-indent: 1.2em)[[18] Vo and Ho, bang-bang phase-detector linear model, 2026, doi:10.31130/ud-jst.2026.24(11A).425E.]
#par(hanging-indent: 1.2em)[[19] B. Razavi, "A study of injection locking and pulling in oscillators," #emph[IEEE J. Solid-State Circuits], 2004.]
#par(hanging-indent: 1.2em)[[20] X. Gao, E. A. M. Klumperink, P. F. J. Geraedts, and B. Nauta, "Jitter analysis and a benchmarking figure-of-merit for phase-locked loops," #emph[IEEE Trans. Circuits Syst. II], 2009.]
#par(hanging-indent: 1.2em)[[21] Z. Ye #emph[et al.], "A Sub-50-fsrms Jitter Fractional-N CPPLL Based on a Dual-DTC-Assisted Time-Amplifying Phase-Frequency Detector," #emph[IEEE J. Solid-State Circuits], 2024.]
#par(hanging-indent: 1.2em)[[22] S. M. Dartizio #emph[et al.], "A 12.9-to-15.1-GHz Digital PLL Based on a Bang-Bang Phase Detector With Adaptively Optimized Noise Shaping," #emph[IEEE J. Solid-State Circuits], 2022.]
#par(hanging-indent: 1.2em)[[23] F. M. Gardner, "Charge-pump phase-lock loops," #emph[IEEE Trans. Commun.], 1980.]
#par(hanging-indent: 1.2em)[[24] A. A. Abidi, "Phase noise and jitter in CMOS ring oscillators," #emph[IEEE J. Solid-State Circuits], 2006.]
#par(hanging-indent: 1.2em)[[25] P. Andreani #emph[et al.], "A study of phase noise in Colpitts and LC-tank CMOS oscillators," #emph[IEEE J. Solid-State Circuits], 2005.]
#par(hanging-indent: 1.2em)[[26] E. Hegazi, H. Sjöland, and A. A. Abidi, "A filtering technique to lower LC oscillator phase noise," #emph[IEEE J. Solid-State Circuits], 2001.]
#par(hanging-indent: 1.2em)[[27] R. Adler, "A study of locking phenomena in oscillators," #emph[Proc. IRE], 1946.]
#par(hanging-indent: 1.2em)[[28] ai4icer, "adpll-modeling: behavioral ADPLL models and data," 2026, github.com/ai4icer/adpll-modeling, doi:10.5281/zenodo.25221871.]


