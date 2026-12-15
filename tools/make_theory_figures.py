#!/usr/bin/env python3
"""Regenerate all figures/theory/*.png for docs/theory/.

Optional dependency: matplotlib (the core models in src/ remain pure
standard library).  Every curve is computed from src/tdc_model.py,
src/dco_model.py, src/loop_model.py and src/noise_model.py
(Fig. 15/16 include reference noise and supersede the no-reference
Fig. 10/14), except Fig. 12/13 data tables
transcribed from the counterexample sweep summarized in
docs/theory/06-nonlinear-limit-cycle-and-failure-boundaries.md
(fixed-seed behavioral simulation, not silicon).

Usage:  python3 tools/make_theory_figures.py
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
OUT = os.path.join(ROOT, "figures", "theory")
os.makedirs(OUT, exist_ok=True)

import dco_model as dm          # noqa: E402
import loop_model as lm         # noqa: E402
import noise_model as nm        # noqa: E402
import tdc_model as tm          # noqa: E402

F_REF, F0, DT = 40e6, 3.6e9, 1.0  # Hz, Hz, ps
G36 = lm.plant_gain_ps(10e3, F0)
plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.linewidth": 0.8,
    "axes.grid": True, "grid.linewidth": 0.4, "grid.alpha": 0.5,
    "lines.linewidth": 1.6, "legend.frameon": False,
    "figure.dpi": 200, "savefig.bbox": "tight",
})
GRAY = ["k", "0.35", "0.55", "0.75"]
STYLE = ["-", "--", "-.", ":"]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name))
    plt.close(fig)
    print(name)


def logspace(a, b, n=400):
    return [10 ** (a + (b - a) * i / (n - 1)) for i in range(n)]


# ------------------------------------------------------------------ Fig. 1
def fig01_architecture():
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    ax.set_xlim(0, 10); ax.set_ylim(0, 3.4); ax.axis("off"); ax.grid(False)
    boxes = [(0.2, 1.3, 1.5, 0.9, "Reference\n$f_{ref}$=40 MHz"),
             (2.2, 1.3, 1.5, 0.9, "TDC\n$\\Delta t\\approx$1 ps"),
             (4.2, 1.3, 1.7, 0.9, "Digital PI\nloop filter"),
             (6.4, 1.3, 1.5, 0.9, "DCO\n2.4–5 GHz"),
             (8.4, 1.3, 1.4, 0.9, "Output\n$f_0=N f_{ref}$")]
    for x, y, w, h, t in boxes:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04",
                                    fc="white", ec="k", lw=1.0))
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=8.5)
    for i in range(4):
        x0 = boxes[i][0] + boxes[i][2]; x1 = boxes[i + 1][0]
        ax.add_patch(FancyArrowPatch((x0, 1.75), (x1, 1.75),
                                     arrowstyle="->", mutation_scale=11, color="k"))
    ax.plot([7.15, 7.15, 2.95], [1.3, 0.62, 0.62], color="0.35", lw=1.0)
    ax.annotate("", xy=(2.95, 1.28), xytext=(2.95, 0.62),
                arrowprops=dict(arrowstyle="->", color="0.35"))
    ax.text(5.0, 0.28, "variable-phase feedback: fractional division $N=N_{int}+\\alpha$,"
            " resampled DCO phase", ha="center", fontsize=8.5, color="0.25")
    ax.text(4.95, 2.55, "$e[n]$ (ps)", ha="center", fontsize=8.5)
    ax.text(6.15, 2.55, "code", ha="center", fontsize=8.5)
    save(fig, "fig01_architecture.png")


# ------------------------------------------------------------------ Fig. 2
def fig02_phase_domain():
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    ax.set_xlim(0, 10); ax.set_ylim(0, 3.4); ax.axis("off"); ax.grid(False)
    items = [(0.2, 1.3, 1.6, 0.9, "$\\phi_{ref}[n]$\n(reference)"),
             (2.3, 1.3, 1.3, 0.9, "$\\ominus$"),
             (4.1, 1.3, 1.8, 0.9, "$K_p+K_i/(1-z^{-1})$\n(PI, codes/ps)"),
             (6.4, 1.3, 1.7, 0.9, "$g/(1-z^{-1})\\,z^{-d}$\n(DCO plant, ps)"),
             (8.55, 1.3, 1.3, 0.9, "$\\phi_{out}[n]$")]
    for x, y, w, h, t in items:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04",
                                    fc="white", ec="k", lw=1.0))
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=8.5)
    for i in range(4):
        ax.add_patch(FancyArrowPatch((items[i][0] + items[i][2], 1.75),
                                     (items[i + 1][0], 1.75), arrowstyle="->",
                                     mutation_scale=11, color="k"))
    ax.plot([7.25, 7.25, 2.95], [1.3, 0.62, 0.62], color="0.35", lw=1.0)
    ax.annotate("", xy=(2.95, 1.28), xytext=(2.95, 0.62),
                arrowprops=dict(arrowstyle="->", color="0.35"))
    ax.text(5.0, 0.28, "time-error units: $g=\\Delta f/f_0\\cdot T_{ref}$"
            " $=0.06944$ ps/code/sample at 3.6 GHz",
            ha="center", fontsize=8.5, color="0.25")
    ax.text(3.8, 2.55, "$e[n]$", ha="center", fontsize=9)
    save(fig, "fig02_phase_domain.png")


# ------------------------------------------------------------------ Fig. 3
def fig03_tdc_transfer_inl():
    n = 41
    inl = tm.inl_profile(n, "bow", 0.5)
    t = tm.TDC(1.0, n, inl)
    xs = [(-20 + 40 * i / 800) for i in range(801)]
    ys = [t.quantize(x)[1] for x in xs]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    axes[0].plot(xs, ys, "k", lw=1.4, label="quantized (bow INL 0.5 LSB)")
    axes[0].plot(xs, xs, "0.6", ls="--", lw=1.0, label="ideal")
    axes[0].set_xlim(-6, 6); axes[0].set_ylim(-6, 6)
    axes[0].set_xlabel("input time error (ps)"); axes[0].set_ylabel("TDC output (ps)")
    axes[0].legend(fontsize=7.5, loc="upper left"); axes[0].set_title("(a) transfer", fontsize=9)
    codes = list(range(n))
    axes[1].plot(codes, inl, "k", marker="o", ms=2.5, label="INL (bow, 0.5 LSB pk)")
    axes[1].plot(codes, t.dnl(), "0.45", ls="--", marker="s", ms=2.5, label="DNL")
    axes[1].axhline(0, color="0.7", lw=0.7)
    axes[1].set_xlabel("code"); axes[1].set_ylabel("INL / DNL (LSB)")
    axes[1].legend(fontsize=7.5); axes[1].set_title("(b) INL and DNL", fontsize=9)
    save(fig, "fig03_tdc_transfer_inl.png")


# ------------------------------------------------------------------ Fig. 4
def fig04_floor_vs_dt():
    dts = logspace(math.log10(0.2), math.log10(20))
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for i, f0 in enumerate((2.4e9, 3.6e9, 5.0e9)):
        ax.semilogx(dts, [tm.tdc_phase_noise_dbc_hz(d, f0, F_REF) for d in dts],
                    color=GRAY[i], ls=STYLE[i], label=f"$f_0$={f0/1e9:.1f} GHz")
    ax.plot([1], [tm.tdc_phase_noise_dbc_hz(1, F0, F_REF)], "ko", ms=5)
    ax.annotate("1 ps, 3.6 GHz:\n$-119.72$ dBc/Hz", xy=(1, -119.72),
                xytext=(2.2, -126), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xlabel(r"TDC resolution $\Delta t$ (ps)")
    ax.set_ylabel(r"in-band floor $\mathcal{L}_{TDC}$ (dBc/Hz)")
    ax.legend(fontsize=8)
    save(fig, "fig04_tdc_floor_vs_dt.png")


# ------------------------------------------------------------------ Fig. 5
def df_gain(sigma):
    return sum(math.exp(-0.5 * ((k + 0.5) / sigma) ** 2)
               / (sigma * math.sqrt(2 * math.pi)) for k in range(-60, 60))


def fig05_gain_collapse():
    sig = logspace(math.log10(0.03), math.log10(3))
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.semilogx(sig, [df_gain(s) for s in sig], "k", label="multi-bit TDC (describing function)")
    ax.semilogx(sig, [math.sqrt(2 / math.pi) / s for s in sig], "0.45", ls="--",
                label=r"ideal BBPD $K_{bb}=\sqrt{2/\pi}/\sigma$ (1/LSB)")
    pts = [(0.05, 0), (0.1, 0), (0.2, 0.18), (0.35, 0.82), (0.5, 0.99)]
    ax.plot([p[0] for p in pts], [p[1] for p in pts], "ko", ms=4.5,
            label="time-domain sweep")
    ax.axvline(0.318, color="0.7", lw=0.8)
    ax.annotate("locked residual\n$\\sigma\\approx0.32$ ps, gain $\\approx0.73$",
                xy=(0.318, 0.73), xytext=(0.55, 0.35), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_ylim(-0.05, 1.6); ax.set_xlabel(r"input residual $\sigma$ (LSB = ps)")
    ax.set_ylabel("effective detector gain (LSB/LSB)")
    ax.legend(fontsize=7.5, loc="upper left")
    save(fig, "fig05_gain_collapse.png")


# ------------------------------------------------------------------ Fig. 6
def fig06_dco_spectra():
    fs = logspace(3, math.log10(2e7))
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.loglog(fs, [10 ** (dm.pn_db(dm.LC_PRESET, f) / 10) for f in fs], "k",
              label="LC preset ($-124$ dBc/Hz @1 MHz)")
    ax.loglog(fs, [10 ** (dm.pn_db(dm.RING_PRESET, f) / 10) for f in fs], "0.4",
              ls="--", label="ring preset ($-105$ dBc/Hz @1 MHz)")
    comp = dm.pn_components_db(dm.LC_PRESET, 1e5)
    for key, ls, lab in (("flicker_db", ":", "LC $1/f^3$ part"),
                         ("white_fm_db", "-.", "LC $1/f^2$ part")):
        vals = [10 ** (dm.pn_components_db(dm.LC_PRESET, f)[key] / 10) for f in fs]
        ax.loglog(fs, vals, "0.65", ls=ls, lw=1.1, label=lab)
    ax.set_xlabel("offset frequency (Hz)")
    ax.set_ylabel(r"$\mathcal{L}(f)$ (dBc/Hz, plotted linear)")
    ax.yaxis.set_major_formatter(lambda v, p: f"{10*math.log10(v):.0f}")
    ax.legend(fontsize=7.5, loc="lower left")
    save(fig, "fig06_dco_spectra.png")


# ------------------------------------------------------------------ Fig. 7
def fig07_kdco_vs_f0():
    f0s = [2.4e9 + (5.0e9 - 2.4e9) * i / 200 for i in range(201)]
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.plot([f / 1e9 for f in f0s], [lm.step_at(f) / 1e3 for f in f0s], "k",
            label=r"fine step $\Delta f\propto f_0^3$ (kHz/LSB)")
    ax2 = ax.twinx(); ax2.grid(False)
    ax2.plot([f / 1e9 for f in f0s],
             [lm.plant_gain_ps(lm.step_at(f), f) for f in f0s], "0.4", ls="--",
             label=r"plant gain $g\propto f_0^2$ (ps/code/sample)")
    for f in (2.4e9, 3.6e9, 5.0e9):
        ax.plot([f / 1e9], [lm.step_at(f) / 1e3], "ko", ms=4.5)
    ax.annotate("step span $\\approx9\\times$;\nplant span $\\approx4.34\\times$",
                xy=(3.6, 10), xytext=(2.55, 17), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xlabel(r"carrier $f_0$ (GHz)"); ax.set_ylabel("DCO fine step (kHz/LSB)")
    ax2.set_ylabel("plant gain $g$ (ps/code/sample)")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper left")
    save(fig, "fig07_kdco_vs_f0.png")


# ------------------------------------------------------------------ Fig. 8
def fig08_bode():
    kp, ki = lm.design_pi(800e3, G36)
    fs = logspace(4, math.log10(2e7))
    L = [lm.open_loop(f, kp, ki, G36, 1) for f in fs]
    fig, axes = plt.subplots(2, 1, figsize=(5.4, 4.4), sharex=True)
    axes[0].semilogx(fs, [20 * math.log10(abs(v)) for v in L], "k", label="open loop $|L|$")
    axes[0].semilogx(fs, [20 * math.log10(abs(v / (1 + v))) for v in L], "0.4",
                     ls="--", label="closed loop $|L/(1+L)|$")
    axes[0].axhline(0, color="0.7", lw=0.8); axes[0].axvline(8e5, color="0.7", lw=0.8)
    axes[0].set_ylabel("magnitude (dB)"); axes[0].legend(fontsize=8)
    axes[0].annotate("$f_c\\approx800$ kHz, peaking 1.33 dB", xy=(8e5, 0),
                     xytext=(2e4, 18), fontsize=8,
                     arrowprops=dict(arrowstyle="->", lw=0.8))
    import cmath
    axes[1].semilogx(fs, [math.degrees(cmath.phase(v)) for v in L], "k")
    axes[1].axhline(-180, color="0.7", lw=0.8); axes[1].axvline(8e5, color="0.7", lw=0.8)
    axes[1].set_ylabel("open-loop phase (deg)")
    axes[1].set_xlabel("frequency (Hz)")
    axes[1].annotate("PM $\\approx72.6^\\circ$ at $f_c$ (delay $d=1$)",
                     xy=(8e5, -107.4), xytext=(2e4, -140), fontsize=8,
                     arrowprops=dict(arrowstyle="->", lw=0.8))
    save(fig, "fig08_loop_bode.png")


# ------------------------------------------------------------------ Fig. 9
def fig09_noise_transfer():
    kp, ki = lm.design_pi(800e3, G36)
    fs = logspace(3, math.log10(2e7))
    lp, hp = [], []
    for f in fs:
        v = lm.open_loop(f, kp, ki, G36, 1)
        lp.append(20 * math.log10(abs(v / (1 + v))))
        hp.append(20 * math.log10(abs(1 / (1 + v))))
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.semilogx(fs, lp, "k", label=r"TDC / reference: $|L/(1+L)|$ (low-pass)")
    ax.semilogx(fs, hp, "0.4", ls="--", label=r"DCO / freq.-quant.: $|1/(1+L)|$ (high-pass)")
    ax.axvline(8e5, color="0.7", lw=0.8)
    ax.set_xlabel("offset frequency (Hz)"); ax.set_ylabel("transfer magnitude (dB)")
    ax.legend(fontsize=8, loc="lower left")
    save(fig, "fig09_noise_transfer.png")


# ----------------------------------------------------------------- Fig. 10
def fig10_jitter_vs_fc():
    fcs = logspace(math.log10(5e4), math.log10(3e6), 28)
    rows = [lm.jitter_real_tf(fc) for fc in fcs]
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    for key, i, lab in (("tdc_fs", 0, "TDC"), ("dco_fs", 1, "DCO"),
                        ("quant_fs", 2, "frequency quantization"),
                        ("total_fs", 3, "total (RSS)")):
        ax.semilogx([f / 1e3 for f in fcs], [r[key] for r in rows],
                    color="k" if key == "total_fs" else GRAY[i],
                    ls="-" if key == "total_fs" else STYLE[i],
                    lw=2.0 if key == "total_fs" else 1.4, label=lab)
    ax.plot([771], [111.0], "ko", ms=5)
    ax.annotate("optimum $\\approx$771 kHz, 111 fs\n(81/63/42 fs)",
                xy=(771, 111), xytext=(90, 165), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xlabel(r"loop crossover $f_c$ (kHz)")
    ax.set_ylabel("rms jitter (fs)")
    ax.legend(fontsize=8)
    save(fig, "fig10_jitter_vs_fc.png")


# ----------------------------------------------------------------- Fig. 11
def fig11_spur_vs_alpha():
    alphas = [i / 200 for i in range(1, 101)]  # 0.005..0.5
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.plot(alphas, [a * F_REF / 1e6 for a in alphas], "k",
            label=r"spur offset $\alpha f_{ref}$")
    ax.axhline(0.8, color="0.45", ls="--", label=r"$f_c\approx800$ kHz")
    ax.axvspan(0, 0.02, color="0.88")
    ax.text(0.021, 14, "in-band:\n$\\alpha<0.02$", fontsize=8)
    ax.set_xlabel(r"fractional word $\alpha$ (distance to integer)")
    ax.set_ylabel("spur offset (MHz)")
    ax.legend(fontsize=8, loc="upper left")
    save(fig, "fig11_spur_offset_vs_alpha.png")


# ----------------------------------------------------------------- Fig. 12
# Transcribed counterexample sweep (behavioral, fixed seed): residual rms
# vs fractional word, residual-sawtooth factor beta = 1% / 10% (assumed).
ALPHA_RMS = {0.001: (0.883, 8.261), 0.01: (0.800, 8.093), 0.025: (0.556, 5.316),
             0.1: (0.142, 1.517), 0.25: (0.099, 0.668), 0.499: (0.439, 4.235),
             0.5: (0.052, 0.416), 0.999: (0.888, 8.264)}


def fig12_residual_vs_alpha():
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    xs = sorted(ALPHA_RMS)
    ax.semilogy(xs, [ALPHA_RMS[x][0] for x in xs], "k", marker="o", ms=4,
                label=r"$\beta=1\%$ residual sawtooth (assumed)")
    ax.semilogy(xs, [ALPHA_RMS[x][1] for x in xs], "0.4", ls="--", marker="s",
                ms=4, label=r"$\beta=10\%$ (poor DTC compensation)")
    ax.axhline(0.297, color="0.65", ls=":", label="integer-N baseline 0.297 ps")
    ax.set_xlabel(r"fractional word $\alpha$")
    ax.set_ylabel("limit-cycle residual rms (ps)")
    ax.legend(fontsize=7.5, loc="lower center")
    save(fig, "fig12_residual_vs_alpha.png")


# ----------------------------------------------------------------- Fig. 13
def fig13_stability_boundary():
    import cmath
    fcs = [100e3, 200e3, 400e3, 800e3, 1200e3, 1600e3, 2000e3, 3000e3, 4000e3]
    delays = list(range(7))
    pm = []
    for fc in fcs:
        kp, ki = lm.design_pi(fc, G36)
        row = []
        for d in delays:
            pmv = 180 + math.degrees(cmath.phase(
                lm.open_loop(fc, kp, ki, G36, d)))
            row.append((pmv + 180) % 360 - 180)  # wrap to (-180, 180]
        pm.append(row)
    unstable = {(1600, 5), (1600, 6), (2000, 4), (2000, 5), (2000, 6),
                (3000, 3), (3000, 4), (3000, 5), (3000, 6), (4000, 2),
                (4000, 3), (4000, 4), (4000, 5), (4000, 6)}
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    disp = [[max(-60.0, v) for v in row] for row in pm]
    im = ax.imshow(disp, cmap="gray", vmin=-60, vmax=100, aspect="auto")
    ax.set_xticks(delays); ax.set_xlabel("loop delay $d$ (reference samples)")
    ax.set_yticks(range(len(fcs)))
    ax.set_yticklabels([f"{fc/1e3:.0f}" for fc in fcs])
    ax.set_ylabel(r"design crossover $f_c$ (kHz)")
    ax.grid(False)
    for i, fc in enumerate(fcs):
        for d in delays:
            mark = "X" if (int(fc / 1e3), d) in unstable else ""
            ax.text(d, i, f"{pm[i][d]:.0f}{mark}", ha="center", va="center",
                    fontsize=7.5,
                    color="white" if pm[i][d] > 55 or pm[i][d] < -10 else "k")
    ax.add_patch(plt.Rectangle((0.5, 2.5), 1, 1, fill=False, ec="k", lw=2))
    fig.colorbar(im, ax=ax, label="linear phase margin (deg)")
    ax.set_title("cell: PM (deg); X = time-domain unstable; box = design point",
                 fontsize=8.5)
    save(fig, "fig13_stability_fc_delay.png")


# ----------------------------------------------------------------- Fig. 14
def fig14_output_spectrum():
    kp, ki = lm.design_pi(800e3, G36)
    fs = logspace(3, math.log10(2e7))
    l_tdc = 10 ** (dm.tdc_floor_db(F0) / 10)
    s_f = dm.freq_quant_sf(dm.LC_PRESET)
    tdc, dco, quant, tot = [], [], [], []
    for f in fs:
        v = lm.open_loop(f, kp, ki, G36, 1)
        hlp = abs(v / (1 + v)) ** 2
        hhp = abs(1 / (1 + v)) ** 2
        a, b, c = l_tdc * hlp, dm.pn_linear(dm.LC_PRESET, f) * hhp, \
            s_f / (2 * f * f) * hhp
        tdc.append(a); dco.append(b); quant.append(c); tot.append(a + b + c)
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for vals, i, lab in ((tdc, 1, "TDC (low-pass shaped)"),
                         (dco, 2, "DCO LC preset (high-pass shaped)"),
                         (quant, 3, "frequency quantization (unshaped)")):
        ax.loglog(fs, vals, color=GRAY[i], ls=STYLE[i], lw=1.3, label=lab)
    ax.loglog(fs, tot, "k", lw=2.0, label="total")
    ax.set_xlabel("offset frequency (Hz)")
    ax.set_ylabel(r"output $\mathcal{L}(f)$ (dBc/Hz, plotted linear)")
    ax.yaxis.set_major_formatter(lambda v, p: f"{10*math.log10(v):.0f}")
    ax.legend(fontsize=7.5, loc="lower left")
    save(fig, "fig14_output_spectrum.png")


# ------------------------------------------------- Fig. 15 (with reference)
def fig15_output_spectrum_ref():
    """Output spectrum including reference noise (supersedes Fig. 14,
    which is the no-reference comparison case).  fc = 600 kHz fixed
    LC recommendation, good reference tier by default."""
    fs = logspace(2, math.log10(2e7), 500)
    base = nm.NoiseConfig(fc=600e3, ref="good")
    rows = nm.spectrum(base, fs)
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for key, i, lab in (("ref_db", 1, "reference (good tier)"),
                        ("tdc_db", 2, "TDC 1 ps"),
                        ("dco_db", 3, "DCO LC preset"),
                        ("quant_db", 0, "frequency quantization (unshaped)")):
        ax.semilogx(fs, [r[key] for r in rows], color=GRAY[i],
                    ls=STYLE[i], lw=1.3, label=lab)
    ax.semilogx(fs, [r["total_db"] for r in rows], "k", lw=2.0,
                label="total (good ref)")
    for tier, ls in (("premium", "--"), ("cheap", ":"), ("none", "-.")):
        r2 = nm.spectrum(nm.NoiseConfig(fc=600e3, ref=tier), fs)
        ax.semilogx(fs, [r["total_db"] for r in r2], color="0.45",
                    ls=ls, lw=1.2, label=f"total, {tier} ref")
    ax.set_xlabel("offset frequency (Hz)")
    ax.set_ylabel(r"output $\mathcal{L}(f)$ (dBc/Hz)")
    ax.set_ylim(-165, -75)
    ax.legend(fontsize=7, loc="lower left", ncol=2)
    save(fig, "fig15_output_spectrum_ref.png")


# ------------------------------------------------- Fig. 16 (with reference)
def fig16_jitter_vs_fc_ref():
    """Total jitter vs design fc per reference tier (supersedes
    Fig. 10, the no-reference case).  100 Hz-20 MHz integration."""
    fcs = logspace(math.log10(30e3), math.log10(2e6), 60)
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for tier, i in (("none", 3), ("premium", 2), ("good", 0),
                    ("cheap", 1)):
        vals = [nm.jitter(nm.NoiseConfig(fc=fc, ref=tier),
                          n_grid=900, bands=False)["total_fs"]
                for fc in fcs]
        ax.semilogx([fc / 1e3 for fc in fcs], vals, color=GRAY[i],
                    ls=STYLE[i], lw=1.8 if tier == "good" else 1.3,
                    label=f"ref = {tier}")
    ax.axvline(600, color="0.6", lw=0.9)
    ax.text(615, 640, "fixed LC\n600 kHz", fontsize=7.5, color="0.3")
    ax.set_xlabel(r"design crossover $f_c$ (kHz)")
    ax.set_ylabel("total rms jitter, 100 Hz-20 MHz (fs)")
    ax.set_ylim(80, 700)
    ax.legend(fontsize=8, loc="upper left")
    save(fig, "fig16_jitter_vs_fc_ref.png")


if __name__ == "__main__":
    for fn in (fig01_architecture, fig02_phase_domain, fig03_tdc_transfer_inl,
               fig04_floor_vs_dt, fig05_gain_collapse, fig06_dco_spectra,
               fig07_kdco_vs_f0, fig08_bode, fig09_noise_transfer,
               fig10_jitter_vs_fc, fig11_spur_vs_alpha,
               fig12_residual_vs_alpha, fig13_stability_boundary,
               fig14_output_spectrum, fig15_output_spectrum_ref,
               fig16_jitter_vs_fc_ref):
        fn()
    print("done:", len(os.listdir(OUT)), "figures in", OUT)
