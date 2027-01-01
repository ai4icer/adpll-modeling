#!/usr/bin/env python3
"""Day 6: DSM + fractional spurs + DTC residual (ADPLL).

Two different DSMs must not be conflated:

(a) Fractional-divider DSM: dithers the feedback divider so the average
    ratio is N+alpha.  Its accumulated phase error at the detector is a
    sawtooth of peak-to-peak T_DCO (first order) at tone offset
    f_ref*min(alpha,1-alpha); a DTC (digital-to-time converter) in the
    feedback path cancels it.  The residual fraction beta (DTC gain
    error) sets the fractional spur through the loop low-pass H_lp.
    Near-integer alpha puts the tone inside the loop bandwidth where
    H_lp ~ 1: that is the dangerous region (alpha < fc/f_ref ~ 0.014
    for fc = 556 kHz).

(b) DCO frequency-quantization DSM: dithers the DCO control word so the
    effective frequency step is finer than the 10 kHz fine step.  Its
    shaped noise reaches the output through H_hp ~ 1 at high offsets,
    so the Nyquist pile-up |1-z^-1|^{2L} is NOT rejected: higher order
    can be worse in integrated jitter to f_ref/2.  This is the Day-5
    "quant" component (49.6 fs unshaped, good ref tier, fc = 556 kHz).

Dual reporting (Day-5/Day-6 convention): linear PSD jitter (this file,
``shaped_quant_jitter``) and the TDC dead-zone limit-cycle residual
(time domain, ``simulate_residual``) are reported side by side and are
never RSS-combined; noise decorrelates the limit cycle, so neither
number alone is "the" jitter.  Spur tones are likewise excluded from
the PSD integral and quoted separately in dBc.

Behavioral model under stated assumptions, not silicon measurement.
Pure standard library + numpy for the time-domain part.
"""
import math
from dataclasses import replace

try:
    import numpy as np
except ImportError:  # shaped/spur parts are pure stdlib
    np = None

from loop_model import F_REF, design_pi, open_loop, plant_gain_ps, step_at
from noise_model import NoiseConfig, jitter as linear_jitter

F0 = 3.6e9
T_DCO_PS = 1e12 / F0          # 277.78 ps
FC_GOOD = 556e3               # Day-5 optimum, good reference tier


# ------------------------------------------------------------- input guards
def _check_alpha(alpha):
    # alpha is the fractional part of the divider ratio: [0, 1).  Outside
    # it min(alpha, 1-alpha) goes negative and the tone offset flips sign
    # (or, in the time-domain model, silently aliases to another alpha).
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)) \
            or not math.isfinite(alpha) or not 0.0 <= alpha < 1.0:
        raise ValueError("alpha must be finite and in [0, 1), got %r" % (alpha,))
    return float(alpha)


def _check_nonneg(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value) or value < 0:
        raise ValueError("%s must be finite and >= 0, got %r" % (name, value))
    return float(value)


def _check_positive(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value) or value <= 0:
        raise ValueError("%s must be finite and > 0, got %r" % (name, value))
    return float(value)


# ------------------------------------------------- (b) DCO quant shaping
def shaped_quant_jitter(order, cfg=None, f_lo=100.0, n_grid=6000):
    """Linear jitter with DCO-quant PSD shaped by |1-z^-1|^{2*order}.

    order=0 reproduces Day 5 exactly (validation anchor).  Returns the
    full component dict with quant_fs / total_fs replaced.
    """
    if isinstance(order, bool) or not isinstance(order, int) or order < 0:
        # A negative order inverts the shaping (quant noise amplified at
        # low offsets); a fractional order is not a DSM that exists.
        raise ValueError("order must be an integer >= 0, got %r" % (order,))
    cfg = cfg or NoiseConfig(fc=FC_GOOD)
    base = linear_jitter(cfg, f_lo=f_lo, n_grid=n_grid, bands=False)
    if order == 0:
        return {**base, "order": 0}
    kp, ki, g, step = cfg.loop_coeffs()
    s_quant = ((step ** 2 / 12.0) / (cfg.f_ref / 2.0)
               if cfg.include_quant else 0.0)
    f_hi = cfg.f_ref / 2.0
    lo, hi = math.log10(f_lo), math.log10(f_hi)
    area, prev = 0.0, None
    for i in range(n_grid + 1):
        f = 10.0 ** (lo + (hi - lo) * i / n_grid)
        loop = open_loop(f, kp, ki, g, cfg.delay, cfg.f_ref, cfg.pole_hz)
        hhp = abs(1 / (1 + loop)) ** 2
        shape = abs(2.0 * math.sin(math.pi * f / cfg.f_ref)) ** (2 * order)
        val = s_quant / (2.0 * f * f) * shape * hhp
        if prev is not None:
            area += 0.5 * (val + prev[1]) * (f - prev[0])
        prev = (f, val)
    quant_fs = math.sqrt(2.0 * area) / (2.0 * math.pi * cfg.f0) * 1e15
    total = math.sqrt(base["total_fs"] ** 2 - base["quant_fs"] ** 2
                      + quant_fs ** 2)
    return {**base, "order": order, "quant_fs": quant_fs,
            "total_fs": total}


# ------------------------------------------------- (a) fractional spur
def hlp_mag(f_hz, fc=FC_GOOD, delay=1, zero_ratio=4.0, f0=F0):
    """|H_lp(f)| of the Day-4/5 loop at the design point."""
    _check_positive("f_hz", f_hz)
    _check_positive("fc", fc)
    _check_positive("f0", f0)
    g = plant_gain_ps(step_at(f0), f0)
    kp, ki = design_pi(fc, g, zero_ratio)
    loop = open_loop(f_hz, kp, ki, g, delay)
    return abs(loop / (1 + loop))


def spur_dbc(alpha, beta, fc=FC_GOOD, f0=F0, harmonics=(1,)):
    """Fractional spur(s) from DTC gain-error residual beta.

    Residual sawtooth pp = beta*T_DCO; fundamental sine amplitude
    pp/pi; phase index phi_p = 2*pi*f0*A1*|H_lp(f_tone)|; single
    sideband ~= 20*log10(phi_p/2) for phi_p << 1 (beta <= ~0.03).
    For large beta use the time-domain FFT (simulate_residual).
    Returns list of (offset_hz, dbc) per harmonic.
    """
    alpha = _check_alpha(alpha)
    beta = _check_nonneg("beta", beta)
    _check_positive("fc", fc)
    _check_positive("f0", f0)
    harmonics = tuple(harmonics)
    for h in harmonics:
        if isinstance(h, bool) or not isinstance(h, int) or h < 1:
            raise ValueError(
                "harmonics must be positive integers, got %r" % (h,))
    a = min(alpha, 1.0 - alpha)
    if a == 0.0 or beta == 0.0:
        return [(0.0, -300.0)]
    t_dco = 1.0 / f0
    out = []
    for h in harmonics:
        f_tone = h * a * F_REF
        if f_tone > F_REF / 2:
            continue
        a1 = beta * t_dco / (math.pi * h)     # sawtooth 1/h roll-off
        phi_p = 2.0 * math.pi * f0 * a1 * hlp_mag(f_tone, fc, f0=f0)
        out.append((f_tone, 20.0 * math.log10(phi_p / 2.0)))
    return out


def fold_tone_hz(tone_hz, f_ref=F_REF):
    """Fold a tone offset into the first Nyquist zone [0, f_ref / 2]."""
    _check_nonneg("tone_hz", tone_hz)
    _check_positive("f_ref", f_ref)
    rem = float(tone_hz) % f_ref
    return rem if rem <= 0.5 * f_ref else f_ref - rem


def _bessel_j1_approx(phi_p):
    """Small-to-moderate argument J_1(phi_p) via power series (exact < 1e-9 for phi <= 1)."""
    half = 0.5 * phi_p
    sq = half * half
    term = half
    acc = term
    for m in range(1, 8):
        term *= -sq / (m * (m + 1))
        acc += term
    return acc


def spur_margin_report(alpha, beta, fc=FC_GOOD, f0=F0, f_ref=F_REF,
                       harmonics=(1, 2, 3), target_dbc=-60.0):
    """Discrete-time folded fractional spur summary and small-angle validity check.

    Unlike spur_dbc (which breaks past f_ref/2 and uses phi_p/2 directly),
    folds every harmonic cleanly into [0, f_ref/2], checks J_1(phi_p)
    saturation vs small-angle linearity, and reports beta margin vs target_dbc.
    Behavioral-model estimate (not silicon).
    """
    alpha = _check_alpha(alpha)
    beta = _check_nonneg("beta", beta)
    _check_positive("fc", fc)
    _check_positive("f0", f0)
    _check_positive("f_ref", f_ref)
    if isinstance(target_dbc, bool) \
            or not isinstance(target_dbc, (int, float)) \
            or not math.isfinite(target_dbc) or target_dbc > 0:
        raise ValueError(
            "target_dbc must be finite and <= 0, got %r" % (target_dbc,))
    harmonics = tuple(harmonics)
    if not harmonics:
        raise ValueError("harmonics must not be empty")
    for h in harmonics:
        if isinstance(h, bool) or not isinstance(h, int) or h < 1:
            raise ValueError(
                "harmonics must be positive integers, got %r" % (h,))

    a = min(alpha, 1.0 - alpha)
    beta_req = beta_for_spur(target_dbc, alpha, fc=fc, f0=f0) if a > 0.0 else math.inf
    if a == 0.0 or beta == 0.0:
        return {
            "alpha": alpha, "beta": beta,
            "peak_spur_dbc": -300.0, "peak_bessel_dbc": -300.0,
            "peak_harmonic": harmonics[0], "peak_offset_hz": 0.0,
            "beta_budget_for_target": beta_req,
            "margin_db": target_dbc - (-300.0),
            "small_angle_valid": True, "max_phi_p": 0.0, "tones": [],
        }

    t_dco = 1.0 / f0
    tones = []
    max_phi = 0.0
    for h in harmonics:
        f_alias = fold_tone_hz(h * a * f_ref, f_ref=f_ref)
        f_eval = max(f_alias, 1.0)
        a1 = beta * t_dco / (math.pi * h)
        phi_p = 2.0 * math.pi * f0 * a1 * hlp_mag(f_eval, fc, f0=f0)
        max_phi = max(max_phi, phi_p)
        dbc_lin = 20.0 * math.log10(phi_p / 2.0) if phi_p > 0 else -300.0
        j1_val = abs(_bessel_j1_approx(phi_p)) if phi_p <= 1.0 else abs(phi_p / 2.0)
        dbc_bes = 20.0 * math.log10(j1_val) if j1_val > 1e-15 else -300.0
        tones.append({
            "harmonic": h, "folded_offset_hz": f_alias,
            "phi_p_rad": phi_p, "dbc_linear": dbc_lin, "dbc_bessel": dbc_bes,
        })
    peak = max(tones, key=lambda t: t["dbc_linear"])
    return {
        "alpha": alpha, "beta": beta,
        "peak_spur_dbc": peak["dbc_linear"],
        "peak_bessel_dbc": peak["dbc_bessel"],
        "peak_harmonic": peak["harmonic"],
        "peak_offset_hz": peak["folded_offset_hz"],
        "beta_budget_for_target": beta_req,
        "margin_db": target_dbc - peak["dbc_linear"],
        "small_angle_valid": max_phi <= 0.2,
        "max_phi_p": max_phi,
        "tones": tones,
    }


def beta_for_spur(target_dbc, alpha, fc=FC_GOOD, f0=F0):
    """DTC gain accuracy needed for an in-band spur target (fundamental)."""
    alpha = _check_alpha(alpha)
    _check_positive("fc", fc)
    _check_positive("f0", f0)
    if isinstance(target_dbc, bool) \
            or not isinstance(target_dbc, (int, float)) \
            or not math.isfinite(target_dbc) or target_dbc > 0:
        # A NaN target silently returned a NaN beta budget; a positive
        # dBc "spur" is not a sideband level this budget can mean.
        raise ValueError(
            "target_dbc must be finite and <= 0, got %r" % (target_dbc,))
    a = min(alpha, 1.0 - alpha)
    h = hlp_mag(a * F_REF, fc, f0=f0) if a else 1.0
    # phi_p = 2*beta*|H_lp|  (since 2*pi*f0*T_DCO/pi = 2)
    return 10.0 ** (target_dbc / 20.0) / h


# ------------------------------------------- time domain: dead-zone dual
def _mash_accum(alpha, n):
    """Accumulated divider phase error (DCO cycles), MASH 1-1-1."""
    acc = [0.0, 0.0, 0.0]
    y2p = y3p = y3p2 = 0
    out = np.empty(n)
    run = 0.0
    for i in range(n):
        x, ys = alpha, []
        for s in range(3):
            acc[s] += x
            y = math.floor(acc[s])
            acc[s] -= y
            ys.append(y)
            x = acc[s]
        y = ys[0] + (ys[1] - y2p) + (ys[2] - 2 * y3p + y3p2)
        y2p, y3p2, y3p = ys[1], y3p, ys[2]
        run += y - alpha
        out[i] = run
    return out


def simulate_residual(alpha=0.001, beta=0.01, fc=FC_GOOD, dt_ps=1.0,
                      dco_dsm_order=0, dither_ps=0.0, ref_sigma_ps=0.0,
                      dco_sigma_ps=0.0, mash=False, n=200_000,
                      seed=20261216):
    """Closed-loop residual with TDC dead zone (dual-caliber number).

    Measurement = wrapped error + beta * fractional sawtooth (or MASH
    accumulated error) + optional dither/noise; TDC quantizes with
    dead zone +-dt/2; integer DCO code, optionally first-order DSM
    dithered (dco_dsm_order=1) to break the half-code limit cycle.
    Delay convention matches L(z): u[n-delay] acts on e[n+1]-e[n]
    (Day-5 ruling; sweep_noise.td_run convention).
    Returns tail rms/pp, TDC zero fraction, and FFT peak spur of the
    residual phase (dBc, Hann window, coherent-gain corrected).
    """
    alpha = _check_alpha(alpha)
    beta = _check_nonneg("beta", beta)
    _check_positive("fc", fc)
    _check_positive("dt_ps", dt_ps)
    _check_nonneg("dither_ps", dither_ps)
    _check_nonneg("ref_sigma_ps", ref_sigma_ps)
    _check_nonneg("dco_sigma_ps", dco_sigma_ps)
    if dco_dsm_order not in (0, 1) or isinstance(dco_dsm_order, bool):
        raise ValueError(
            "dco_dsm_order must be 0 or 1, got %r" % (dco_dsm_order,))
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer >= 2, got %r" % (n,))
    if np is None:
        raise ImportError("simulate_residual needs numpy")
    g = plant_gain_ps(step_at(F0), F0)
    kp, ki = design_pi(fc, g)
    rng = np.random.default_rng(seed)
    if mash and alpha:
        frac = beta * _mash_accum(alpha, n) * T_DCO_PS
    elif alpha:
        frac = beta * (((np.arange(n) * alpha) % 1.0) - 0.5) * T_DCO_PS
    else:
        frac = np.zeros(n)
    dith = rng.uniform(-dither_ps, dither_ps, n) if dither_ps else 0.0
    noise = np.zeros(n)
    if ref_sigma_ps:
        noise = noise + rng.normal(0, ref_sigma_ps, n)
    e, integ, dsm_acc = 20.0, 0.0, 0.0
    pipe = [0.0]  # delay = 1
    errs = np.empty(n)
    zeros = 0
    drift = g / 2.0  # half-code fractional drift (BBPD convention)
    for i in range(n):
        errs[i] = e
        ew = e - math.floor(e / T_DCO_PS + 0.5) * T_DCO_PS
        m = ew + frac[i] + (dith[i] if dither_ps else 0.0) + noise[i]
        y = 0.0 if abs(m) < dt_ps / 2 else round(m / dt_ps) * dt_ps
        zeros += y == 0.0
        integ += ki * y
        u = kp * y + integ
        if dco_dsm_order == 1:
            dsm_acc += u - math.floor(u)
            u_int = math.floor(u) + (1 if dsm_acc >= 1.0 else 0)
            if dsm_acc >= 1.0:
                dsm_acc -= 1.0
        else:
            u_int = round(u)
        u_del = pipe.pop(0)
        pipe.append(u_int)
        step_noise = rng.normal(0, dco_sigma_ps) if dco_sigma_ps else 0.0
        e = e - g * u_del + drift + step_noise
    tail = errs[n // 2:]
    x = tail - tail.mean()
    win = np.hanning(len(x))
    spec = np.fft.rfft(x * win)
    amp_ps = 2.0 * np.abs(spec) / win.sum()   # sine amplitude, ps
    amp_ps[0] = 0.0
    k = int(np.argmax(amp_ps))
    phi_p = 2.0 * math.pi * F0 * amp_ps[k] * 1e-12
    spur = 20.0 * math.log10(phi_p / 2.0) if phi_p > 0 else -300.0
    return {"rms_ps": float(np.sqrt(np.mean(x ** 2))),
            "pp_ps": float(tail.max() - tail.min()),
            "zero_frac_tail": float(zeros) / n,
            "spur_dbc": float(spur),
            "spur_offset_hz": float(k * F_REF / len(x))}


if __name__ == "__main__":
    print("== (b) DCO quant DSM order (good ref, fc=556 kHz, 3.6 GHz) ==")
    for order in (0, 1, 2, 3):
        r = shaped_quant_jitter(order)
        print(f"order {order}: quant {r['quant_fs']:6.1f} fs  "
              f"total {r['total_fs']:6.1f} fs")
    print("\n== (a) fractional spur vs alpha (beta=1% DTC gain error) ==")
    for alpha in (0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5):
        off, dbc = spur_dbc(alpha, 0.01)[0]
        print(f"alpha={alpha:<6} tone {off/1e3:8.1f} kHz  "
              f"|Hlp| {hlp_mag(off):.3f}  spur {dbc:6.1f} dBc")
    print("\nbeta needed in-band: -50/-60/-70 dBc ->",
          [f"{beta_for_spur(t, 0.001)*100:.3f}%" for t in (-50, -60, -70)])
    print("\n== dead-zone residual (dual caliber, noiseless) ==")
    for label, kw in [("alpha=0 integer", dict(alpha=0.0)),
                      ("a=0.001 beta=1%", dict(alpha=0.001, beta=0.01)),
                      ("a=0.001 beta=0.1%", dict(alpha=0.001, beta=0.001)),
                      ("a=0.001 b=1% +DCO DSM1",
                       dict(alpha=0.001, beta=0.01, dco_dsm_order=1)),
                      ("a=0.5 beta=1%", dict(alpha=0.5, beta=0.01))]:
        r = simulate_residual(**kw)
        print(f"{label:26s} rms {r['rms_ps']*1000:7.0f} fs  "
              f"pp {r['pp_ps']:.2f} ps  spur {r['spur_dbc']:.1f} dBc "
              f"@ {r['spur_offset_hz']/1e3:.0f} kHz")
