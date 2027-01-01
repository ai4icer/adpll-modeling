"""Reference-tier vs optimal loop bandwidth: analytic cross-check.

The Day 5 noise model (noise_model.jitter) integrates the real PI
loop transfer functions numerically and finds the jitter-optimal
crossover fc by golden-section search.  This module adds the classic
closed-form cross-check so the optimum can be sanity-checked (and
explained) without trusting the numeric search alone:

Brick-wall approximation.  Replace |H_lp|^2 by 1 below fc and 0
above it, and |H_hp|^2 by the complement.  With output-referred
single-sideband PSDs

    L_in(f) = N^2 L_ref(f) + L_tdc          (low-pass side)
    L_hp(f) = L_dco(f) + L_quant(f) + L_dlf(f)   (high-pass side)

the brick-wall jitter variance is, up to the constant
2/(2*pi*f0)^2,

    J^2(fc) ~ int_{f_lo}^{fc} L_in df + int_{fc}^{f_hi} L_hp df

so dJ^2/dfc ~ L_in(fc) - L_hp(fc): the brick-wall optimum is the
PSD crossing L_in(fc) = L_hp(fc).  All pieces have closed-form
integrals here (power-law reference segments via
noise_model.ref_integral_linear, flat TDC floor, Leeson DCO
1/f^2 + 1/f^3 + floor, 1/f^2 frequency-quantization), so
brickwall_jitter_fs is exact for the brick-wall model and its
minimum sits at the crossing by construction -- a test pins that.

The real loop is not a brick wall: the PI zero at fc/zero_ratio,
closed-loop peaking and the pipeline delay make the effective
noise bandwidth differ from fc, so the true optimum shifts away
from the crossing.  bandwidth_table() quantifies, per reference
tier and DCO preset, the crossing, the true optimum under the
design cap fc <= 2 MHz (f_ref = 40 MHz), the jitter penalty of
designing at the crossing or at a fixed 600 kHz instead, the
phase margin at the optimum, and the fc range that stays within
+1% of the optimal jitter (the optimum is flat; quoting fc_opt
to three digits overstates how much it matters).

Assumptions inherited from noise_model: behavioral presets, not
silicon; jitter integrated 100 Hz..20 MHz; fractional-spur tones
and the TDC dead-zone limit cycle are not in this PSD and are
reported separately, never RSS-added.  Pure standard library;
run directly for the table.
"""
import math
from dataclasses import replace

from dco_model import tdc_floor_db
from loop_model import metrics, step_at
from noise_model import (NoiseConfig, jitter, optimal_fc,
                         ref_integral_linear, source_psd)

FC_CAP_HZ = 2e6        # design range cap (spec: 10 kHz..2 MHz)
FC_FIXED_HZ = 600e3    # recommended fixed LC bandwidth (README)


def _check_band(f_lo, f_hi):
    if not (math.isfinite(f_lo) and math.isfinite(f_hi)) \
            or not 0 < f_lo < f_hi:
        raise ValueError("need finite 0 < f_lo < f_hi")


def psd_crossing_hz(cfg: NoiseConfig, f_lo: float = 100.0,
                    f_hi: float = None):
    """First f where L_in(f) - L_hp(f) crosses from negative to >= 0.

    Below the crossing the DCO side dominates (widening the loop
    helps); above it the reference/TDC side dominates (widening
    hurts).  Returns None when no such crossing exists in band
    (e.g. one side dominates everywhere).  Log-grid scan + geometric
    bisection; source PSDs are the unfiltered output-referred ones
    from noise_model.source_psd.
    """
    if f_hi is None:
        f_hi = cfg.f_ref / 2.0
    _check_band(f_lo, f_hi)

    def diff(f):
        s = source_psd(cfg, f)
        return (s["ref"] + s["tdc"]) - (s["dco"] + s["quant"]
                                        + s["dlf"])

    n = 2000
    lo, hi = math.log10(f_lo), math.log10(f_hi)
    prev_f, prev_d = f_lo, diff(f_lo)
    for i in range(1, n + 1):
        f = 10.0 ** (lo + (hi - lo) * i / n)
        d = diff(f)
        if prev_d < 0.0 <= d:
            a, b = prev_f, f
            for _ in range(80):
                m = math.sqrt(a * b)
                if diff(m) < 0.0:
                    a = m
                else:
                    b = m
            return math.sqrt(a * b)
        prev_f, prev_d = f, d
    return None


def _dco_integral(cfg: NoiseConfig, a: float, b: float) -> float:
    """Closed-form int_a^b L_dco df for the Leeson preset."""
    p = cfg.dco_params()
    # L(f) = A*(1/f^2 + f_corner/f^3) + floor, A set by L(1 MHz)
    amp = 10.0 ** (p.pn_1mhz_db / 10.0) * 1e12 \
        / (1.0 + p.f_corner / 1e6)
    floor = 10.0 ** (p.floor_db / 10.0)
    return amp * ((1.0 / a - 1.0 / b)
                  + 0.5 * p.f_corner * (1.0 / a ** 2 - 1.0 / b ** 2)) \
        + floor * (b - a)


def brickwall_jitter_fs(cfg: NoiseConfig, fc_bw: float,
                        f_lo: float = 100.0, f_hi: float = None) -> dict:
    """Exact brick-wall jitter (fs) for a wall at fc_bw.

    Components mirror noise_model.jitter keys.  This is the
    brick-wall model's own number, not a substitute for the real
    transfer-function integral; the gap between the two at the
    same fc is the peaking/zero/delay correction.
    """
    if f_hi is None:
        f_hi = cfg.f_ref / 2.0
    _check_band(f_lo, f_hi)
    if not math.isfinite(fc_bw) or not f_lo < fc_bw < f_hi:
        raise ValueError("fc_bw must lie inside (f_lo, f_hi)")
    n_ratio = cfg.f0 / cfg.f_ref
    step = cfg.step_hz if cfg.step_hz is not None else step_at(cfg.f0)

    ref_int = 0.0 if cfg.ref == "none" else n_ratio ** 2 * \
        ref_integral_linear(cfg.ref, f_lo, fc_bw, cfg.ref_shift_db)
    tdc_int = 10.0 ** (tdc_floor_db(cfg.f0, cfg.dt_ps * 1e-12,
                                    cfg.f_ref) / 10.0) * (fc_bw - f_lo)
    dco_int = _dco_integral(cfg, fc_bw, f_hi)
    s_quant = ((step ** 2 / 12.0) / (cfg.f_ref / 2.0)
               if cfg.include_quant else 0.0)
    s_dlf = ((cfg.dlf_lsb_code * step) ** 2 / 12.0) / (cfg.f_ref / 2.0)
    quant_int = 0.5 * s_quant * (1.0 / fc_bw - 1.0 / f_hi)
    dlf_int = 0.5 * s_dlf * (1.0 / fc_bw - 1.0 / f_hi)

    conv = lambda x: math.sqrt(2.0 * x) / (2.0 * math.pi * cfg.f0) * 1e15
    out = {"ref_fs": conv(ref_int), "tdc_fs": conv(tdc_int),
           "dco_fs": conv(dco_int), "quant_fs": conv(quant_int),
           "dlf_fs": conv(dlf_int)}
    out["total_fs"] = math.sqrt(sum(v * v for v in out.values()))
    return out


def _flat_range(cfg, fc_opt, j_opt, fc_lo, fc_hi, tol=0.01):
    """fc interval (within [fc_lo, fc_hi]) with jitter <= (1+tol)*j_opt.

    Bisection on each side of the optimum; a side that stays within
    tolerance all the way to the bound returns the bound (the true
    flat range extends past the search range there).
    """
    target = (1.0 + tol) * j_opt

    def total(fc):
        return jitter(replace(cfg, fc=fc), n_grid=900,
                      bands=False)["total_fs"]

    def side(bound):
        if total(bound) <= target:
            return bound
        a, b = fc_opt, bound      # total(a) <= target < total(b)
        for _ in range(40):
            m = math.sqrt(a * b)
            if total(m) <= target:
                a = m
            else:
                b = m
        return a

    return side(fc_lo), side(fc_hi)


def bandwidth_row(cfg: NoiseConfig, fc_cap: float = FC_CAP_HZ,
                  fc_fixed: float = FC_FIXED_HZ) -> dict:
    """One tier/preset row: crossing vs capped true optimum.

    The optimum search is capped at fc_cap (design range); when the
    unconstrained optimum lies above the cap the row reports the
    cap as fc_opt with at_cap=True instead of pretending a
    multi-MHz crossover at f_ref = 40 MHz is a design point.
    Jitter at the crossing is likewise evaluated at
    min(crossing, fc_cap) so every jitter in the row is a
    realizable design point.
    """
    if not math.isfinite(fc_cap) or fc_cap <= 0:
        raise ValueError("fc_cap must be positive and finite")
    if not math.isfinite(fc_fixed) or fc_fixed <= 0:
        raise ValueError("fc_fixed must be positive and finite")
    fc_lo = 10e3
    if fc_cap <= fc_lo:
        raise ValueError("fc_cap must exceed the 10 kHz search floor")
    cross = psd_crossing_hz(cfg)
    fc_opt, j_opt = optimal_fc(cfg, fc_lo=fc_lo, fc_hi=fc_cap)
    at_cap = fc_opt > 0.999 * fc_cap
    cross_above_cap = bool(cross and cross > fc_cap)
    cross_design = min(cross, fc_cap) if cross else None
    j_cross = jitter(replace(cfg, fc=cross_design))["total_fs"] \
        if cross_design else None
    j_fixed = jitter(replace(cfg, fc=fc_fixed))["total_fs"]
    kp, ki, g, _ = replace(cfg, fc=fc_opt).loop_coeffs()
    pm = metrics(kp, ki, g, cfg.delay, cfg.f_ref,
                 cfg.pole_hz, n_grid=4000)["pm_deg"]
    flat_lo, flat_hi = _flat_range(cfg, fc_opt, j_opt["total_fs"],
                                   fc_lo, fc_cap)
    return {
        "ref": cfg.ref, "dco": cfg.dco,
        "fc_cross_hz": cross,
        "fc_opt_hz": fc_opt, "at_cap": at_cap,
        "cross_over_opt": (cross / fc_opt) if cross else None,
        "jitter_opt_fs": j_opt["total_fs"],
        "ref_fs": j_opt["ref_fs"], "tdc_fs": j_opt["tdc_fs"],
        "dco_fs": j_opt["dco_fs"], "quant_fs": j_opt["quant_fs"],
        "jitter_cross_fs": j_cross,
        # None when the crossing itself is above the cap: the
        # clipped design point coincides with the capped optimum,
        # so a "penalty" there would be 0 by construction.
        "cross_above_cap": cross_above_cap,
        "penalty_cross_pct": (100.0 * (j_cross / j_opt["total_fs"] - 1.0)
                              if j_cross and not cross_above_cap
                              else None),
        "jitter_fixed_fs": j_fixed,
        "penalty_fixed_pct": 100.0 * (j_fixed / j_opt["total_fs"] - 1.0),
        "pm_opt_deg": pm,
        "flat1_lo_hz": flat_lo, "flat1_hi_hz": flat_hi,
    }


def bandwidth_table(refs=("premium", "good", "cheap"),
                    dcos=("lc", "ring"), **cfg_kw) -> list:
    """Rows for each reference tier x DCO preset (default design)."""
    return [bandwidth_row(NoiseConfig(ref=ref, dco=dco, **cfg_kw))
            for dco in dcos for ref in refs]


def band_comparison_table(ref="good", dco="lc", fc_cap=FC_CAP_HZ,
                          bands=(("100 Hz-20 MHz", 100.0, 20e6),
                                 ("1 kHz-20 MHz", 1e3, 20e6),
                                 ("12 kHz-20 MHz", 12e3, 20e6)),
                          **cfg_kw) -> list:
    """Compare optimal fc and jitter across phase-noise integration bands.

    Keeps integration limits explicit so designs optimized on narrow bands
    (e.g. 12 kHz-20 MHz) are never compared directly against 100 Hz-20 MHz.
    """
    if not math.isfinite(fc_cap) or fc_cap <= 10e3:
        raise ValueError("fc_cap must exceed 10 kHz and be finite")
    cfg = NoiseConfig(ref=ref, dco=dco, **cfg_kw)
    rows = []
    for label, f_lo, f_hi in bands:
        _check_band(f_lo, f_hi)
        if f_hi > cfg.f_ref / 2.0:
            raise ValueError(f"band {label!r} exceeds f_ref/2={cfg.f_ref/2.0}")
        fc_opt, j_opt = optimal_fc(cfg, fc_lo=10e3, fc_hi=fc_cap,
                                   f_lo=f_lo, f_hi=f_hi)
        rows.append({
            "band": label,
            "f_lo_hz": f_lo,
            "f_hi_hz": f_hi,
            "fc_opt_hz": fc_opt,
            "jitter_opt_fs": j_opt["total_fs"],
            "ref_fs": j_opt["ref_fs"],
            "tdc_fs": j_opt["tdc_fs"],
            "dco_fs": j_opt["dco_fs"],
        })
    return rows


if __name__ == "__main__":
    print("Reference tier x DCO preset: PSD crossing vs true optimum")
    print("model values, jitter 100 Hz-20 MHz, f0=3.6 GHz, dt=1 ps, "
          "fc search 10 kHz-2 MHz cap")
    for r in bandwidth_table():
        at_cross = ("at-cross n/a (cross>cap) "
                    if r["penalty_cross_pct"] is None else
                    f"at-cross {r['penalty_cross_pct']:+.2f}% ")
        print(f"{r['ref']:8s} {r['dco']:4s} "
              f"cross={r['fc_cross_hz']/1e3:7.0f} kHz "
              f"opt={r['fc_opt_hz']/1e3:7.0f} kHz"
              f"{' (cap)' if r['at_cap'] else '      '} "
              f"Jopt={r['jitter_opt_fs']:6.1f} fs "
              f"(ref {r['ref_fs']:.0f}/tdc {r['tdc_fs']:.0f}/"
              f"dco {r['dco_fs']:.0f}/quant {r['quant_fs']:.0f}) "
              + at_cross
              + f"at-600k {r['penalty_fixed_pct']:+.2f}% "
              f"PM={r['pm_opt_deg']:.0f} deg "
              f"flat+1% {r['flat1_lo_hz']/1e3:.0f}-"
              f"{r['flat1_hi_hz']/1e3:.0f} kHz")
    # brick-wall vs real transfer at the default point
    cfg = NoiseConfig(ref="good", dco="lc", fc=FC_FIXED_HZ)
    bw = brickwall_jitter_fs(cfg, FC_FIXED_HZ)
    real = jitter(cfg)
    print(f"default good/LC fc=600 kHz: brick-wall "
          f"{bw['total_fs']:.1f} fs vs real-transfer "
          f"{real['total_fs']:.1f} fs (100 Hz-20 MHz, good ref)")
