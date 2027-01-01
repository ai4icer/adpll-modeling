"""Day 5: noise-transfer model for the ADPLL (output PN + jitter).

Phase-domain linear model around lock. With open loop L(z) from
loop_model (PI DLF + DCO integrator + pipeline delay),

    H_lp = L/(1+L)     reference, TDC, feedback-path noise
    H_hp = 1/(1+L)     DCO phase noise, DCO freq-quant / DLF noise

Output single-sideband phase noise (linear, per Hz):

    L_out(f) = N^2 * L_ref(f) * |H_lp|^2          N = f0/f_ref
             + L_tdc * |H_lp|^2                   Day 2 white floor
             + L_dco(f) * |H_hp|^2                Day 3 Leeson preset
             + L_quant(f) * |H_hp|^2              unshaped, Day 6 = DSM
             + L_dlf(f) * |H_hp|^2                optional, default off

Jitter: sigma_t = sqrt(2 * integral L_out df) / (2*pi*f0), default
100 Hz..f_ref/2 (same band as Day 4). Sources are assumed mutually
uncorrelated, so component variances add. Fractional-spur tones and
the TDC dead-zone limit cycle are NOT in this PSD (Day 6 / Day 4 G2);
they must not be RSS-added blindly to the numbers here.

Carrier scaling (Day 5 ruling, supersedes Day 4's unscaled DCO):
the DCO preset is anchored at 3.6 GHz and its L(f) scales as f0^2
(Leeson, dco_model.with_f0), the TDC floor scales as f0^2 and the
reference term as N^2, so ref/TDC/DCO *time* jitter is carrier
invariant; only the DCO freq-quant term (cubic step law) breaks the
invariance. At 3.6 GHz every Day 4 number is reproduced exactly
(with reference noise switched off).

Reference presets are log-log piecewise templates at the 40 MHz
carrier, calibrated to public typical data (see Day 5 report):
  premium: OCXO / premium TCXO class
  good:    good crystal / TCXO (default)
  cheap:   ordinary XO
shift_db moves a whole template (sensitivity / what-if knob).
Pure standard library; run directly for the default design table.
"""
import math
from dataclasses import dataclass, field

from dco_model import DCOParams, PRESETS, pn_linear, tdc_floor_db, with_f0
from loop_model import F_REF, design_pi, open_loop, plant_gain_ps, step_at

# anchor points (offset Hz, L dBc/Hz at 40 MHz carrier)
REF_ANCHORS = {
    "premium": ((100.0, -125.0), (1e3, -142.0), (1e4, -152.0),
                (1e5, -158.0), (1e6, -162.0), (1e7, -165.0)),
    "good": ((100.0, -112.0), (1e3, -132.0), (1e4, -146.0),
             (1e5, -154.0), (1e6, -158.0), (1e7, -160.0)),
    "cheap": ((100.0, -100.0), (1e3, -120.0), (1e4, -135.0),
              (1e5, -145.0), (1e6, -152.0), (1e7, -155.0)),
}
SOURCES = ("ref", "tdc", "dco", "quant", "dlf")


def ref_pn_db(preset: str, f_off: float, shift_db: float = 0.0) -> float:
    """Reference L(f) dBc/Hz at the 40 MHz carrier (log-log interp).

    Below the first anchor the first segment slope is extrapolated;
    above the last anchor the template is flat (floor).
    """
    if preset not in REF_ANCHORS:
        raise ValueError("unknown ref preset %r (choose from %s)"
                         % (preset, ", ".join(sorted(REF_ANCHORS))))
    if not math.isfinite(f_off) or f_off <= 0:
        raise ValueError("offset frequency must be positive and finite")
    if not math.isfinite(shift_db):
        raise ValueError("shift_db must be finite")
    pts = REF_ANCHORS[preset]
    if f_off <= pts[0][0]:
        (f1, l1), (f2, l2) = pts[0], pts[1]
    elif f_off >= pts[-1][0]:
        return pts[-1][1] + shift_db
    else:
        for (f1, l1), (f2, l2) in zip(pts, pts[1:]):
            if f1 <= f_off <= f2:
                break
    frac = math.log10(f_off / f1) / math.log10(f2 / f1)
    return l1 + frac * (l2 - l1) + shift_db


def ref_integral_linear(preset: str, f_lo: float, f_hi: float,
                        shift_db: float = 0.0) -> float:
    """Closed-form integral of L_ref(f) df (power-law segments).

    Independent check of the numeric grid integral with H_lp = 1.
    """
    if not (math.isfinite(f_lo) and math.isfinite(f_hi)) \
            or not 0 < f_lo < f_hi:
        raise ValueError("need finite 0 < f_lo < f_hi")
    pts = [(1.0, ref_pn_db(preset, 1.0, shift_db))] + \
          [(f, l + shift_db) for f, l in REF_ANCHORS[preset]] + \
          [(1e12, REF_ANCHORS[preset][-1][1] + shift_db)]
    total = 0.0
    for (f1, l1), (f2, l2) in zip(pts, pts[1:]):
        a, b = max(f_lo, f1), min(f_hi, f2)
        if b <= a:
            continue
        slope = (l2 - l1) / (10.0 * math.log10(f2 / f1))  # L ~ f^slope
        c = 10.0 ** (l1 / 10.0) / f1 ** slope
        if abs(slope + 1.0) < 1e-12:
            total += c * math.log(b / a)
        else:
            total += c * (b ** (slope + 1) - a ** (slope + 1)) \
                / (slope + 1)
    return total


@dataclass
class NoiseConfig:
    f0: float = 3.6e9
    fc: float = 800e3            # design crossover, Hz
    zero_ratio: float = 4.0
    delay: int = 1
    dt_ps: float = 1.0           # TDC resolution
    dco: str = "lc"              # preset name in dco_model.PRESETS
    dco_pn_shift_db: float = 0.0
    dco_corner_scale: float = 1.0
    dco_floor_shift_db: float = 0.0
    ref: str = "good"            # REF_ANCHORS key, or "none"
    ref_shift_db: float = 0.0
    step_hz: float = None        # None -> cubic law step_at(f0)
    include_quant: bool = True
    dlf_lsb_code: float = 0.0    # DLF output truncation, DCO codes
    gain_err: float = 1.0        # actual/design loop gain (calib resid)
    pole_hz: float = None        # optional extra IIR pole (Day 4: no)
    f_ref: float = F_REF

    def __post_init__(self):
        # Fail fast: several nonsense values otherwise produce plausible
        # but wrong jitter (negative dt_ps squares away, gain_err=0
        # silently opens the loop, delay=-1 is a non-causal advance),
        # and unknown presets surfaced as a bare KeyError deep inside
        # the integration grid.
        positive = ("f0", "fc", "zero_ratio", "dt_ps", "f_ref",
                    "gain_err", "dco_corner_scale")
        for name in positive:
            value = getattr(self, name)
            if not math.isfinite(value) or value <= 0:
                raise ValueError("%s must be positive and finite, got %r"
                                 % (name, value))
        for name in ("dco_pn_shift_db", "dco_floor_shift_db",
                     "ref_shift_db", "dlf_lsb_code"):
            value = getattr(self, name)
            if not math.isfinite(value):
                raise ValueError("%s must be finite, got %r"
                                 % (name, value))
        if self.dlf_lsb_code < 0:
            raise ValueError("dlf_lsb_code must be >= 0")
        if not isinstance(self.delay, int) or isinstance(self.delay, bool) \
                or self.delay < 0:
            raise ValueError("delay must be a non-negative integer "
                             "(reference cycles), got %r" % (self.delay,))
        if self.step_hz is not None and \
                (not math.isfinite(self.step_hz) or self.step_hz <= 0):
            raise ValueError("step_hz must be positive and finite")
        if self.pole_hz is not None and \
                (not math.isfinite(self.pole_hz) or self.pole_hz <= 0):
            raise ValueError("pole_hz must be positive and finite")
        if self.dco not in PRESETS:
            raise ValueError("unknown dco preset %r (choose from %s)"
                             % (self.dco, ", ".join(sorted(PRESETS))))
        if self.ref != "none" and self.ref not in REF_ANCHORS:
            raise ValueError("unknown ref preset %r (choose from %s, none)"
                             % (self.ref, ", ".join(sorted(REF_ANCHORS))))

    def loop_coeffs(self):
        step = self.step_hz if self.step_hz is not None \
            else step_at(self.f0)
        g_design = plant_gain_ps(step, self.f0, self.f_ref)
        kp, ki = design_pi(self.fc, g_design, self.zero_ratio,
                           self.f_ref, self.pole_hz)
        return kp, ki, g_design * self.gain_err, step

    def dco_params(self) -> DCOParams:
        p = with_f0(PRESETS[self.dco], self.f0)
        return DCOParams(
            f0=self.f0,
            pn_1mhz_db=p.pn_1mhz_db + self.dco_pn_shift_db,
            f_corner=p.f_corner * self.dco_corner_scale,
            floor_db=p.floor_db + self.dco_floor_shift_db,
            freq_step=self.step_hz if self.step_hz is not None
            else step_at(self.f0))


def source_psd(cfg: NoiseConfig, f: float) -> dict:
    """Unfiltered output-referred L(f) per source (linear /Hz)."""
    n = cfg.f0 / cfg.f_ref
    step = cfg.step_hz if cfg.step_hz is not None else step_at(cfg.f0)
    out = {}
    out["ref"] = 0.0 if cfg.ref == "none" else \
        n * n * 10.0 ** (ref_pn_db(cfg.ref, f, cfg.ref_shift_db) / 10.0)
    out["tdc"] = 10.0 ** (tdc_floor_db(cfg.f0, cfg.dt_ps * 1e-12,
                                       cfg.f_ref) / 10.0)
    out["dco"] = pn_linear(cfg.dco_params(), f)
    s_f = (step ** 2 / 12.0) / (cfg.f_ref / 2.0)
    out["quant"] = s_f / (2.0 * f * f) if cfg.include_quant else 0.0
    s_dlf = ((cfg.dlf_lsb_code * step) ** 2 / 12.0) / (cfg.f_ref / 2.0)
    out["dlf"] = s_dlf / (2.0 * f * f)
    return out


def transfer(cfg: NoiseConfig, f: float):
    """(|H_lp|^2, |H_hp|^2) at offset f."""
    kp, ki, g, _ = cfg.loop_coeffs()
    loop = open_loop(f, kp, ki, g, cfg.delay, cfg.f_ref, cfg.pole_hz)
    return abs(loop / (1 + loop)) ** 2, abs(1 / (1 + loop)) ** 2


def log_grid(f_lo: float, f_hi: float, n: int):
    if not (math.isfinite(f_lo) and math.isfinite(f_hi)) \
            or not 0 < f_lo < f_hi:
        raise ValueError("need finite 0 < f_lo < f_hi")
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer")
    lo, hi = math.log10(f_lo), math.log10(f_hi)
    return [10.0 ** (lo + (hi - lo) * i / n) for i in range(n + 1)]


def spectrum(cfg: NoiseConfig, freqs) -> list:
    """Rows: f, per-source filtered L dBc/Hz, total, H_lp/H_hp dB."""
    kp, ki, g, _ = cfg.loop_coeffs()
    rows = []
    for f in freqs:
        loop = open_loop(f, kp, ki, g, cfg.delay, cfg.f_ref, cfg.pole_hz)
        hlp = abs(loop / (1 + loop)) ** 2
        hhp = abs(1 / (1 + loop)) ** 2
        psd = source_psd(cfg, f)
        filt = {s: psd[s] * (hlp if s in ("ref", "tdc") else hhp)
                for s in SOURCES}
        tot = sum(filt.values())
        db = lambda x: 10.0 * math.log10(x) if x > 0 else -999.0
        rows.append({"f_hz": f, "hlp_db": db(hlp), "hhp_db": db(hhp),
                     **{s + "_db": db(filt[s]) for s in SOURCES},
                     "total_db": db(tot)})
    return rows


def jitter(cfg: NoiseConfig, f_lo: float = 100.0, f_hi: float = None,
           n_grid: int = 4000, bands: bool = True) -> dict:
    """Component/total RMS jitter (fs) through the real transfer fns.

    Trapezoid on a log grid (Day 4 convention). Also returns per-decade
    band contributions (fs, RSS inside each band) when bands=True.
    """
    if f_hi is None:
        f_hi = cfg.f_ref / 2.0
    if not (math.isfinite(f_lo) and math.isfinite(f_hi)) \
            or not 0 < f_lo < f_hi:
        raise ValueError("jitter band needs finite 0 < f_lo < f_hi")
    kp, ki, g, step = cfg.loop_coeffs()
    freqs = log_grid(f_lo, f_hi, n_grid)
    # hoist source constants; dco_params() per point would be wasteful
    n_ratio = cfg.f0 / cfg.f_ref
    l_tdc = 10.0 ** (tdc_floor_db(cfg.f0, cfg.dt_ps * 1e-12,
                                  cfg.f_ref) / 10.0)
    p = cfg.dco_params()
    pn_a = (10.0 ** (p.pn_1mhz_db / 10.0)
            / (1.0 + p.f_corner / 1e6))
    pn_floor = 10.0 ** (p.floor_db / 10.0)
    s_quant = ((step ** 2 / 12.0) / (cfg.f_ref / 2.0)
               if cfg.include_quant else 0.0)
    s_dlf = ((cfg.dlf_lsb_code * step) ** 2 / 12.0) / (cfg.f_ref / 2.0)

    edges = [f_lo]
    e = 10.0 ** (math.floor(math.log10(f_lo)) + 1)
    while e < f_hi:
        edges.append(e)
        e *= 10.0
    edges.append(f_hi)
    band_int = [{s: 0.0 for s in SOURCES}
                for _ in range(len(edges) - 1)]

    totals = {s: 0.0 for s in SOURCES}
    prev = None
    bi = 0
    for f in freqs:
        loop = open_loop(f, kp, ki, g, cfg.delay, cfg.f_ref, cfg.pole_hz)
        hlp = abs(loop / (1 + loop)) ** 2
        hhp = abs(1 / (1 + loop)) ** 2
        ref = 0.0 if cfg.ref == "none" else n_ratio * n_ratio * \
            10.0 ** (ref_pn_db(cfg.ref, f, cfg.ref_shift_db) / 10.0)
        dco = pn_a * 1e12 * (1.0 / (f * f)
                             + p.f_corner / (f * f * f)) + pn_floor
        vals = {"ref": ref * hlp, "tdc": l_tdc * hlp,
                "dco": dco * hhp,
                "quant": s_quant / (2.0 * f * f) * hhp,
                "dlf": s_dlf / (2.0 * f * f) * hhp}
        if prev is not None:
            df = f - prev[0]
            while bi < len(edges) - 2 and f > edges[bi + 1]:
                bi += 1
            for s in SOURCES:
                area = 0.5 * (vals[s] + prev[1][s]) * df
                totals[s] += area
                band_int[bi][s] += area
        prev = (f, vals)

    conv = lambda x: math.sqrt(2.0 * x) / (2.0 * math.pi * cfg.f0) * 1e15
    out = {s + "_fs": conv(totals[s]) for s in SOURCES}
    out["total_fs"] = math.sqrt(sum(v * v for v in out.values()))
    out["total_noquant_fs"] = math.sqrt(
        out["total_fs"] ** 2 - out["quant_fs"] ** 2)
    out["kp"], out["ki"] = kp, ki
    if bands:
        out["bands"] = []
        for i, bi_int in enumerate(band_int):
            row = {"f_lo": edges[i], "f_hi": edges[i + 1]}
            row.update({s + "_fs": conv(bi_int[s]) for s in SOURCES})
            row["total_fs"] = math.sqrt(
                sum(row[s + "_fs"] ** 2 for s in SOURCES))
            out["bands"].append(row)
    return out


def optimal_fc(cfg: NoiseConfig, fc_lo: float = 10e3,
               fc_hi: float = 2e6, n_grid: int = 900,
               f_lo: float = 100.0, f_hi: float = None) -> tuple:
    """Golden-section optimum of total jitter over design fc."""
    from dataclasses import replace
    if not (math.isfinite(fc_lo) and math.isfinite(fc_hi)) \
            or not 0 < fc_lo < fc_hi:
        raise ValueError("need finite 0 < fc_lo < fc_hi")

    def total(logfc):
        return jitter(replace(cfg, fc=10.0 ** logfc),
                      f_lo=f_lo, f_hi=f_hi,
                      n_grid=n_grid, bands=False)["total_fs"]

    a, b = math.log10(fc_lo), math.log10(fc_hi)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc_, fd_ = total(c), total(d)
    for _ in range(60):
        if fc_ < fd_:
            b, d, fd_ = d, c, fc_
            c = b - gr * (b - a)
            fc_ = total(c)
        else:
            a, c, fc_ = c, d, fd_
            d = a + gr * (b - a)
            fd_ = total(d)
    fc_opt = 10.0 ** ((a + b) / 2.0)
    return fc_opt, jitter(replace(cfg, fc=fc_opt), f_lo=f_lo, f_hi=f_hi,
                          n_grid=4000)


if __name__ == "__main__":
    base = NoiseConfig()
    print("default: 3.6 GHz, fc=800 kHz, zr=4, delay=1, dt=1 ps, "
          "LC DCO, good ref")
    for row in spectrum(base, [1e3, 1e4, 1e5, 3e5, 8e5, 1e6, 3e6, 1e7]):
        print(f"  f={row['f_hz']:>9.0f}  Hlp={row['hlp_db']:6.2f} dB  "
              f"Hhp={row['hhp_db']:6.2f} dB  ref={row['ref_db']:7.2f}  "
              f"tdc={row['tdc_db']:7.2f}  dco={row['dco_db']:7.2f}  "
              f"quant={row['quant_db']:7.2f}  total={row['total_db']:7.2f}"
              " dBc/Hz")
    j = jitter(base)
    print("jitter 100 Hz-20 MHz (fs):",
          {k: round(v, 1) for k, v in j.items()
           if k.endswith("_fs")})
    print("bands:", [(f"{b['f_lo']:.0f}-{b['f_hi']:.0f}",
                      round(b["total_fs"], 1)) for b in j["bands"]])
    for ref in ("none", "premium", "good", "cheap"):
        cfg = NoiseConfig(ref=ref)
        fc_opt, jo = optimal_fc(cfg)
        print(f"ref={ref:8s} fc_opt={fc_opt/1e3:7.1f} kHz  "
              f"total={jo['total_fs']:6.1f} fs  "
              f"(ref {jo['ref_fs']:.1f} / tdc {jo['tdc_fs']:.1f} / "
              f"dco {jo['dco_fs']:.1f} / quant {jo['quant_fs']:.1f})")
    # Day 4 reproduction: no reference, fc sweep optimum at 3.6 GHz
    fc_opt, jo = optimal_fc(NoiseConfig(ref="none"))
    print(f"Day4 check (ref off): fc_opt={fc_opt/1e3:.1f} kHz "
          f"total={jo['total_fs']:.1f} fs (Day 4: 777 kHz / 111.0 fs)")
