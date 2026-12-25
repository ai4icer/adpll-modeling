"""DCO behavioral model (Day 3, 2026-12-13).

Leeson three-segment phase-noise spectrum (1/f^3 flicker upconversion +
1/f^2 white FM + flat floor), KDCO nonlinearity (bow + LC capacitor-bank
cubic law), tuning curve, and frequency-quantization noise.
Pure stdlib: no third-party dependencies.

Anchor definition (fixed on Day 3, differs from the 2026-12-12 prep):
``pn_1mhz_db`` is the TOTAL single-sideband phase noise L(1 MHz) of the
1/f^2 + 1/f^3 part, i.e. what a datasheet/plot reads at 1 MHz offset.
The flat floor is power-summed on top (negligible at 1 MHz for the
presets).  L(f) = 10^(pn_1mhz/10) * (1e6/f)^2 * (1+f_corner/f)
                  / (1+f_corner/1e6)  +  10^(floor/10).

Presets calibrated against public typical values (see Day 3 report):
  LC   : -124 dBc/Hz @1 MHz, corner 300 kHz, floor -160 dBc/Hz
         (2.4-3.7 GHz LC tank measured -125 @1 MHz; 6 GHz dual-core
         -120/-122.5 @1 MHz scales to about -124.4/-126.9 at 3.6 GHz;
         class-F DCO far-out -157 @20 MHz from 2 GHz supports a
         floor near -160 at 3.6 GHz.)
  RING : -105 dBc/Hz @1 MHz, corner 1 MHz, floor -150 dBc/Hz
         (order-of-magnitude ring-DCO preset; published ring DCOs
         span roughly -80..-115 @1 MHz depending on power/topology,
         so treat this preset as a sweep centre, not a typical chip.)
Defaults are model presets, not measurements of any specific silicon.
"""
import math
from dataclasses import dataclass, replace


def _finite(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value):
        raise ValueError("%s must be finite, got %r" % (name, value))
    return value


def _positive(name, value):
    _finite(name, value)
    if value <= 0:
        raise ValueError("%s must be positive and finite, got %r"
                         % (name, value))
    return value


def _nonnegative(name, value):
    _finite(name, value)
    if value < 0:
        raise ValueError("%s must be >= 0 and finite, got %r"
                         % (name, value))
    return value


@dataclass
class DCOParams:
    f0: float = 3.6e9            # carrier / reference tuning point, Hz
    pn_1mhz_db: float = -124.0   # total L(1 MHz), dBc/Hz (see docstring)
    f_corner: float = 300e3      # 1/f^3 corner, Hz
    floor_db: float = -160.0     # flat floor, dBc/Hz
    freq_step: float = 10e3      # fine frequency step at f0, Hz/LSB
    kdco_hz_per_lsb: float = 10e3
    kdco_nonlin: float = 0.0     # fractional bow variation across range
    supply_push_hz_per_v: float = 0.0   # uncalibrated, PVT phase later
    tempco_ppm_per_c: float = 0.0       # uncalibrated, PVT phase later

    def __post_init__(self):
        # Fail fast: a negative freq_step/dt-style quantity squares away
        # in the quantization formulas, a negative f_corner quietly
        # reshapes the Leeson spectrum, and NaN propagates into every
        # jitter figure as a plausible-looking float.  f_corner = 0 is
        # legitimate (pure 1/f^2 + floor, no flicker upconversion).
        for name in ("f0", "freq_step", "kdco_hz_per_lsb"):
            _positive(name, getattr(self, name))
        _nonnegative("f_corner", self.f_corner)
        for name in ("pn_1mhz_db", "floor_db", "supply_push_hz_per_v",
                     "tempco_ppm_per_c"):
            _finite(name, getattr(self, name))
        _finite("kdco_nonlin", self.kdco_nonlin)
        if self.kdco_nonlin <= -1.0:
            raise ValueError(
                "kdco_nonlin must be > -1 (KDCO would reach zero or "
                "reverse sign at band centre), got %r" % (self.kdco_nonlin,))


LC_PRESET = DCOParams()
RING_PRESET = DCOParams(pn_1mhz_db=-105.0, f_corner=1e6, floor_db=-150.0)
PRESETS = {"lc": LC_PRESET, "ring": RING_PRESET}


def pn_linear(p: DCOParams, f_off: float) -> float:
    """Single-sideband L(f) in linear power ratio per Hz."""
    _positive("f_off", f_off)
    shaped = (10.0 ** (p.pn_1mhz_db / 10.0)
              * (1e6 / f_off) ** 2
              * (1.0 + p.f_corner / f_off)
              / (1.0 + p.f_corner / 1e6))
    return shaped + 10.0 ** (p.floor_db / 10.0)


def pn_db(p: DCOParams, f_off: float) -> float:
    """Single-sideband phase noise L(f) in dBc/Hz at offset f_off > 0."""
    return 10.0 * math.log10(pn_linear(p, f_off))


def pn_components_db(p: DCOParams, f_off: float) -> dict:
    """Split L(f) into 1/f^2, 1/f^3 and floor parts (dBc/Hz each)."""
    _positive("f_off", f_off)
    white = (10.0 ** (p.pn_1mhz_db / 10.0) * (1e6 / f_off) ** 2
             / (1.0 + p.f_corner / 1e6))
    flicker = white * p.f_corner / f_off
    return {
        "white_fm_db": 10.0 * math.log10(white),
        "flicker_db": 10.0 * math.log10(flicker) if flicker > 0 else -math.inf,
        "floor_db": p.floor_db,
        "total_db": pn_db(p, f_off),
    }


def _integral_l(p: DCOParams, f_lo: float, f_hi: float) -> float:
    """Closed-form integral of L(f) df from f_lo to f_hi."""
    _positive("f_lo", f_lo)
    _positive("f_hi", f_hi)
    if not f_lo < f_hi:
        raise ValueError("need 0 < f_lo < f_hi, got %r..%r" % (f_lo, f_hi))
    k = 10.0 ** (p.pn_1mhz_db / 10.0) / (1.0 + p.f_corner / 1e6)
    shaped = k * (1e12 * (1.0 / f_lo - 1.0 / f_hi)
                  + 0.5e12 * p.f_corner * (1.0 / f_lo ** 2 - 1.0 / f_hi ** 2))
    return shaped + 10.0 ** (p.floor_db / 10.0) * (f_hi - f_lo)


def integrated_jitter_s(p: DCOParams, f_lo: float, f_hi: float = 40e6) -> float:
    """RMS timing jitter integrating L(f) from f_lo to f_hi (analytic).

    sigma_phi^2 = 2 * integral L(f) df ; sigma_t = sigma_phi/(2*pi*f0).
    With f_lo = loop bandwidth this is the brick-wall approximation of
    the loop high-pass on DCO noise; Day 5 replaces it with the real
    transfer function.
    """
    return math.sqrt(2.0 * _integral_l(p, f_lo, f_hi)) / (2.0 * math.pi * p.f0)


def integrated_jitter_numeric_s(p: DCOParams, f_lo: float, f_hi: float = 40e6,
                                n: int = 20000) -> float:
    """Same integral on a log grid; cross-check for the closed form."""
    _positive("f_lo", f_lo)
    _positive("f_hi", f_hi)
    if not f_lo < f_hi:
        raise ValueError("need 0 < f_lo < f_hi, got %r..%r" % (f_lo, f_hi))
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer, got %r" % (n,))
    lo, hi = math.log10(f_lo), math.log10(f_hi)
    total = 0.0
    prev_f, prev_l = f_lo, pn_linear(p, f_lo)
    for i in range(1, n + 1):
        f = 10.0 ** (lo + (hi - lo) * i / n)
        l = pn_linear(p, f)
        total += 0.5 * (prev_l + l) * (f - prev_f)
        prev_f, prev_l = f, l
    return math.sqrt(2.0 * total) / (2.0 * math.pi * p.f0)


# --- frequency quantization -------------------------------------------------

def freq_quant_sf(p: DCOParams, f_ref: float = 40e6) -> float:
    """White frequency-noise PSD of uniform step quantization, Hz^2/Hz.

    Step df updated at f_ref: S_f = (df^2/12) / (f_ref/2), single-sided.
    This is the unshaped (no DSM dither) worst case; Day 6 adds shaping.
    """
    _positive("f_ref", f_ref)
    return (p.freq_step ** 2 / 12.0) / (f_ref / 2.0)


def quant_pn_db_at(p: DCOParams, f_off: float, f_ref: float = 40e6) -> float:
    """Quantization-noise L(f) = S_f / (2 f^2), dBc/Hz."""
    _positive("f_off", f_off)
    return 10.0 * math.log10(freq_quant_sf(p, f_ref) / (2.0 * f_off ** 2))


def quant_jitter_s(p: DCOParams, bw: float, f_ref: float = 40e6) -> float:
    """Brick-wall jitter of unshaped freq-quant noise above loop BW."""
    _positive("bw", bw)
    _positive("f_ref", f_ref)
    if bw > f_ref / 2.0:
        raise ValueError(
            "bw must be <= f_ref/2 (Nyquist), got bw=%r f_ref=%r"
            % (bw, f_ref))
    sf = freq_quant_sf(p, f_ref)
    var_phi = sf * (1.0 / bw - 2.0 / f_ref)  # = 2 * integral of Lq df
    return math.sqrt(max(var_phi, 0.0)) / (2.0 * math.pi * p.f0)


# --- brick-wall loop combination (Day 4/5 prior, not the real loop) --------

def tdc_floor_db(f0: float, dt: float = 1e-12, f_ref: float = 40e6) -> float:
    """Day 2 TDC white-quantization in-band floor, dBc/Hz."""
    _positive("f0", f0)
    _positive("dt", dt)
    _positive("f_ref", f_ref)
    return 10.0 * math.log10((2.0 * math.pi * f0 * dt) ** 2 / (12.0 * f_ref))


def tdc_jitter_s(f0: float, bw: float, dt: float = 1e-12,
                 f_ref: float = 40e6) -> float:
    """Brick-wall TDC jitter: flat floor integrated 0..BW."""
    _positive("f0", f0)
    _nonnegative("bw", bw)
    _positive("dt", dt)
    _positive("f_ref", f_ref)
    l_tdc = (2.0 * math.pi * f0 * dt) ** 2 / (12.0 * f_ref)
    return math.sqrt(2.0 * l_tdc * bw) / (2.0 * math.pi * f0)


def brickwall_total_jitter_s(p: DCOParams, bw: float, dt: float = 1e-12,
                             f_ref: float = 40e6,
                             include_quant: bool = False) -> dict:
    """RSS of DCO (BW..40M) + TDC (0..BW) [+ unshaped DCO quant]."""
    dco = integrated_jitter_s(p, bw, f_ref)
    tdc = tdc_jitter_s(p.f0, bw, dt, f_ref)
    quant = quant_jitter_s(p, bw, f_ref) if include_quant else 0.0
    return {"dco_s": dco, "tdc_s": tdc, "quant_s": quant,
            "total_s": math.sqrt(dco ** 2 + tdc ** 2 + quant ** 2)}


def optimal_bw(p: DCOParams, dt: float = 1e-12, f_ref: float = 40e6,
               include_quant: bool = False,
               bw_lo: float = 10e3, bw_hi: float = 2e6) -> tuple:
    """Golden-section search of brick-wall optimum BW in [bw_lo, bw_hi].

    Returns (bw_hz, total_jitter_s).  A prior for Day 4/5 only: the real
    loop transfer function, reference noise and DSM shaping move it.
    """
    _positive("dt", dt)
    _positive("f_ref", f_ref)
    _positive("bw_lo", bw_lo)
    _positive("bw_hi", bw_hi)
    if not bw_lo < bw_hi:
        raise ValueError("need bw_lo < bw_hi, got %r..%r" % (bw_lo, bw_hi))
    if bw_hi >= f_ref:
        raise ValueError(
            "bw_hi must be < f_ref (DCO integral is bw..f_ref), "
            "got bw_hi=%r f_ref=%r" % (bw_hi, f_ref))
    if include_quant and bw_hi > f_ref / 2.0:
        raise ValueError(
            "bw_hi must be <= f_ref/2 when include_quant, "
            "got bw_hi=%r f_ref=%r" % (bw_hi, f_ref))

    def total(bw):
        return brickwall_total_jitter_s(p, bw, dt, f_ref, include_quant)["total_s"]
    a, b = math.log10(bw_lo), math.log10(bw_hi)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = total(10 ** c), total(10 ** d)
    for _ in range(80):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = total(10 ** c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = total(10 ** d)
    bw = 10 ** ((a + b) / 2.0)
    return bw, total(bw)


# --- KDCO / tuning curve ----------------------------------------------------

def kdco_at(p: DCOParams, x: float) -> float:
    """Bow-shaped KDCO at normalized tuning position x in [-1, 1]."""
    _finite("x", x)
    if not -1.0 <= x <= 1.0:
        raise ValueError(
            "x must be in [-1, 1] (normalized tuning position), got %r"
            % (x,))
    return p.kdco_hz_per_lsb * (1.0 + p.kdco_nonlin * (1.0 - x * x))


def step_at_freq(p: DCOParams, f: float) -> float:
    """LC capacitor-bank cubic law: step(f) = step(f0) * (f/f0)^3.

    f = 1/sqrt(LC) gives df/dC proportional to f^3, so one fixed unit
    capacitor produces a much larger frequency step at the top of the
    tuning range than at the bottom (9x across 2.4-5 GHz).  Real DCOs
    split coarse/fine banks and sub-bands to contain this; the loop
    gain seen by the DLF scales with the local step either way.
    """
    _positive("f", f)
    return p.freq_step * (f / p.f0) ** 3


def freq_of_code(p: DCOParams, code: float) -> float:
    """Frequency vs fine-bank code around f0 (code 0 -> f0, +code -> up).

    Exact LC relation f = f0 / sqrt(1 - code * 2*step/f0), valid while
    the bracket stays positive; consistent with step_at_freq's cubic law.
    """
    _finite("code", code)
    arg = 1.0 - code * 2.0 * p.freq_step / p.f0
    if arg <= 0:
        raise ValueError("code beyond capacitor-bank range")
    return p.f0 / math.sqrt(arg)


def code_of_freq(p: DCOParams, f: float) -> float:
    """Inverse of freq_of_code (fractional code)."""
    _positive("f", f)
    return (1.0 - (p.f0 / f) ** 2) * p.f0 / (2.0 * p.freq_step)


def with_f0(p: DCOParams, f0: float, scale_pn_with_f0: bool = True) -> DCOParams:
    """Move the operating point; optionally scale PN by 20log10(f0 ratio).

    Phase noise at fixed offset scales roughly as f0^2 for the same
    resonator Q / power (Leeson), so a preset anchored at 3.6 GHz is
    about 3.5 dB better at 2.4 GHz and 2.9 dB worse at 5 GHz.
    """
    _positive("f0", f0)
    if scale_pn_with_f0:
        return replace(p, f0=f0,
                       pn_1mhz_db=p.pn_1mhz_db + 20.0 * math.log10(f0 / p.f0))
    return replace(p, f0=f0)


if __name__ == "__main__":
    for name, p in PRESETS.items():
        print(f"[{name}] f0={p.f0/1e9:.1f} GHz PN@1MHz={p.pn_1mhz_db:.0f} "
              f"corner={p.f_corner/1e3:.0f} kHz floor={p.floor_db:.0f} "
              f"step={p.freq_step/1e3:.0f} kHz")
        for f in (1e3, 1e4, 1e5, 3e5, 1e6, 1e7, 4e7):
            print(f"  {f:>9.0f} Hz  {pn_db(p, f):7.2f} dBc/Hz")
        for bw in (10e3, 50e3, 100e3, 300e3, 500e3, 1e6, 2e6):
            r = brickwall_total_jitter_s(p, bw, include_quant=True)
            print(f"  BW {bw:>8.0f} Hz  DCO {r['dco_s']*1e15:8.1f} fs  "
                  f"TDC {r['tdc_s']*1e15:6.1f} fs  quant {r['quant_s']*1e15:6.1f} fs  "
                  f"total {r['total_s']*1e15:8.1f} fs")
        for inc in (False, True):
            bw, tot = optimal_bw(p, include_quant=inc)
            print(f"  optimal BW (quant={'in' if inc else 'out'}): "
                  f"{bw/1e3:.0f} kHz, total {tot*1e15:.1f} fs")
        print(f"  analytic vs numeric jitter @BW=300k: "
              f"{integrated_jitter_s(p, 300e3)*1e15:.3f} vs "
              f"{integrated_jitter_numeric_s(p, 300e3)*1e15:.3f} fs")
    p = LC_PRESET
    print("LC step vs frequency (cubic law, 10 kHz @3.6 GHz):")
    for f in (2.4e9, 3.0e9, 3.6e9, 4.2e9, 5.0e9):
        print(f"  {f/1e9:.1f} GHz  step {step_at_freq(p, f)/1e3:6.2f} kHz/LSB")
