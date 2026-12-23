#!/usr/bin/env python3
"""ADPLL TDC behavior model (Day 2).

Stdlib-only: no numpy required, runs anywhere Python 3.8+ does.

Conventions
-----------
- Time/phase-error inputs are in LSB units unless a name says ``_ps``.
  1 LSB = dt_res (TDC resolution). Convert: t_ps = x_lsb * dt_res_ps.
- The TDC has ``n_codes`` codes spanning roughly one DCO period
  (n_codes ~= T_dco / dt_res). Code k nominal center is k - n_codes/2 (LSB).
- INL[k] shifts the actual center of code k; thresholds are midpoints of
  adjacent actual centers. The decoder reconstructs the *nominal* center,
  so INL appears directly as measurement error.
- DNL[k] = width of code k - 1 LSB (width from actual thresholds).
"""
import bisect
import math
import random

# ---------------------------------------------------------------- theory

def _finite(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value):
        raise ValueError("%s must be a finite number" % name)
    return float(value)


def _positive(name, value):
    value = _finite(name, value)
    if value <= 0:
        raise ValueError("%s must be positive" % name)
    return value


def _nonnegative(name, value):
    value = _finite(name, value)
    if value < 0:
        raise ValueError("%s must be non-negative" % name)
    return value


def _n_codes(value):
    if isinstance(value, bool) or not isinstance(value, int) or value < 2:
        raise ValueError("n_codes must be an integer >= 2")
    return value

def quant_var_lsb2():
    """Ideal uniform-quantizer error variance, LSB^2 (= 1/12)."""
    return 1.0 / 12.0


def tdc_phase_noise_dbc_hz(dt_res_ps, f_out_hz, f_ref_hz):
    """In-band TDC quantization phase-noise floor, single sideband.

    L = 10*log10[(2*pi*f_out*dt_res)^2 / (12*f_ref)]  dBc/Hz
    White-quantization approximation; valid when the TDC input is 'busy'
    (input sigma >> LSB or dithered), see Day 2 sweep for the breakdown.
    """
    dt = _positive("dt_res_ps", dt_res_ps) * 1e-12
    f_out_hz = _positive("f_out_hz", f_out_hz)
    f_ref_hz = _positive("f_ref_hz", f_ref_hz)
    return 10.0 * math.log10((2.0 * math.pi * f_out_hz * dt) ** 2 / (12.0 * f_ref_hz))


def tdc_jitter_contrib_fs(dt_res_ps, bw_hz, f_ref_hz):
    """RMS jitter from the TDC floor integrated over a brick-wall loop BW.

    sigma_t = (dt_res/sqrt(12)) * sqrt(2*BW/f_ref)
    """
    dt_res_ps = _positive("dt_res_ps", dt_res_ps)
    bw_hz = _nonnegative("bw_hz", bw_hz)
    f_ref_hz = _positive("f_ref_hz", f_ref_hz)
    return dt_res_ps * 1000.0 / math.sqrt(12.0) * math.sqrt(2.0 * bw_hz / f_ref_hz)


def spur_dbc_from_time_error(e_amp_ps, f_out_hz):
    """Single-sideband spur level for sinusoidal time error of amplitude e_amp.

    Phase-modulation index beta = 2*pi*f_out*e_amp; spur ~= 20*log10(beta/2)
    for beta << 1.
    """
    e_amp_ps = _nonnegative("e_amp_ps", e_amp_ps)
    f_out_hz = _positive("f_out_hz", f_out_hz)
    beta = 2.0 * math.pi * f_out_hz * e_amp_ps * 1e-12
    if beta == 0:
        return -300.0
    return 20.0 * math.log10(beta / 2.0)


def n_codes_for(dt_res_ps, f_out_hz):
    """Codes spanning one DCO period at this resolution."""
    dt_res_ps = _positive("dt_res_ps", dt_res_ps)
    f_out_hz = _positive("f_out_hz", f_out_hz)
    return max(4, int(round(1.0 / (f_out_hz * dt_res_ps * 1e-12))))


# ---------------------------------------------------------------- INL shapes

def inl_profile(n_codes, shape="ideal", peak_lsb=0.0, sigma_dnl=0.0, rng=None):
    """Return INL list (LSB) per code.

    shape: 'ideal' | 'bow' (quadratic, 0 at ends, peak at center)
           | 'cubic' (peak at ends, opposite signs) | 'sine' (one period)
           | 'random' (cumulative sum of per-code DNL ~ N(0, sigma_dnl),
                       linearly detrended so INL ends are 0)
    Systematic shapes are scaled so max|INL| = peak_lsb.
    """
    n = _n_codes(n_codes)
    if shape not in ("ideal", "bow", "cubic", "sine", "random"):
        raise ValueError("unknown INL shape %r" % (shape,))
    peak_lsb = _nonnegative("peak_lsb", peak_lsb)
    sigma_dnl = _nonnegative("sigma_dnl", sigma_dnl)
    if shape == "ideal" or (shape != "random" and peak_lsb == 0.0):
        return [0.0] * n
    if shape == "random":
        rng = rng or random.Random(0)
        acc, out = 0.0, []
        for _ in range(n):
            acc += rng.gauss(0.0, sigma_dnl)
            out.append(acc)
        # detrend: remove line through endpoints (gain/offset are separate knobs)
        a, b = out[0], out[-1]
        return [v - (a + (b - a) * i / (n - 1)) for i, v in enumerate(out)]
    raw = []
    for k in range(n):
        x = (2.0 * k / (n - 1)) - 1.0 if n > 1 else 0.0   # -1..1
        if shape == "bow":
            raw.append(1.0 - x * x)
        elif shape == "cubic":
            raw.append(x ** 3)
        elif shape == "sine":
            raw.append(math.sin(math.pi * x))
        else:
            raise ValueError("unknown INL shape %r" % shape)
    m = max(abs(v) for v in raw) or 1.0
    return [peak_lsb * v / m for v in raw]


# ---------------------------------------------------------------- TDC

class TDC:
    def __init__(self, dt_res_ps=1.0, n_codes=278, inl=None,
                 gain_err=0.0, offset_lsb=0.0):
        self.dt_res_ps = _positive("dt_res_ps", dt_res_ps)
        self.n_codes = _n_codes(n_codes)
        raw_inl = [0.0] * n_codes if inl is None else list(inl)
        if len(raw_inl) != n_codes:
            raise ValueError("inl length must equal n_codes")
        self.inl = [_finite("inl[%d]" % k, v) for k, v in enumerate(raw_inl)]
        self.gain_err = _finite("gain_err", gain_err)
        if self.gain_err <= -1.0:
            raise ValueError("gain_err must be > -1 (non-positive TDC gain)")
        self.offset_lsb = _finite("offset_lsb", offset_lsb)
        half = n_codes / 2.0
        self.nominal = [k - half for k in range(n_codes)]          # decoder output
        centers = [(k - half + self.inl[k]) * (1.0 + gain_err) + offset_lsb
                   for k in range(n_codes)]
        self.centers = centers
        # thresholds between adjacent centers; clip outside range to end codes
        self.thresholds = [(centers[k] + centers[k + 1]) / 2.0
                           for k in range(n_codes - 1)]

    def quantize(self, x_lsb):
        """Input time error (LSB) -> (code, reconstructed LSB, error LSB)."""
        x_lsb = _finite("x_lsb", x_lsb)
        k = bisect.bisect_right(self.thresholds, x_lsb)
        recon = self.nominal[k]
        return k, recon, recon - x_lsb

    def dnl(self):
        """Per-code DNL (LSB); end codes use their single-sided width proxy."""
        thr = self.thresholds
        widths = []
        for k in range(self.n_codes):
            lo = thr[k - 1] if k > 0 else thr[0] - 1.0
            hi = thr[k] if k < len(thr) else thr[-1] + 1.0
            widths.append(hi - lo)
        return [w - 1.0 for w in widths]

    def inl_stats(self):
        d = self.dnl()
        return {
            "inl_peak_lsb": max(abs(v) for v in self.inl),
            "inl_rms_lsb": math.sqrt(sum(v * v for v in self.inl) / len(self.inl)),
            "dnl_max_lsb": max(d), "dnl_min_lsb": min(d),
            "missing_codes": sum(1 for v in d if v <= -0.999),
        }


# ---------------------------------------------------------------- spectral helpers (stdlib FFT)

def fft(a):
    """Iterative radix-2 FFT; len(a) must be a power of two. Returns list[complex]."""
    a = list(a)
    n = len(a)
    if n == 0 or n & (n - 1):
        raise ValueError("fft length must be a power of two")
    a = [complex(v) for v in a]
    if any(not (math.isfinite(v.real) and math.isfinite(v.imag)) for v in a):
        raise ValueError("fft inputs must be finite")
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j |= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        ang = -2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(length // 2):
                u, v = a[i + k], a[i + k + length // 2] * w
                a[i + k] = u + v
                a[i + k + length // 2] = u - v
                w *= wlen
        length <<= 1
    return a


def periodogram_psd(x, f_ref_hz):
    """One-sided PSD of a real sequence sampled at f_ref (units: x^2/Hz).

    Rectangular window; caller averages segments / uses coherent tones.
    Returns (freqs_hz, psd) for bins 0..n/2.
    """
    x = [_finite("x[%d]" % k, v) for k, v in enumerate(x)]
    n = len(x)
    if n < 2 or n & (n - 1):
        raise ValueError("periodogram length must be a power of two >= 2")
    f_ref_hz = _positive("f_ref_hz", f_ref_hz)
    mean = sum(x) / n
    spec = fft([complex(v - mean, 0.0) for v in x])
    df = f_ref_hz / n
    psd = []
    for k in range(n // 2 + 1):
        p = (abs(spec[k]) ** 2) / (n * f_ref_hz)
        if 0 < k < n // 2:
            p *= 2.0
        psd.append(p)
    return [k * df for k in range(n // 2 + 1)], psd


def largest_tone(x):
    """Largest non-DC tone in a real sequence: (bin, amplitude, power_fraction).

    Amplitude is peak amplitude of the equivalent sinusoid (same units as x).
    """
    x = [_finite("x[%d]" % k, v) for k, v in enumerate(x)]
    n = len(x)
    if n < 4 or n & (n - 1):
        raise ValueError("largest_tone length must be a power of two >= 4")
    mean = sum(x) / n
    spec = fft([complex(v - mean, 0.0) for v in x])
    best_k, best_p = 1, -1.0
    total = 0.0
    for k in range(1, n // 2):
        p = abs(spec[k]) ** 2
        total += p
        if p > best_p:
            best_k, best_p = k, p
    amp = 2.0 * math.sqrt(best_p) / n
    return best_k, amp, (best_p / total if total > 0 else 0.0)


if __name__ == "__main__":
    # quick self-check against Day 1 baseline numbers
    for dt in (0.5, 1.0, 2.0, 5.0, 10.0):
        row = [tdc_phase_noise_dbc_hz(dt, f, 40e6) for f in (2.4e9, 3.6e9, 5.0e9)]
        print("dt=%4.1f ps  L_TDC @2.4/3.6/5.0GHz = %s dBc/Hz"
              % (dt, " ".join("%.1f" % v for v in row)))
    print("jitter contrib dt=1ps BW=100k/500k/1M/2M:",
          ["%.0f fs" % tdc_jitter_contrib_fs(1.0, bw, 40e6)
           for bw in (1e5, 5e5, 1e6, 2e6)])
    t = TDC(1.0, 278, inl_profile(278, "bow", 0.5))
    print("bow INL 0.5 LSB:", t.inl_stats())
