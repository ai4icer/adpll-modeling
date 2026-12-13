"""Day 3 DCO sweep: grid + Monte Carlo, pure stdlib.

Blocks:
  A  deterministic grid: f0 x PN@1MHz x corner x floor x BW x step
     -> DCO/TDC/quant brick-wall jitter + optimal BW per combo (once)
  B  parameter-uncertainty MC around LC and ring presets
     -> distribution of optimal BW and jitter, sensitivity samples
  C  capacitor-bank mismatch MC (unary / binary / segmented fine bank)
     -> step DNL/INL, monotonicity, missing codes
  D  time-domain phase-noise synthesis (freq-domain Gaussian, IFFT)
     + Welch PSD estimate + TIE-difference statistics vs analytic
  E  tuning-range / sub-band arithmetic (once)

Rounds of B/C/D repeat with fresh seeds until the deadline; every row
is a new Monte Carlo sample (same pattern as Day 2).  Rows stream to
JSONL so a deadline stop loses nothing.
"""
import argparse
import cmath
import json
import math
import random
import time

from dco_model import (DCOParams, LC_PRESET, RING_PRESET, pn_db, pn_linear,
                       brickwall_total_jitter_s, optimal_bw, step_at_freq,
                       code_of_freq, with_f0)

F_REF = 40e6


def emit(fh, row):
    fh.write(json.dumps(row, separators=(",", ":")) + "\n")


# --- Block A -----------------------------------------------------------------

def block_a(fh):
    f0s = [2.4e9, 3.0e9, 3.6e9, 4.2e9, 5.0e9]
    pns = [-130, -127, -124, -121, -118, -112, -105]
    corners = [30e3, 100e3, 300e3, 1e6, 2e6]
    floors = [-170, -160, -150]
    steps = [1e3, 3e3, 10e3, 30e3, 100e3]
    bws = [10 ** (4 + i * (math.log10(2e6) - 4) / 20) for i in range(21)]
    n = 0
    for f0 in f0s:
        for pn in pns:
            # pn is quoted at 3.6 GHz; scale with carrier (Leeson f0^2)
            pn_f0 = pn + 20 * math.log10(f0 / 3.6e9)
            for corner in corners:
                for floor in floors:
                    for step in steps:
                        p = DCOParams(f0=f0, pn_1mhz_db=pn_f0, f_corner=corner,
                                      floor_db=floor, freq_step=step)
                        bw_opt, tot_opt = optimal_bw(p, include_quant=True)
                        bw_opt_nq, tot_opt_nq = optimal_bw(p, include_quant=False)
                        for bw in bws:
                            r = brickwall_total_jitter_s(p, bw, include_quant=True)
                            emit(fh, {"b": "A", "f0": f0, "pn": pn, "corner": corner,
                                      "floor": floor, "step": step, "bw": round(bw),
                                      "dco_fs": r["dco_s"] * 1e15,
                                      "tdc_fs": r["tdc_s"] * 1e15,
                                      "quant_fs": r["quant_s"] * 1e15,
                                      "tot_fs": r["total_s"] * 1e15,
                                      "bw_opt": bw_opt, "tot_opt_fs": tot_opt * 1e15,
                                      "bw_opt_nq": bw_opt_nq,
                                      "tot_opt_nq_fs": tot_opt_nq * 1e15})
                            n += 1
    return n


# --- Block B -----------------------------------------------------------------

def block_b(fh, rng, n_samples=20000):
    """Parameter uncertainty: lognormal-ish spreads around each preset.

    Spreads are modelling assumptions, not process data: PN +-2 dB
    (1 sigma), corner x/1.9, floor +-3 dB, step x/1.4, f0 uniform over
    the 2.4-5 GHz range with PN scaled by carrier.
    """
    for preset_name, preset in (("lc", LC_PRESET), ("ring", RING_PRESET)):
        for _ in range(n_samples // 2):
            f0 = rng.uniform(2.4e9, 5.0e9)
            pn = (preset.pn_1mhz_db + rng.gauss(0, 2.0)
                  + 20 * math.log10(f0 / 3.6e9))
            corner = preset.f_corner * 10 ** rng.gauss(0, 0.28)
            floor = preset.floor_db + rng.gauss(0, 3.0)
            step = 10e3 * 10 ** rng.gauss(0, 0.15)
            p = DCOParams(f0=f0, pn_1mhz_db=pn, f_corner=corner,
                          floor_db=floor, freq_step=step)
            bw_opt, tot_opt = optimal_bw(p, include_quant=True)
            row = {"b": "B", "preset": preset_name, "f0": f0,
                   "pn_at_f0": pn, "corner": corner, "floor": floor,
                   "step": step, "bw_opt": bw_opt, "tot_opt_fs": tot_opt * 1e15}
            for bw in (100e3, 300e3, 1e6):
                r = brickwall_total_jitter_s(p, bw, include_quant=True)
                row[f"tot_{int(bw/1e3)}k_fs"] = r["total_s"] * 1e15
            emit(fh, row)
    return n_samples


# --- Block C -----------------------------------------------------------------

def _bank_steps(rng, arch, sigma_u, n_codes=256):
    """Frequency steps (Hz) of a fine cap bank at 3.6 GHz, 10 kHz nominal.

    Unit capacitor relative mismatch sigma_u (Pelgrom: a weight-w device
    built from w units has relative sigma sigma_u/sqrt(w)).  Frequency
    follows the exact LC relation f = f_start/sqrt(1 + dC/C) with the
    bank centred so mid-code sits at 3.6 GHz.
    """
    f_mid, step_nom = 3.6e9, 10e3
    dc_rel = 2.0 * step_nom / f_mid          # dC/C per LSB at mid-code
    if arch == "unary":
        weights = [1.0] * (n_codes - 1)
        caps = [w * (1.0 + rng.gauss(0, sigma_u)) for w in weights]
        cum = [0.0]
        for c in caps:
            cum.append(cum[-1] + c)
    elif arch == "binary":
        bits = [1, 2, 4, 8, 16, 32, 64, 128]
        dev = [w * (1.0 + rng.gauss(0, sigma_u / math.sqrt(w))) for w in bits]
        cum = []
        for code in range(n_codes):
            cum.append(sum(dev[b] for b in range(8) if code >> b & 1))
    elif arch == "segmented":                # 4 unary MSB + 4 binary LSB
        msb = [16.0 * (1.0 + rng.gauss(0, sigma_u / 4.0)) for _ in range(15)]
        lsb = [w * (1.0 + rng.gauss(0, sigma_u / math.sqrt(w)))
               for w in (1, 2, 4, 8)]
        cum = []
        for code in range(n_codes):
            cum.append(sum(msb[:code >> 4])
                       + sum(lsb[b] for b in range(4) if code >> b & 1))
    else:
        raise ValueError(arch)
    # centre: code 128 -> 3.6 GHz; +code adds capacitance -> frequency down
    freqs = [f_mid / math.sqrt(1.0 + (c - cum[128]) * dc_rel) for c in cum]
    steps = [freqs[i] - freqs[i + 1] for i in range(n_codes - 1)]  # positive
    return steps, freqs


def block_c(fh, rng, trials=2000):
    n = 0
    for arch in ("unary", "binary", "segmented"):
        for sigma_u in (0.001, 0.003, 0.01, 0.03):
            for _ in range(trials):
                steps, freqs = _bank_steps(rng, arch, sigma_u)
                dnl = [s / 10e3 - 1.0 for s in steps]
                # INL vs endpoint straight line (includes systematic LC
                # curvature) and vs the ideal no-mismatch LC curve
                # (mismatch only).
                f_lo, f_hi = freqs[-1], freqs[0]
                inl = [abs(freqs[i] - (f_hi + (f_lo - f_hi) * i / 255)) / 10e3
                       for i in range(256)]
                dc_rel = 2.0 * 10e3 / 3.6e9
                inl_mm = [abs(freqs[i] - 3.6e9 / math.sqrt(
                    1.0 + (i - 128) * dc_rel)) / 10e3 for i in range(256)]
                emit(fh, {"b": "C", "arch": arch, "sigma_u": sigma_u,
                          "dnl_max": max(dnl), "dnl_min": min(dnl),
                          "dnl_rms": math.sqrt(sum(d * d for d in dnl) / len(dnl)),
                          "inl_max_lsb": max(inl),
                          "inl_mm_max_lsb": max(inl_mm),
                          "nonmono": sum(1 for s in steps if s <= 0),
                          "step_mid_khz": steps[127] / 1e3,
                          "range_mhz": (f_hi - f_lo) / 1e6})
                n += 1
    return n


# --- Block D -----------------------------------------------------------------

def _fft(a, invert=False):
    n = len(a)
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
        ang = (2j if invert else -2j) * math.pi / length
        wlen = cmath.exp(ang)
        for i in range(0, n, length):
            w = 1 + 0j
            half = length // 2
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length *= 2
    if invert:
        for i in range(n):
            a[i] /= n
    return a


def _synth_phase(rng, p, n=32768, fs=80e6):
    """Gaussian phase-noise time series with one-sided PSD S_phi=2L(f)."""
    df = fs / n
    spec = [0j] * n
    for k in range(1, n // 2):
        s1 = 2.0 * pn_linear(p, k * df)          # one-sided PSD, rad^2/Hz
        var = s1 * df * n * n / 2.0              # E|X[k]|^2 (Hermitian pair)
        sd = math.sqrt(var / 2.0)
        spec[k] = complex(rng.gauss(0, sd), rng.gauss(0, sd))
        spec[n - k] = spec[k].conjugate()
    _fft(spec, invert=True)
    return [z.real for z in spec]


def _welch_psd(x, fs=80e6, m=8192):
    """One-sided Welch PSD (rad^2/Hz), Hann, 50% overlap."""
    win = [0.5 - 0.5 * math.cos(2 * math.pi * i / (m - 1)) for i in range(m)]
    u = sum(w * w for w in win) / m
    acc = [0.0] * (m // 2)
    segs = 0
    for start in range(0, len(x) - m + 1, m // 2):
        seg = [complex(x[start + i] * win[i], 0.0) for i in range(m)]
        _fft(seg)
        for k in range(m // 2):
            acc[k] += (seg[k].real ** 2 + seg[k].imag ** 2)
        segs += 1
    scale = 2.0 / (fs * m * u * segs)
    return [a * scale for a in acc], fs / m


D_CONFIGS = [
    ("lc", LC_PRESET),
    ("ring", RING_PRESET),
    ("lc_corner30k", DCOParams(f_corner=30e3)),
    ("lc_corner2m", DCOParams(f_corner=2e6)),
    ("lc_pn118", DCOParams(pn_1mhz_db=-118.0)),
    ("lc_floor150", DCOParams(floor_db=-150.0)),
]


def _tie_diff_theory_fs(p, tau, f_lo, f_hi=40e6):
    """RMS TIE increment over lag tau, integral truncated at f_lo.

    Free-running phase with 1/f^3 PSD is non-stationary: the increment
    variance depends on the low-frequency cutoff, here the synthesis
    record length (f_lo = fs/N).  Day 7 must state its window too.
    """
    tot, prev = 0.0, None
    lo, hi = math.log10(f_lo), math.log10(f_hi)
    for i in range(4001):
        f = 10 ** (lo + (hi - lo) * i / 4000)
        v = 4.0 * pn_linear(p, f) * (1.0 - math.cos(2 * math.pi * f * tau))
        if prev is not None:
            tot += 0.5 * (v + prev[1]) * (f - prev[0])
        prev = (f, v)
    return math.sqrt(tot) / (2 * math.pi * p.f0) * 1e15


def block_d(fh, rng, realizations=24):
    n = 0
    fs, n_synth = 80e6, 32768
    for name, p in D_CONFIGS:
        tie_theory = {lag: _tie_diff_theory_fs(p, lag * 1e-6, fs / n_synth)
                      for lag in (1, 10)}
        for _ in range(realizations):
            phase = _synth_phase(rng, p, n=n_synth, fs=fs)
            psd, df = _welch_psd(phase, fs=fs)
            row = {"b": "D", "cfg": name}
            # band-averaged L(f) estimate vs band-averaged analytic
            # (same bins, so Hann smoothing on a steep slope is the
            # only remaining bias, documented in the report)
            for f_probe in (40e3, 100e3, 300e3, 1e6, 3e6, 10e6):
                k0 = max(1, int(f_probe / df))
                band = psd[k0:k0 + 4]
                l_est = (sum(band) / len(band)) / 2.0
                l_th = sum(pn_linear(p, (k0 + i) * df) for i in range(4)) / 4
                row[f"l_{int(f_probe/1e3)}k_db"] = 10 * math.log10(l_est)
                row[f"l_{int(f_probe/1e3)}k_theory_db"] = 10 * math.log10(l_th)
            # integrated jitter from Welch PSD above brick-wall BW
            for bw in (300e3, 1e6):
                k0 = int(bw / df)
                var_phi = sum(psd[k0:]) * df
                row[f"jit_{int(bw/1e3)}k_fs"] = (
                    math.sqrt(var_phi) / (2 * math.pi * p.f0) * 1e15)
            # TIE difference (phase increment) rms at two lags
            for lag_us in (1, 10):
                lag = int(lag_us * 1e-6 * fs)
                diffs = [phase[i + lag] - phase[i]
                         for i in range(0, len(phase) - lag, 7)]
                rms = math.sqrt(sum(d * d for d in diffs) / len(diffs))
                row[f"tie_diff_{lag_us}us_fs"] = (
                    rms / (2 * math.pi * p.f0) * 1e15)
                row[f"tie_diff_{lag_us}us_theory_fs"] = tie_theory[lag_us]
            emit(fh, row)
            n += 1
    return n


# --- Block E -----------------------------------------------------------------

def block_e(fh):
    p = LC_PRESET
    n = 0
    for f in (2.4e9, 2.8e9, 3.2e9, 3.6e9, 4.0e9, 4.5e9, 5.0e9):
        emit(fh, {"b": "E", "kind": "step_vs_freq", "f": f,
                  "step_khz": step_at_freq(p, f) / 1e3,
                  "code_from_3p6": code_of_freq(p, f)})
        n += 1
    for fine_codes in (256, 1024, 4096, 16384):
        for overlap in (1.0, 2.0):   # coarse step = fine range / overlap
            fine_range = fine_codes * 10e3
            coarse_step = fine_range / overlap
            sub_bands = math.ceil(2.6e9 / coarse_step)
            emit(fh, {"b": "E", "kind": "subbands", "fine_codes": fine_codes,
                      "overlap": overlap, "fine_range_mhz": fine_range / 1e6,
                      "sub_bands": sub_bands})
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--deadline-s", type=float, default=3300.0)
    ap.add_argument("--seed", type=int, default=20261213)
    args = ap.parse_args()
    t0 = time.time()
    counts = {}
    with open(args.out, "w") as fh:
        for name, fn in (("A", lambda: block_a(fh)), ("E", lambda: block_e(fh))):
            counts[name] = fn()
            fh.flush()
            print(f"block {name}: {counts[name]} rows, "
                  f"{time.time()-t0:.0f}s elapsed", flush=True)
        rnd = 0
        while time.time() - t0 < args.deadline_s:
            rnd += 1
            rng = random.Random(args.seed + rnd)
            for name, fn in (("B", block_b), ("C", block_c), ("D", block_d)):
                counts[name] = counts.get(name, 0) + fn(fh, rng)
                fh.flush()
                print(f"round {rnd} block {name}: total {counts[name]} rows, "
                      f"{time.time()-t0:.0f}s elapsed", flush=True)
                if time.time() - t0 >= args.deadline_s:
                    break
    print(f"done {counts} in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
