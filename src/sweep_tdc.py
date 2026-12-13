#!/usr/bin/env python3
"""Day 2 TDC parameter sweep / Monte Carlo (stdlib only).

Blocks
  A white 'busy' input   : quantization error variance, PSD floor & flatness vs INL
  B Gaussian residual    : effective gain / error variance when sigma_in ~< 1 LSB
                           (locked-loop regime where white-noise model breaks)
  C fractional sawtooth  : periodic phase error -> error tone -> spur level vs
                           INL shape/peak, resolution (n_codes), fractional alpha
  D random-INL devices   : Monte Carlo over per-code DNL sigma; INL/DNL stats,
                           missing codes, sawtooth spur distribution
  E sine input           : harmonic distortion vs INL shape/peak

Each repeat uses fresh seeds / sawtooth phase offsets, so repeats are genuine
extra Monte Carlo samples. Rows are appended as JSONL and flushed per config,
so a deadline stop still leaves usable partial data.
"""
import argparse
import json
import math
import os
import random
import sys
import time
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tdc_model import (TDC, inl_profile, largest_tone, n_codes_for,
                       periodogram_psd, spur_dbc_from_time_error,
                       tdc_phase_noise_dbc_hz)

F_REF = 40e6
F_OUT = 3.6e9


class Runner:
    def __init__(self, out_path, scale, deadline_s):
        self.scale = scale
        self.deadline = time.time() + deadline_s if deadline_s else None
        self.fh = open(out_path, "a")
        self.rows = 0
        self.t0 = time.time()

    def n(self, base):
        return max(1024, int(base * self.scale))

    def emit(self, row):
        row["elapsed_s"] = round(time.time() - self.t0, 2)
        self.fh.write(json.dumps(row) + "\n")
        self.fh.flush()
        self.rows += 1

    def time_left(self):
        return self.deadline is None or time.time() < self.deadline


def err_stats(errs):
    n = len(errs)
    mean = sum(errs) / n
    var = sum((e - mean) ** 2 for e in errs) / n
    return mean, var


# ------------------------------------------------------------------ block A
def block_a(r, rep):
    variants = [("ideal", 0.0, 0.0)]
    variants += [("bow", p, 0.0) for p in (0.1, 0.5, 1.0, 2.0)]
    variants += [("sine", p, 0.0) for p in (0.5, 2.0)]
    variants += [("cubic", p, 0.0) for p in (0.5, 2.0)]
    variants += [("random", 0.0, s) for s in (0.1, 0.3)]
    n_codes, seg = 278, 8192
    total = r.n(262144)
    for shape, peak, sd in variants:
        if not r.time_left():
            return
        rng = random.Random(1000 * rep + zlib.crc32(repr((shape, peak, sd)).encode()) % 997)
        tdc = TDC(1.0, n_codes, inl_profile(n_codes, shape, peak, sd, rng))
        errs, prev, lag1_num = [], None, 0.0
        psd_acc, nseg = None, 0
        done = 0
        while done < total:
            chunk = []
            for _ in range(seg):
                x = rng.uniform(-0.45 * n_codes, 0.45 * n_codes)
                _, _, e = tdc.quantize(x)
                chunk.append(e)
                if prev is not None:
                    lag1_num += e * prev
                prev = e
            errs.extend(chunk)
            _, psd = periodogram_psd(chunk, F_REF)   # LSB^2/Hz
            psd_acc = psd if psd_acc is None else [a + b for a, b in zip(psd_acc, psd)]
            nseg += 1
            done += seg
        mean, var = err_stats(errs)
        psd = [p / nseg for p in psd_acc]
        band = psd[10:4000]
        psd_mean = sum(band) / len(band)
        # flatness: 64-bin block averages, max-min in dB
        blocks = [sum(band[i:i + 64]) / 64 for i in range(0, len(band) - 63, 64)]
        flat_db = 10 * math.log10(max(blocks) / min(blocks))
        # PSD floor as phase noise at reference config (1 ps, 3.6 GHz):
        # L = 10log10[(2*pi*f_out)^2 * S_t / 2], S_t = psd_lsb * dt^2
        s_t = psd_mean * (1e-12 ** 2)
        l_floor = 10 * math.log10((2 * math.pi * F_OUT) ** 2 * s_t / 2.0)
        r.emit({"block": "A", "rep": rep, "shape": shape, "peak_lsb": peak,
                "sigma_dnl": sd, "n": len(errs), "err_mean_lsb": mean,
                "err_var_lsb2": var, "err_var_ratio_vs_1_12": var * 12.0,
                "lag1_autocorr": (lag1_num / (len(errs) - 1) - mean * mean) / var if var else 0.0,
                "psd_flatness_db": flat_db, "l_floor_dbc_hz": l_floor,
                "l_theory_dbc_hz": tdc_phase_noise_dbc_hz(1.0, F_OUT, F_REF),
                **tdc.inl_stats()})


# ------------------------------------------------------------------ block B
def block_b(r, rep):
    variants = [("ideal", 0.0, 0.0), ("bow", 0.5, 0.0), ("bow", 2.0, 0.0),
                ("sine", 0.5, 0.0), ("random", 0.0, 0.2)]
    sigmas = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
    mus = (0.0, 0.25, 0.5)
    n_codes, total = 278, r.n(131072)
    for shape, peak, sd in variants:
        rng_dev = random.Random(5000 * rep + zlib.crc32(repr((shape, peak, sd)).encode()) % 991)
        tdc = TDC(1.0, n_codes, inl_profile(n_codes, shape, peak, sd, rng_dev))
        for sigma in sigmas:
            for mu in mus:
                if not r.time_left():
                    return
                rng = random.Random(rng_dev.randrange(1 << 30))
                sx = sy = sxx = sxy = se = see = 0.0
                for _ in range(total):
                    x = rng.gauss(mu, sigma)
                    _, y, e = tdc.quantize(x)
                    sx += x; sy += y; sxx += x * x; sxy += x * y
                    se += e; see += e * e
                mx, my = sx / total, sy / total
                varx = sxx / total - mx * mx
                cov = sxy / total - mx * my
                r.emit({"block": "B", "rep": rep, "shape": shape, "peak_lsb": peak,
                        "sigma_dnl": sd, "sigma_in_lsb": sigma, "mu_lsb": mu,
                        "n": total, "eff_gain": cov / varx if varx else 0.0,
                        "err_var_lsb2": see / total - (se / total) ** 2,
                        "err_mean_lsb": se / total, "out_mean_lsb": my})


# ------------------------------------------------------------------ block C
def sawtooth_metrics(tdc, alpha, n, phase0):
    errs = []
    span = tdc.n_codes - 1
    for i in range(n):
        frac = (alpha * i + phase0) % 1.0
        x = (frac - 0.5) * span
        _, _, e = tdc.quantize(x)
        errs.append(e)
    mean, var = err_stats(errs)
    bin_k, amp, frac_pow = largest_tone(errs)
    return mean, var, bin_k, amp, frac_pow


def block_c(r, rep):
    # (dt_res_ps, f_out) -> n_codes spanning one DCO period
    cfgs = [(10.0, 3.6e9), (5.0, 3.6e9), (2.0, 3.6e9), (1.0, 3.6e9),
            (0.5, 3.6e9), (1.0, 2.4e9), (1.0, 5.0e9)]
    peaks = (0.1, 0.25, 0.5, 1.0, 2.0)
    alpha_bins = (1, 64, 257, 2048)          # alpha = bin/16384, coherent
    n_fft = 16384 if r.scale >= 0.5 else 4096
    rng = random.Random(9000 + rep)
    for dt, f_out in cfgs:
        n_codes = n_codes_for(dt, f_out)
        variants = [("ideal", 0.0)] + [(s, p) for s in ("bow", "sine", "cubic")
                                       for p in peaks]
        for shape, peak in variants:
            tdc = TDC(dt, n_codes, inl_profile(n_codes, shape, peak))
            for ab in alpha_bins:
                if not r.time_left():
                    return
                alpha = ab / n_fft
                phase0 = rng.random()
                mean, var, bin_k, amp, frac_pow = sawtooth_metrics(
                    tdc, alpha, n_fft, phase0)
                r.emit({"block": "C", "rep": rep, "dt_ps": dt, "f_out_ghz": f_out / 1e9,
                        "n_codes": n_codes, "shape": shape, "peak_lsb": peak,
                        "alpha": alpha, "spur_offset_khz": alpha * F_REF / 1e3,
                        "phase0": phase0, "err_rms_lsb": math.sqrt(var),
                        "tone_bin": bin_k, "tone_amp_lsb": amp,
                        "tone_amp_ps": amp * dt,
                        "spur_dbc": spur_dbc_from_time_error(amp * dt, f_out),
                        "tone_power_frac": frac_pow})


# ------------------------------------------------------------------ block D
def block_d(r, rep):
    seeds = max(4, int(60 * r.scale)) if r.scale < 1 else 60
    for sigma_dnl in (0.05, 0.1, 0.2, 0.3, 0.5):
        for dt in (10.0, 5.0, 2.0, 1.0, 0.5):
            n_codes = n_codes_for(dt, F_OUT)
            for s in range(seeds):
                if not r.time_left():
                    return
                rng = random.Random((rep * 100000 + int(sigma_dnl * 100) * 1000
                                     + int(dt * 10) * 100 + s))
                tdc = TDC(dt, n_codes,
                          inl_profile(n_codes, "random", 0.0, sigma_dnl, rng))
                # sawtooth spur, alpha=257/4096 coherent
                _, var, _, amp, frac_pow = sawtooth_metrics(
                    tdc, 257 / 4096, 4096, rng.random())
                # white-input error variance
                nw = r.n(4096)
                errs = [tdc.quantize(rng.uniform(-0.45 * n_codes, 0.45 * n_codes))[2]
                        for _ in range(nw)]
                _, wvar = err_stats(errs)
                r.emit({"block": "D", "rep": rep, "sigma_dnl": sigma_dnl,
                        "dt_ps": dt, "n_codes": n_codes, "seed_idx": s,
                        "err_rms_lsb": math.sqrt(var), "tone_amp_ps": amp * dt,
                        "spur_dbc": spur_dbc_from_time_error(amp * dt, F_OUT),
                        "tone_power_frac": frac_pow, "white_err_var_lsb2": wvar,
                        **tdc.inl_stats()})


# ------------------------------------------------------------------ block E
def block_e(r, rep):
    n_codes, n_fft, bin_k = 278, 16384, 257
    variants = [("ideal", 0.0)] + [(s, p) for s in ("bow", "sine", "cubic")
                                   for p in (0.1, 0.25, 0.5, 1.0, 2.0)]
    for shape, peak in variants:
        tdc = TDC(1.0, n_codes, inl_profile(n_codes, shape, peak))
        for amp_in in (10.0, 100.0):
            if not r.time_left():
                return
            outs = []
            for i in range(n_fft):
                x = amp_in * math.sin(2 * math.pi * bin_k * i / n_fft)
                outs.append(tdc.quantize(x)[1])
            from tdc_model import fft
            mean = sum(outs) / n_fft
            spec = fft([complex(v - mean, 0.0) for v in outs])
            fund = abs(spec[bin_k])
            harm_pow = sum(abs(spec[(h * bin_k) % n_fft]) ** 2 for h in range(2, 11))
            noise_pow = sum(abs(spec[k]) ** 2 for k in range(1, n_fft // 2)) - fund ** 2
            r.emit({"block": "E", "rep": rep, "shape": shape, "peak_lsb": peak,
                    "amp_in_lsb": amp_in,
                    "thd_db": 10 * math.log10(harm_pow / fund ** 2) if fund else 0.0,
                    "sinad_db": 10 * math.log10(fund ** 2 / noise_pow) if noise_pow > 0 else 0.0,
                    "fund_gain": 2 * fund / n_fft / amp_in})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="tdc_sweep.jsonl")
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--deadline-seconds", type=float, default=0)
    ap.add_argument("--blocks", default="ABCDE")
    args = ap.parse_args()
    r = Runner(args.out, args.scale, args.deadline_seconds)
    blocks = {"A": block_a, "B": block_b, "C": block_c, "D": block_d, "E": block_e}
    for rep in range(args.repeat):
        for name in args.blocks:
            if not r.time_left():
                print("deadline reached at rep %d block %s, rows=%d" % (rep, name, r.rows),
                      flush=True)
                return
            t = time.time()
            blocks[name](r, rep)
            print("rep %d block %s done rows=%d block_s=%.1f total_s=%.1f"
                  % (rep, name, r.rows, time.time() - t, time.time() - r.t0), flush=True)
    print("ALL DONE rows=%d total_s=%.1f" % (r.rows, time.time() - r.t0), flush=True)


if __name__ == "__main__":
    main()
