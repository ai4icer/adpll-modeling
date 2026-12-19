#!/usr/bin/env python3
"""Day 9 integration / optimization sweep for the ADPLL model.

Day 8 proved the whole UI parameter space computes sanely. Day 9 asks
the design question: which parameter combinations are actually good,
how robust are they to PVT-ish perturbations, and what do the paper
anchors (Day 1) look like through this model?

Blocks
  A opt-grid    ref x dco x dt x zero_ratio x delay x fc (f0=3.6 GHz)
                -> jitter + PM; best point per (ref,dco,dt) and the
                jitter cost of PM>=45/60 deg constraints
  B robustness  Monte Carlo around candidate design points: gain error,
                extra delay, DCO PN shift, ref shift, dt scale.
                fc is NOT re-optimized per sample (fixed coefficients,
                as in silicon after one calibration).
  C spur-safe   alpha x beta x fc analytic spur map + beta budget for
                -60/-70 dBc across alpha (Day 6 model)
  D lock-mc     candidate (fc_track, fc_acq) pairs under random df0 /
                gain / delay / clip; lock rate + settle percentiles
  E anchors     Day 5/6/7 headline numbers re-checked (regression)

Outputs CSVs + day9_sweep_summary.json in --out dir.
Pure stdlib + numpy (numpy only via dsm_spur_model import).
Run: python3 src/sweep_day9.py --out data/day9
"""
import argparse
import csv
import json
import math
import os
import random
import sys
import time
from dataclasses import replace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from noise_model import NoiseConfig, jitter
from loop_model import metrics
from dsm_spur_model import spur_dbc, beta_for_spur
from transient_model import simulate, lock_metrics

F0 = 3.6e9


def logspace(lo, hi, n):
    return [10 ** (math.log10(lo) + (math.log10(hi) - math.log10(lo))
                   * i / (n - 1)) for i in range(n)]


def pct(sorted_vals, q):
    if not sorted_vals:
        return None
    i = min(len(sorted_vals) - 1, int(q * len(sorted_vals)))
    return sorted_vals[i]


def pm_of(cfg):
    kp, ki, g, _step = cfg.loop_coeffs()
    m = metrics(kp, ki, g, cfg.delay, n_grid=1500)
    return m["pm_deg"], m["peak_db"]


# ------------------------------------------------------------------ A
def block_a(out, quick=False):
    fcs = logspace(50e3, 2e6, 13 if quick else 61)
    rows = []
    for ref in ("premium", "good", "cheap"):
        for dco in ("lc", "ring"):
            for dt in (0.5, 1.0, 2.0):
                for zr in (2.0, 3.0, 4.0, 6.0, 8.0):
                    for delay in (1, 2):
                        for fc in fcs:
                            cfg = NoiseConfig(f0=F0, fc=fc, zero_ratio=zr,
                                              delay=delay, dt_ps=dt,
                                              dco=dco, ref=ref)
                            r = jitter(cfg, n_grid=900, bands=False)
                            pm, peak = pm_of(cfg)
                            rows.append([ref, dco, dt, zr, delay,
                                         fc / 1e3, r["total_fs"],
                                         r["ref_fs"], r["tdc_fs"],
                                         r["dco_fs"], r["quant_fs"],
                                         pm, peak])
    with open(os.path.join(out, "day9_a_opt_grid.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ref", "dco", "dt_ps", "zero_ratio", "delay",
                    "fc_khz", "total_fs", "ref_fs", "tdc_fs", "dco_fs",
                    "quant_fs", "pm_deg", "peak_db"])
        w.writerows(rows)

    def best(sub):
        return min(sub, key=lambda r: r[6]) if sub else None

    def fmt(r):
        if r is None:
            return None
        return {"zero_ratio": r[3], "delay": r[4], "fc_khz": r[5],
                "total_fs": r[6], "pm_deg": r[11], "peak_db": r[12]}

    summary = {}
    for ref in ("premium", "good", "cheap"):
        for dco in ("lc", "ring"):
            for dt in (0.5, 1.0, 2.0):
                sub = [r for r in rows
                       if r[0] == ref and r[1] == dco and r[2] == dt]
                key = f"{ref}/{dco}/dt{dt}"
                summary[key] = {
                    "unconstrained": fmt(best(sub)),
                    "pm_ge_45": fmt(best([r for r in sub
                                          if r[11] is not None
                                          and r[11] >= 45])),
                    "pm_ge_60": fmt(best([r for r in sub
                                          if r[11] is not None
                                          and r[11] >= 60])),
                    "delay1_only": fmt(best([r for r in sub
                                             if r[4] == 1])),
                }
    return {"rows": len(rows), "best": summary}, rows


# ------------------------------------------------------------------ B
CANDIDATES = [
    # name, cfg kwargs -- nominal design points to stress
    ("default_good_lc_fc600k", dict(ref="good", dco="lc", dt_ps=1.0,
                                    fc=600e3, zero_ratio=4.0, delay=1)),
    ("good_lc_fc556k", dict(ref="good", dco="lc", dt_ps=1.0,
                            fc=556e3, zero_ratio=4.0, delay=1)),
    ("premium_lc_dt0.5", dict(ref="premium", dco="lc", dt_ps=0.5,
                              fc=650e3, zero_ratio=4.0, delay=1)),
    ("premium_lc_dt1", dict(ref="premium", dco="lc", dt_ps=1.0,
                            fc=600e3, zero_ratio=4.0, delay=1)),
    ("cheap_lc_dt1", dict(ref="cheap", dco="lc", dt_ps=1.0,
                          fc=330e3, zero_ratio=4.0, delay=1)),
    ("good_ring_dt1_fc2M", dict(ref="good", dco="ring", dt_ps=1.0,
                                fc=2e6, zero_ratio=4.0, delay=1)),
    ("good_ring_dt1_fc1.2M", dict(ref="good", dco="ring", dt_ps=1.0,
                                  fc=1.2e6, zero_ratio=4.0, delay=1)),
    ("good_lc_dt2", dict(ref="good", dco="lc", dt_ps=2.0,
                         fc=380e3, zero_ratio=4.0, delay=1)),
]


def block_b(out, quick=False):
    n_mc = 60 if quick else 2000
    rng = random.Random(20261218)
    rows, summary = [], {}
    for name, kw in CANDIDATES:
        base = NoiseConfig(f0=F0, **kw)
        nominal = jitter(base, n_grid=1500, bands=False)["total_fs"]
        totals, pms = [], []
        for i in range(n_mc):
            cfg = replace(
                base,
                gain_err=10 ** rng.gauss(0, 0.15),       # ~0.71-1.41x 1sig
                delay=base.delay + (1 if rng.random() < 0.25 else 0),
                dco_pn_shift_db=rng.gauss(0, 1.5),
                dco_corner_scale=10 ** rng.gauss(0, 0.15),
                ref_shift_db=rng.gauss(0, 1.5),
                dt_ps=base.dt_ps * 10 ** rng.gauss(0, 0.06),
            )
            r = jitter(cfg, n_grid=900, bands=False)
            pm, _peak = pm_of(cfg)
            totals.append(r["total_fs"])
            pms.append(pm if pm is not None else -999.0)
            rows.append([name, i, cfg.gain_err, cfg.delay,
                         cfg.dco_pn_shift_db, cfg.ref_shift_db,
                         cfg.dt_ps, r["total_fs"], pm])
        totals.sort()
        pms_sorted = sorted(pms)
        summary[name] = {
            "nominal_fs": nominal,
            "mc_p50_fs": pct(totals, 0.50),
            "mc_p95_fs": pct(totals, 0.95),
            "mc_p99_fs": pct(totals, 0.99),
            "mc_max_fs": totals[-1],
            "pm_p05_deg": pct(pms_sorted, 0.05),
            "pm_min_deg": pms_sorted[0],
            "frac_pm_lt_30": sum(1 for p in pms if p < 30) / len(pms),
            "frac_pm_lt_45": sum(1 for p in pms if p < 45) / len(pms),
        }
    with open(os.path.join(out, "day9_b_robustness_mc.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["candidate", "i", "gain_err", "delay",
                    "dco_pn_shift_db", "ref_shift_db", "dt_ps",
                    "total_fs", "pm_deg"])
        w.writerows(rows)
    return {"trials_per_candidate": n_mc, "candidates": summary}


# ------------------------------------------------------------------ C
def block_c(out, quick=False):
    rows = []
    for fc in (300e3, 600e3, 1e6):
        for alpha in logspace(1e-4, 0.5, 25 if quick else 100):
            for beta in (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003):
                off, dbc = spur_dbc(alpha, beta, fc=fc, f0=F0)[0]
                rows.append([fc / 1e3, alpha, beta * 100, off / 1e3, dbc])
    with open(os.path.join(out, "day9_c_spur_map.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fc_khz", "alpha", "beta_pct", "offset_khz",
                    "spur_dbc"])
        w.writerows(rows)
    budget = {}
    for alpha in (0.0005, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25):
        budget[f"alpha={alpha}"] = {
            "beta_pct_for_-60dbc":
                beta_for_spur(-60.0, alpha, fc=600e3, f0=F0) * 100,
            "beta_pct_for_-70dbc":
                beta_for_spur(-70.0, alpha, fc=600e3, f0=F0) * 100,
            "spur_dbc_beta1pct":
                spur_dbc(alpha, 0.01, fc=600e3, f0=F0)[0][1],
            "spur_dbc_beta0.1pct":
                spur_dbc(alpha, 0.001, fc=600e3, f0=F0)[0][1],
        }
    return {"rows": len(rows), "beta_budget_fc600k": budget}


# ------------------------------------------------------------------ D
LOCK_COMBOS = [
    # (fc_track_khz, fc_acq_khz or None=fixed)
    (600, 1500), (600, 2000), (600, None),
    (400, 1500), (900, 1500), (556, 1500),
]


def block_d(out, quick=False):
    n_mc = 200 if quick else 12000
    rng = random.Random(20261219)
    rows, summary = [], {}
    for fc_tr_k, fc_acq_k in LOCK_COMBOS:
        settles, locked = [], 0
        for i in range(n_mc):
            df0 = 10 ** rng.uniform(math.log10(0.1e6),
                                    math.log10(50e6))
            if rng.random() < 0.5:
                df0 = -df0
            gain = 10 ** rng.uniform(math.log10(0.5), math.log10(2.0))
            delay = 1 if rng.random() < 0.75 else 2
            clip = rng.uniform(100, 500)
            res = simulate(n=2400, f0=F0, fc=fc_tr_k * 1e3, delay=delay,
                           df0_hz=df0, tdc_mode="clip", clip_ps=clip,
                           tdc_lsb_ps=1.0, dsm1=True,
                           fc_acq=(fc_acq_k * 1e3 if fc_acq_k else None),
                           switch_ps=10.0,
                           anti_windup="conditional", gain_err=gain)
            m = lock_metrics(res)
            t = m.get("settle_e10ps_us")
            ok = bool(m.get("locked")) and t is not None
            locked += 1 if ok else 0
            if ok:
                settles.append(t)
            rows.append([fc_tr_k, fc_acq_k or fc_tr_k, i, df0 / 1e6,
                         gain, delay, clip, ok, t])
        settles.sort()
        key = f"track{fc_tr_k}k_acq{fc_acq_k or fc_tr_k}k"
        summary[key] = {
            "n": n_mc, "lock_rate": locked / n_mc,
            "settle_e10_us_p50": pct(settles, 0.50),
            "settle_e10_us_p95": pct(settles, 0.95),
            "settle_e10_us_p99": pct(settles, 0.99),
        }
    with open(os.path.join(out, "day9_d_lock_mc.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fc_track_khz", "fc_acq_khz", "i", "df0_mhz",
                    "gain_err", "delay", "clip_ps", "locked",
                    "settle_e10_us"])
        w.writerows(rows)
    return {"trials_per_combo": n_mc, "combos": summary}


# ------------------------------------------------------------------ E
def block_e():
    cfg = NoiseConfig(f0=F0, fc=556e3, ref="good", dco="lc", dt_ps=1.0)
    j = jitter(cfg, n_grid=4000, bands=False)["total_fs"]
    off, dbc = spur_dbc(0.001, 0.01, f0=F0)[0]  # fc=556k Day-6 anchor
    res = simulate(n=2400, f0=F0, fc=600e3, df0_hz=10e6,
                   tdc_mode="clip", clip_ps=250.0, tdc_lsb_ps=1.0,
                   dsm1=True, fc_acq=1.5e6, switch_ps=10.0,
                   anti_windup="conditional")
    m = lock_metrics(res)
    return {"day5_total_fs_fc556k_good": j,
            "day6_spur_dbc_alpha0.001_beta1pct": dbc,
            "day6_spur_offset_khz": off / 1e3,
            "day7_gear_settle_e10_us": m.get("settle_e10ps_us"),
            "day7_gear_locked": bool(m.get("locked"))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="day9")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    summary = {}
    for name, fn in (("A_opt_grid", block_a), ("B_robustness", block_b),
                     ("C_spur", block_c), ("D_lock_mc", block_d)):
        t0 = time.time()
        print(f"[{name}] start", flush=True)
        result = fn(args.out, quick=args.quick)
        if isinstance(result, tuple):
            result = result[0]
        result["seconds"] = round(time.time() - t0, 1)
        summary[name] = result
        print(f"[{name}] done {result['seconds']}s", flush=True)
        with open(os.path.join(args.out, "day9_sweep_summary.json"),
                  "w") as fh:
            json.dump(summary, fh, indent=1)
    t0 = time.time()
    summary["E_anchors"] = block_e()
    summary["E_anchors"]["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(args.out, "day9_sweep_summary.json"),
              "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary["E_anchors"], indent=1))
    print("ALL DONE")


if __name__ == "__main__":
    main()
