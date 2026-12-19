"""Day 7 sweep: vectorized lock/transient Monte Carlo + grids.

Same recurrence as transient_model.simulate (L(z) delay convention),
batched over trials with numpy.  Emits JSONL rows per block; each row
is one grid cell / MC batch summary (percentiles, fail rate), not one
trial, except deterministic grids where one row = one condition.

Blocks:
 A linear validation: fc x zr x delay, phase/freq step, pole theory
 B capture: df0 x fc x TDC mode (wrap25ns/wrap500/clip50/100/250/none)
 C hop + feed-forward accuracy
 D gear shifting: fc_acq x switch threshold x df0
 E Monte Carlo PVT: gain/delay/dt/df0/e0, gear on/off, preset tiers
 F saturation + anti-windup
 G TDC range vs required preset (lock<10us boundary)
 H steady residual limit cycle: dt x DSM x fc (+ noise-on check)
"""
import json
import math
import sys
import time

import os

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from loop_model import design_pi, plant_gain_ps, step_at, metrics
from transient_model import pole_settle_us, T_REF_PS, F_REF

F0 = 3.6e9
STEP = step_at(F0)
G_NOM = plant_gain_ps(STEP, F0)


def coeffs(fc, zr=4.0):
    return design_pi(fc, G_NOM, zr)


def batch(n, df0, e0, kp, ki, kp_tr=None, ki_tr=None, switch_ps=20.0,
          switch_hold=8, delay=1, gain_err=1.0, mode="clip", clip=250.0,
          wrap=T_REF_PS, lsb=1.0, dco_quant=True, dsm1=False,
          u_min=None, u_max=None, anti_windup=None, u_ff=0.0,
          sigma_w=0.0, rng=None, f0=F0, step=STEP, early_stop=False):
    """Vectorized transient.  Scalars broadcast; arrays = per-trial.

    Returns dict of per-trial metric arrays.  Frequency settle uses
    40-sample (1 us) block-averaged df, phase settle last-exit.
    """
    df0 = np.broadcast_arrays(np.asarray(df0, float),
                              np.asarray(e0, float))[0].copy()
    e = np.broadcast_to(np.asarray(e0, float), df0.shape).copy()
    m = df0.size
    df0 = df0.ravel(); e = e.ravel()
    def arr(x):
        return np.broadcast_to(np.asarray(x, float), (m,)).copy()
    kp = arr(kp); ki = arr(ki)
    kp_tr = arr(kp_tr) if kp_tr is not None else kp.copy()
    ki_tr = arr(ki_tr) if ki_tr is not None else ki.copy()
    gain = arr(gain_err); clip_a = arr(clip); lsb_a = arr(lsb)
    switch_a = arr(switch_ps)
    if u_max is not None:
        u_min = arr(u_min); u_max = arr(u_max)
    g = plant_gain_ps(step, f0) * gain
    drift0 = df0 / f0 * T_REF_PS
    integ = arr(u_ff)
    pipe = [arr(u_ff) for _ in range(max(delay, 0))]
    geared = np.any(kp_tr != kp) or np.any(ki_tr != ki)
    hold = np.zeros(m, int); switched = np.full(m, -1)
    dsm_acc = np.zeros(m)
    last_e = {100.0: np.full(m, -1), 10.0: np.full(m, -1),
              1.0: np.full(m, -1)}
    last_df = {1e5: np.full(m, -1), 1e4: np.full(m, -1),
               1e3: np.full(m, -1)}
    peak_meas = np.zeros(m); slips = np.zeros(m, int)
    prev_idx = np.floor((e + 0.5 * wrap) / wrap)
    df_block = np.zeros(m); blk = 40
    resid_ss = np.zeros(m); resid_cnt = 0; resid_peak = np.zeros(m)
    tail_start = 3 * n // 4
    for i in range(n):
        if mode == "wrap":
            e_meas = (e + 0.5 * wrap) % wrap - 0.5 * wrap
            idx = np.floor((e + 0.5 * wrap) / wrap)
            slips += np.abs(idx - prev_idx).astype(int)
            prev_idx = idx
        elif mode == "clip":
            e_meas = np.clip(e, -clip_a, clip_a)
        else:
            e_meas = e.copy()
        peak_meas = np.maximum(peak_meas, np.abs(e_meas))
        e_q = np.round(e_meas / lsb_a) * lsb_a if lsb is not None else e_meas
        if geared:
            active = switched < 0
            ok = active & (np.abs(e_meas) < switch_a)
            hold = np.where(ok, hold + 1, 0)
            fire = ok & (hold >= switch_hold)
            if np.any(fire):
                kp = np.where(fire, kp_tr, kp)
                ki = np.where(fire, ki_tr, ki)
                switched = np.where(fire, i, switched)
        u_raw = kp * e_q + integ + ki * e_q
        if anti_windup == "conditional" and u_max is not None:
            clamped = (u_raw > u_max) | (u_raw < u_min)
            pushing = ((u_raw > u_max) & (e_q > 0)) | \
                      ((u_raw < u_min) & (e_q < 0))
            integ = integ + np.where(clamped & pushing, 0.0, ki * e_q)
        else:
            integ = integ + ki * e_q
            if anti_windup == "clamp_i" and u_max is not None:
                integ = np.clip(integ, u_min, u_max)
        u = kp * e_q + integ
        if u_max is not None:
            u = np.clip(u, u_min, u_max)
        if dsm1:
            dsm_acc = dsm_acc + u
            u_q = np.floor(dsm_acc + 0.5)
            dsm_acc = dsm_acc - u_q
        elif dco_quant:
            u_q = np.round(u)
        else:
            u_q = u
        if delay > 0:
            u_app = pipe.pop(0); pipe.append(u_q)
        else:
            u_app = u_q
        df_err = df0 - u_app * step * gain
        df_block += df_err
        if (i + 1) % blk == 0:
            avg = np.abs(df_block / blk)
            for band in last_df:
                last_df[band] = np.where(avg > band, i, last_df[band])
            df_block[:] = 0.0
        ae = np.abs(e)
        for band in last_e:
            last_e[band] = np.where(ae > band, i, last_e[band])
        if i >= tail_start:
            resid_ss += e * e; resid_cnt += 1
            resid_peak = np.maximum(resid_peak, ae)
        w = rng.normal(0.0, sigma_w, m) if sigma_w else 0.0
        e = e + drift0 - g * u_app + w
        if early_stop and i >= 3000 and i % 500 == 0:
            if np.all(last_e[10.0] < i - 1000) and \
                    np.all(last_df[1e4] < i - 1000):
                n = i + 1
                break
    def settle_us(last):
        # last exit index -> settle time; -1 = never out (0), n-1-ish =
        # still out at horizon (inf)
        return np.where(last < 0, 0.0,
                        np.where(last >= n - blk, np.inf,
                                 (last + 1) / F_REF * 1e6))
    out = {"slips": slips, "switched_at": switched,
           "peak_meas_ps": peak_meas,
           "resid_rms_fs": np.sqrt(resid_ss / max(resid_cnt, 1)) * 1000,
           "resid_peak_ps": resid_peak, "final_e_ps": e}
    for band, last in last_e.items():
        out[f"settle_e{band:g}ps_us"] = settle_us(last)
    for band, last in last_df.items():
        out[f"settle_df{band:g}hz_us"] = settle_us(last)
    out["locked"] = np.isfinite(out["settle_e10ps_us"]) & \
        np.isfinite(out["settle_df10000hz_us"])
    out["freq_locked"] = np.isfinite(out["settle_df10000hz_us"])
    return out


def emit(fh, row):
    fh.write(json.dumps(row) + "\n"); fh.flush()


def clean(x):
    return None if x is None or (isinstance(x, float)
                                 and not math.isfinite(x)) else x


def block_a(fh):
    rows = 0
    conds = [(fc, zr, d) for fc in (50e3, 100e3, 200e3, 300e3, 450e3,
             600e3, 800e3, 1e6, 1.5e6, 2e6) for zr in (2.0, 3.0, 4.0, 6.0)
             for d in (0, 1, 2, 3)]
    for delay in (0, 1, 2, 3):
        cs = [c for c in conds if c[2] == delay]
        kps = np.array([coeffs(fc, zr)[0] for fc, zr, _ in cs])
        kis = np.array([coeffs(fc, zr)[1] for fc, zr, _ in cs])
        r = batch(12000, np.zeros(len(cs)), 100.0, kps, kis, delay=delay,
                  mode="none", lsb=None, dco_quant=False)
        rf = batch(12000, np.full(len(cs), 1e6), 0.0, kps, kis,
                   delay=delay, mode="none", lsb=None, dco_quant=False)
        for j, (fc, zr, d) in enumerate(cs):
            pole_us, pmax = pole_settle_us(fc, zero_ratio=zr, delay=d)
            m = metrics(kps[j], kis[j], G_NOM, d, n_grid=4000)
            emit(fh, {"block": "A_linear", "fc_khz": fc / 1e3, "zr": zr,
                      "delay": d, "kp": float(kps[j]), "ki": float(kis[j]),
                      "pm_deg": m["pm_deg"], "pmax": pmax,
                      "pole_settle1pct_us": pole_us,
                      "sim_settle_e1ps_us": clean(float(r["settle_e1ps_us"][j])),
                      "sim_settle_e10ps_us": clean(float(r["settle_e10ps_us"][j])),
                      "freqstep_peak_meas_ps": float(rf["peak_meas_ps"][j]),
                      "freqstep_settle_e10ps_us":
                          clean(float(rf["settle_e10ps_us"][j])),
                      "freqstep_settle_df10k_us":
                          clean(float(rf["settle_df10000hz_us"][j]))})
            rows += 1
    return rows


def block_b(fh):
    rows = 0
    df0s = np.concatenate([[0], np.logspace(4, 8.3, 60)])
    df0s = np.concatenate([-df0s[:0:-1], df0s])
    modes = [("wrap25ns", dict(mode="wrap")),
             ("wrap500ps", dict(mode="wrap", wrap=500.0)),
             ("clip50", dict(mode="clip", clip=50.0)),
             ("clip100", dict(mode="clip", clip=100.0)),
             ("clip250", dict(mode="clip", clip=250.0)),
             ("clip1000", dict(mode="clip", clip=1000.0)),
             ("none", dict(mode="none"))]
    for fc in (100e3, 300e3, 600e3, 1e6, 2e6):
        kp, ki = coeffs(fc)
        for name, kw in modes:
            for e0 in (0.0, 1000.0, -5000.0):
                r = batch(20000, df0s, e0, kp, ki, **kw)
                for j, df0 in enumerate(df0s):
                    emit(fh, {"block": "B_capture", "fc_khz": fc / 1e3,
                              "tdc": name, "e0_ps": e0, "df0_hz": float(df0),
                              "locked": bool(r["locked"][j]),
                              "freq_locked": bool(r["freq_locked"][j]),
                              "settle_e10ps_us":
                                  clean(float(r["settle_e10ps_us"][j])),
                              "settle_df10k_us":
                                  clean(float(r["settle_df10000hz_us"][j])),
                              "slips": int(r["slips"][j]),
                              "peak_meas_ps": float(r["peak_meas_ps"][j])})
                    rows += 1
    return rows


def block_c(fh):
    rows = 0
    hops = (0.2e6, 1e6, 2e6, 5e6, 10e6, 25e6, 50e6, 100e6, 250e6,
            500e6, 1e9)
    errs = (1.0, 0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0)
    conds = [(h, e) for h in hops for e in errs]
    df0s = np.array([h for h, _ in conds])
    u_ffs = np.array([h * (1 - e) / STEP for h, e in conds])
    for fc in (300e3, 600e3, 1e6, 2e6):
        kp, ki = coeffs(fc)
        for clip in (100.0, 250.0):
            r = batch(20000, df0s, 0.0, kp, ki, mode="clip", clip=clip,
                      u_ff=u_ffs)
            for j, (hop, err) in enumerate(conds):
                emit(fh, {"block": "C_hop", "fc_khz": fc / 1e3,
                          "hop_hz": hop, "ff_err": err, "clip_ps": clip,
                          "resid_df0_hz": hop * err,
                          "locked": bool(r["locked"][j]),
                          "settle_e10ps_us": clean(float(r["settle_e10ps_us"][j])),
                          "settle_e100ps_us": clean(float(r["settle_e100ps_us"][j])),
                          "settle_df10k_us": clean(float(r["settle_df10000hz_us"][j])),
                          "settle_df100k_us": clean(float(r["settle_df100000hz_us"][j])),
                          "peak_meas_ps": float(r["peak_meas_ps"][j])})
                rows += 1
    return rows


def block_d(fh):
    rows = 0
    kp_tr, ki_tr = coeffs(600e3)
    df0s = np.array([0.5e6, 1e6, 2e6, 5e6, 10e6, 20e6, 50e6])
    thrs = (3.0, 5.0, 10.0, 20.0, 50.0, 100.0)
    conds = [(d, t) for d in df0s for t in thrs]
    for fc_acq in (600e3, 1e6, 1.5e6, 2e6, 3e6, 4e6):
        kp, ki = coeffs(fc_acq)
        for clip in (100.0, 250.0):
            r = batch(20000, np.array([c[0] for c in conds]), 0.0, kp, ki,
                      kp_tr, ki_tr,
                      switch_ps=np.array([c[1] for c in conds]),
                      mode="clip", clip=clip)
            for j, (df0, thr) in enumerate(conds):
                emit(fh, {"block": "D_gear", "fc_acq_khz": fc_acq / 1e3,
                          "switch_ps": thr, "clip_ps": clip,
                          "df0_hz": float(df0),
                          "locked": bool(r["locked"][j]),
                          "settle_e10ps_us": clean(float(r["settle_e10ps_us"][j])),
                          "settle_df10k_us": clean(float(r["settle_df10000hz_us"][j])),
                          "switched_us": float(r["switched_at"][j]) / 40.0
                          if r["switched_at"][j] >= 0 else None})
                rows += 1
    return rows


def mc_summary(r, **extra):
    lock_t = np.maximum(r["settle_e10ps_us"],
                        r["settle_df10000hz_us"])
    fin = np.isfinite(lock_t)
    row = {"n": int(lock_t.size), "locked_frac": float(np.mean(fin)),
           "freq_locked_frac": float(np.mean(r["freq_locked"]))}
    if np.any(fin):
        q = np.percentile(lock_t[fin], [50, 90, 95, 99, 100])
        row.update({"lock_us_p50": q[0], "lock_us_p90": q[1],
                    "lock_us_p95": q[2], "lock_us_p99": q[3],
                    "lock_us_max": q[4],
                    "lock_us_mean": float(np.mean(lock_t[fin]))})
    row.update(extra)
    return row


def block_e(fh, rounds=None, per=20000):
    import os
    rounds = rounds or int(os.environ.get("E_ROUNDS", "6"))
    offset = int(os.environ.get("E_OFFSET", "0"))
    """PVT MC.  Preset tiers: residual df0 sigma; gear on/off."""
    rows = 0
    kp600, ki600 = coeffs(600e3)
    kp2m, ki2m = coeffs(2e6)
    for rnd in range(offset, offset + rounds):
        rng = np.random.default_rng(7000 + rnd)
        for preset_sigma in (0.3e6, 1e6, 3e6, 10e6):
            for gear in (False, True):
                for clip in (100.0, 250.0):
                    gain = np.exp(rng.normal(0, 0.25, per))   # KDCO PVT
                    df0 = rng.normal(0, preset_sigma, per)
                    e0 = rng.uniform(-clip, clip, per)
                    lsb = rng.choice([0.5, 1.0, 2.0], per)
                    delay = int(rng.integers(1, 4))
                    kp, ki = (kp2m, ki2m) if gear else (kp600, ki600)
                    r = batch(8000, df0, e0, kp, ki, kp600, ki600,
                              switch_ps=10.0, delay=delay, gain_err=gain,
                              mode="clip", clip=clip, lsb=lsb, early_stop=True)
                    emit(fh, mc_summary(
                        r, block="E_mc", round=rnd,
                        preset_sigma_hz=preset_sigma, gear=gear,
                        clip_ps=clip, delay=delay))
                    rows += 1
    return rows


def block_f(fh):
    rows = 0
    kp, ki = coeffs(600e3)
    conds = [(u, d) for u in (5, 10, 20, 40, 80)
             for d in (5e6, 10e6, 15e6, 20e6, 30e6, 50e6, 80e6)]
    umaxs = np.array([u * 1e6 / STEP for u, _ in conds])
    for aw in (None, "conditional", "clamp_i"):
        r = batch(40000, np.array([d for _, d in conds]), 0.0, kp, ki,
                  mode="clip", clip=250.0, u_min=-umaxs, u_max=umaxs,
                  anti_windup=aw)
        for j, (umax_mhz, df0) in enumerate(conds):
            emit(fh, {"block": "F_sat", "umax_mhz": umax_mhz,
                      "df0_hz": df0, "anti_windup": aw,
                      "locked": bool(r["locked"][j]),
                      "settle_e10ps_us": clean(float(r["settle_e10ps_us"][j])),
                      "settle_df10k_us": clean(float(r["settle_df10000hz_us"][j]))})
            rows += 1
    return rows


def block_g(fh):
    """Fine preset boundary: bisection-free dense df0 scan, lock<10us."""
    rows = 0
    df0s = np.linspace(0.1e6, 60e6, 240)
    for fc in (300e3, 600e3, 1e6, 2e6):
        kp, ki = coeffs(fc)
        for clip in (25.0, 50.0, 100.0, 250.0, 500.0, 1000.0):
            for gear in (False, True):
                kpa, kia = coeffs(2e6) if gear else (kp, ki)
                r = batch(20000, df0s, 0.0, kpa, kia, kp, ki,
                          switch_ps=10.0, mode="clip", clip=clip)
                lock_t = np.maximum(r["settle_e10ps_us"],
                                    r["settle_df10000hz_us"])
                for budget in (5.0, 10.0, 20.0, 50.0):
                    ok = df0s[lock_t <= budget]
                    emit(fh, {"block": "G_preset", "fc_khz": fc / 1e3,
                              "clip_ps": clip, "gear": gear,
                              "budget_us": budget,
                              "max_df0_hz": float(ok.max()) if ok.size
                              else None})
                    rows += 1
    return rows


def block_h(fh):
    rows = 0
    rng = np.random.default_rng(99)
    conds = [(lsb, df0) for lsb in (0.5, 1.0, 2.0, 5.0)
             for df0 in (123456.0, 1e6, 3333333.0)]
    for fc in (300e3, 600e3, 1e6):
        kp, ki = coeffs(fc)
        for dsm in (False, True):
            r = batch(80000, np.array([c[1] for c in conds]), 0.0, kp, ki,
                      mode="clip", clip=250.0,
                      lsb=np.array([c[0] for c in conds]), dsm1=dsm)
            for j, (lsb, df0) in enumerate(conds):
                emit(fh, {"block": "H_resid", "fc_khz": fc / 1e3,
                          "lsb_ps": lsb, "dsm1": dsm, "df0_hz": df0,
                          "resid_rms_fs": float(r["resid_rms_fs"][j]),
                          "resid_peak_ps": float(r["resid_peak_ps"][j])})
                rows += 1
    from dco_model import DCOParams
    p = DCOParams(f0=F0)
    k_white = 10 ** (p.pn_1mhz_db / 10) / (1 + p.f_corner / 1e6) * 1e12
    sig_w = math.sqrt(k_white / F_REF) / F0 * 1e12
    kp, ki = coeffs(600e3)
    for trial in range(4):
        r = batch(200000, np.full(64, 123456.0), 0.0, kp, ki,
                  mode="clip", clip=250.0, lsb=1.0, dsm1=True,
                  sigma_w=sig_w, rng=rng)
        emit(fh, {"block": "H_noise", "trial": trial, "sigma_w_ps": sig_w,
                  "resid_rms_fs_mean": float(np.mean(r["resid_rms_fs"])),
                  "resid_rms_fs_std": float(np.std(r["resid_rms_fs"]))})
        rows += 1
    return rows


BLOCKS = {"A": block_a, "B": block_b, "C": block_c, "D": block_d,
          "E": block_e, "F": block_f, "G": block_g, "H": block_h}

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "ABCDEFGH"
    out = sys.argv[2] if len(sys.argv) > 2 else "day7_sweep.jsonl"
    with open(out, "w") as fh:
        for name in which:
            t0 = time.time()
            rows = BLOCKS[name](fh)
            print(f"block {name}: {rows} rows, {time.time()-t0:.1f}s",
                  flush=True)
