"""Day 7: time-domain lock / transient behavioural model for the ADPLL.

State is the unwrapped phase (time) error e [ps],
    e = (phi_target - phi_dco) / f0   in ps,
updated once per reference cycle.  With u = DCO code offset from nominal,
step = local DCO step [Hz/code] and df0 = f_target - f_dco(u=0) [Hz],

    e[n] - e[n-1] = drift0 - g * u[n-delay],   drift0 = df0/f0*Tref[ps],
    g = step/f0*Tref[ps]  [ps/code/sample],
    u[n] = Kp*e_q[n] + I[n],  I[n] = I[n-1] + Ki*e_q[n],

which is exactly L(z) = (Kp + Ki/(1-z^-1)) * g/(1-z^-1) * z^-delay
(the sweep_noise.td_run convention; loop_model.simulate_loop has one
extra sample of delay and must not be mixed with this).

Non-idealities, each switchable:
  * TDC measurement of e: 'wrap' (modulo wrap_ps, default one reference
    period 25 ns: the fractional-phase TDC + counter architecture; fast
    ramps alias and cycle-slip), 'clip' (saturating TDC range
    +/-clip_ps), or 'none' (ideal unwrapped phase detector).
  * TDC quantization to tdc_lsb_ps (rounding; dead zone +/-lsb/2).
  * DCO code quantization to 1 code, optionally first-order DSM dither
    (Day 6 found first order optimal for the DCO quantizer).
  * DCO code clamp [u_min, u_max] (fine-bank range) with optional
    anti-windup: 'conditional' (freeze I while clamped and pushing
    further) or 'clamp_i' (clamp I itself to the code range).
  * Feed-forward preset: integrator preload u_ff codes (coarse tuning /
    FCW hop preload); residual df0 is then the preset error.
  * Gear shifting: design at fc_acq, switch to fc_track once
    |e_meas| < switch_ps for switch_hold consecutive samples
    (bumpless: I is in codes and is kept).
  * KDCO gain error: actual plant gain g*gain_err, coefficients still
    designed for nominal g.
  * Optional white-FM DCO noise (sigma_w_ps per sample) and white
    reference time noise for steady-state residual checks.

Pure standard library.  Run directly for the headline numbers.
"""
import math
import random

from loop_model import design_pi, plant_gain_ps, step_at, metrics, \
    closed_loop_poles

F_REF = 40e6
T_REF_PS = 1e12 / F_REF          # 25000 ps


def wrap_to(e, period):
    """Wrap e to [-period/2, period/2)."""
    return (e + 0.5 * period) % period - 0.5 * period


def simulate(n=4000, f0=3.6e9, fc=600e3, zero_ratio=4.0, delay=1,
             e0_ps=0.0, df0_hz=0.0, u_ff=0.0,
             tdc_mode="wrap", wrap_ps=T_REF_PS, clip_ps=None,
             tdc_lsb_ps=1.0, dco_quant=True, dsm1=False,
             u_min=None, u_max=None, anti_windup=None,
             fc_acq=None, switch_ps=20.0, switch_hold=8,
             gain_err=1.0, step_hz=None,
             sigma_w_ps=0.0, sigma_ref_ps=0.0, rng=None,
             kp=None, ki=None):
    """Run one transient; return dict of series and lock metrics.

    df_err_hz[n] = f_target - f_actual = df0 - u_applied*step*gain_err.
    Lock/settle metrics are computed by lock_metrics() on the result.
    """
    # Fail fast on configurations that would otherwise crash deep in
    # the loop (clip without a range) or silently simulate nonsense
    # (unknown TDC mode treated as ideal, inverted code clamp, NaN).
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer")
    if not isinstance(delay, int) or isinstance(delay, bool) or delay < 0:
        raise ValueError("delay must be a non-negative integer")
    if tdc_mode not in ("wrap", "clip", "none"):
        raise ValueError("tdc_mode must be 'wrap', 'clip' or 'none'")
    if tdc_mode == "wrap" and not (math.isfinite(wrap_ps) and wrap_ps > 0):
        raise ValueError("wrap_ps must be positive and finite")
    if tdc_mode == "clip" and not (
            clip_ps is not None and math.isfinite(clip_ps) and clip_ps > 0):
        raise ValueError("clip mode requires a positive finite clip_ps")
    if tdc_lsb_ps is not None and not (
            math.isfinite(tdc_lsb_ps) and tdc_lsb_ps > 0):
        raise ValueError("tdc_lsb_ps must be positive/finite or None")
    if anti_windup not in (None, "conditional", "clamp_i"):
        raise ValueError("anti_windup must be None, 'conditional' or 'clamp_i'")
    if u_min is not None and u_max is not None and u_min > u_max:
        raise ValueError("u_min must not exceed u_max")
    for name, val in (("f0", f0), ("fc", fc), ("zero_ratio", zero_ratio),
                      ("gain_err", gain_err)):
        if not (math.isfinite(val) and val > 0):
            raise ValueError(f"{name} must be positive and finite")
    if fc_acq is not None and not (math.isfinite(fc_acq) and fc_acq > 0):
        raise ValueError("fc_acq must be positive and finite or None")
    if switch_hold < 1:
        raise ValueError("switch_hold must be >= 1")
    for name, val in (("sigma_w_ps", sigma_w_ps),
                      ("sigma_ref_ps", sigma_ref_ps)):
        if not (math.isfinite(val) and val >= 0):
            raise ValueError(f"{name} must be non-negative and finite")
    step = step_hz if step_hz is not None else step_at(f0)
    g_nom = plant_gain_ps(step, f0)
    g = g_nom * gain_err
    drift0 = df0_hz / f0 * T_REF_PS
    if kp is None:
        kp, ki = design_pi(fc_acq or fc, g_nom, zero_ratio)
    kp_tr, ki_tr = design_pi(fc, g_nom, zero_ratio)
    geared = fc_acq is not None and fc_acq != fc
    rng = rng or random.Random(0)

    e = e0_ps
    integ = u_ff
    pipe = [u_ff] * max(delay, 0)   # codes already applied pre-hop
    dsm_acc = 0.0
    hold = 0
    switched_at = None
    slips = 0
    prev_wrap_idx = math.floor((e + 0.5 * wrap_ps) / wrap_ps) \
        if tdc_mode == "wrap" else 0
    es, ems, us, dfs = [], [], [], []
    for i in range(n):
        # --- measurement ---
        if tdc_mode == "wrap":
            e_meas = wrap_to(e, wrap_ps)
            idx = math.floor((e + 0.5 * wrap_ps) / wrap_ps)
            slips += abs(idx - prev_wrap_idx)
            prev_wrap_idx = idx
        elif tdc_mode == "clip":
            e_meas = max(-clip_ps, min(clip_ps, e))
        else:
            e_meas = e
        if sigma_ref_ps:
            e_meas += rng.gauss(0.0, sigma_ref_ps)
        e_q = round(e_meas / tdc_lsb_ps) * tdc_lsb_ps \
            if tdc_lsb_ps else e_meas
        # --- gear shift ---
        if geared and switched_at is None:
            if abs(e_meas) < switch_ps:
                hold += 1
                if hold >= switch_hold:
                    kp, ki = kp_tr, ki_tr
                    switched_at = i
            else:
                hold = 0
        # --- DLF ---
        u_raw = kp * e_q + integ + ki * e_q
        clamped = (u_max is not None and u_raw > u_max) or \
                  (u_min is not None and u_raw < u_min)
        if anti_windup == "conditional" and clamped and \
                ((u_raw > (u_max or 0)) == (e_q > 0)):
            pass                    # freeze integrator
        else:
            integ += ki * e_q
            if anti_windup == "clamp_i":
                if u_max is not None:
                    integ = min(integ, u_max)
                if u_min is not None:
                    integ = max(integ, u_min)
        u = kp * e_q + integ
        if u_max is not None:
            u = min(u, u_max)
        if u_min is not None:
            u = max(u, u_min)
        # --- DCO quantization / DSM ---
        if dsm1:
            dsm_acc += u
            u_q = math.floor(dsm_acc + 0.5)
            dsm_acc -= u_q
        elif dco_quant:
            u_q = round(u)
        else:
            u_q = u
        # --- plant (delay pipe; delay=0 is implicit, solved exactly) ---
        if delay > 0:
            u_app = pipe.pop(0)
            pipe.append(u_q)
            es.append(e); ems.append(e_meas); us.append(u_app)
            dfs.append(df0_hz - u_app * step * gain_err)
            w = rng.gauss(0.0, sigma_w_ps) if sigma_w_ps else 0.0
            e = e + drift0 - g * u_app + w
        else:
            # e[n] = e_prev + drift0 - g*u_q(e[n]); u_q already computed
            # from e_prev measurement -- for the linear unquantized case
            # solve the algebraic loop, else accept the explicit form.
            es.append(e); ems.append(e_meas); us.append(u_q)
            dfs.append(df0_hz - u_q * step * gain_err)
            w = rng.gauss(0.0, sigma_w_ps) if sigma_w_ps else 0.0
            e = e + drift0 - g * u_q + w
    return {"e_ps": es, "e_meas_ps": ems, "u": us, "df_err_hz": dfs,
            "slips": slips, "switched_at": switched_at,
            "kp": kp, "ki": ki, "g": g, "step_hz": step}


def settle_time(series, band, f_ref=F_REF):
    """Last exit from +/-band; (samples, us) or (None, None)."""
    last = None
    for i, v in enumerate(series):
        if abs(v) > band:
            last = i
    if last is None:
        return 0, 0.0
    if last >= len(series) - 1:
        return None, None        # never settled within horizon
    return last + 1, (last + 1) / f_ref * 1e6


def lock_metrics(res, f_ref=F_REF, df_avg_win=41):
    """Settle tiers for phase and frequency, peaks, residual.

    Frequency settle uses a df_avg_win-sample moving average of the
    instantaneous freq error: u toggles by whole DCO codes (10 kHz at
    3.6 GHz), so an instantaneous |df| < 10 kHz criterion sits exactly
    on the quantization boundary and never cleanly settles.  A ~1 us
    average is also how a frequency counter would report lock.
    """
    e = res["e_ps"]
    raw = res["df_err_hz"]
    if not e or len(e) != len(raw) or len(e) != len(res["e_meas_ps"]):
        raise ValueError("result series must be non-empty and equal length")
    if df_avg_win < 1:
        raise ValueError("df_avg_win must be >= 1")
    df, acc = [], 0.0
    for i, v in enumerate(raw):
        acc += v
        if i >= df_avg_win:
            acc -= raw[i - df_avg_win]
        df.append(acc / min(i + 1, df_avg_win))
    out = {"slips": res["slips"], "switched_at": res["switched_at"]}
    for band in (100.0, 10.0, 1.0):
        s, us = settle_time(e, band, f_ref)
        out[f"settle_e{band:g}ps_us"] = us
        out[f"settle_e{band:g}ps_samples"] = s
    for band in (1e6, 1e5, 1e4, 1e3):
        s, us = settle_time(df, band, f_ref)
        out[f"settle_df{band:g}hz_us"] = us
    out["peak_e_meas_ps"] = max(abs(v) for v in res["e_meas_ps"])
    out["peak_df_hz"] = max(abs(v) for v in raw)
    tail = e[len(e) // 2:]
    out["resid_e_rms_ps"] = math.sqrt(sum(v * v for v in tail) / len(tail))
    out["resid_e_peak_ps"] = max(abs(v) for v in tail)
    out["final_e_ps"] = e[-1]
    out["final_df_hz"] = df[-1]
    # locked: phase within 10 ps and freq within 10 kHz at horizon end
    out["locked"] = bool(out["settle_e10ps_us"] is not None
                         and out["settle_df10000hz_us"] is not None)
    return out


def pole_settle_us(fc, f0=3.6e9, zero_ratio=4.0, delay=1, frac=0.01):
    """Linear-theory settle estimate from the dominant closed-loop pole:
    samples = ln(frac)/ln|p_max| (envelope, ignores residue/zero)."""
    g = plant_gain_ps(step_at(f0), f0)
    kp, ki = design_pi(fc, g, zero_ratio)
    poles = closed_loop_poles(kp, ki, g, delay)
    pmax = max(abs(p) for p in poles)
    if pmax >= 1.0:
        return None, pmax
    return math.log(frac) / math.log(pmax) / F_REF * 1e6, pmax


if __name__ == "__main__":
    g = plant_gain_ps(step_at(3.6e9), 3.6e9)
    print(f"g={g:.5f} ps/code/sample, step={step_at(3.6e9)/1e3:.1f} kHz")
    for fc in (100e3, 300e3, 600e3, 1e6, 2e6):
        kp, ki = design_pi(fc, g)
        m = metrics(kp, ki, g, 1)
        ps, pmax = pole_settle_us(fc)
        r = simulate(n=8000, fc=fc, e0_ps=100.0, tdc_mode="none",
                     tdc_lsb_ps=None, dco_quant=False)
        lm = lock_metrics(r)
        print(f"fc={fc/1e3:6.0f}k Kp={kp:7.3f} Ki={ki:.4f} "
              f"PM={m['pm_deg']:.1f} |p|max={pmax:.4f} "
              f"pole1%={ps:.2f}us sim1ps={lm['settle_e1ps_us']:.2f}us")
    print("\ncold lock, fc=600k, wrap TDC, no preset:")
    for df0 in (0.1e6, 1e6, 5e6, 10e6, 20e6, 40e6, 100e6):
        r = simulate(n=20000, df0_hz=df0)
        lm = lock_metrics(r)
        print(f" df0={df0/1e6:6.1f}MHz locked={lm['locked']} "
              f"e10ps={lm['settle_e10ps_us']} df10k={lm['settle_df10000hz_us']} "
              f"slips={lm['slips']} peak_meas={lm['peak_e_meas_ps']:.0f}ps")
    print("\nhop with feed-forward, fc=600k:")
    for hop, err in ((2e6, 0.01), (10e6, 0.01), (100e6, 0.01),
                     (100e6, 0.001), (500e6, 0.001)):
        step = step_at(3.6e9)
        r = simulate(n=8000, df0_hz=hop, u_ff=hop * (1 - err) / step)
        lm = lock_metrics(r)
        print(f" hop={hop/1e6:6.0f}MHz ff_err={err*100:g}% "
              f"resid_df0={hop*err/1e3:.0f}kHz e10ps={lm['settle_e10ps_us']} "
              f"df10k={lm['settle_df10000hz_us']} slips={lm['slips']}")
