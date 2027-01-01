#!/usr/bin/env python3
"""Background DTC gain calibration (online LMS) for the fractional spur.

Day 6 left an open budget: the DTC gain-error residual beta must stay
below ~0.1% for a -60 dBc in-band fractional spur (beta = 1% gives
-39.8 dBc at alpha = 0.001), yet beta drifts with temperature/supply
and a one-time foreground trim cannot hold 0.1% over PVT.  This module
models the standard fix -- background LMS correlation of the TDC
residual against the digitally known fractional sawtooth -- and asks
three quantitative questions:

1. How fast / how deep does LMS converge?  With sawtooth s[n] in
   [-0.5, 0.5) cycles (E[s^2] = 1/12), TDC residual
   y[n] ~= beta_err[n] * s[n] * T_DCO + w[n] (w = observation noise,
   sigma_w ps, uncorrelated with s), and update
   beta_hat += mu * y[n] * s[n] / T_DCO:
       tau  = 12 / mu            [reference cycles]
       Var(beta_err) = mu * sigma_w^2 / (2 * T_DCO^2)
   (E[s^2] cancels in the variance.)  sigma_w^2 includes the TDC
   quantization term dt^2/12 when the quantizer is dithered linear.

2. Where does it stall?  The TDC dead zone (+-dt/2) hides the sawtooth
   once |beta_err| * 0.5 * T_DCO < dt/2, i.e. |beta_err| < dt/T_DCO
   = 0.36% for dt = 1 ps -- above the 0.1% spur budget.  Without
   dither/observation noise the LMS gradient vanishes there and
   calibration stalls around -49..-54 dBc, failing -60 dBc.  A modest
   sigma_w ~ 0.3 ps (reference/DCO jitter plus the loop limit cycle
   already present at the detector) linearizes the quantizer enough
   to break through; the simulation below measures the transition.

3. How well does it track drift?  Linear beta drift at rate r [/s]
   leaves a steady-state lag beta_lag = 12 * r / (mu * f_ref).

Assumptions, stated next to the numbers: near-integer alpha so the
sawtooth reaches the detector with |H_lp| ~ 1 (the Day-6 danger zone,
also where calibration matters); loop dynamics other than the
sawtooth are lumped into sigma_w; beta_hat fluctuations are slow
versus the spur tone, so spur power uses E[beta_err^2] in the Day-6
formula 20*log10(beta_rms * |H_lp|).  Spur tones stay excluded from
the PSD jitter integral (dual reporting): the default operating
point (208 fs, 100 Hz-20 MHz, good reference tier) is unchanged by
calibration -- what changes is the spur line, from -39.8 dBc at fixed
beta = 1% to below the TDC dead-zone limit-cycle floor (~-47 dBc,
Day 6), i.e. the DTC stops being the binding spur source.

Behavioral model under stated assumptions, not silicon measurement.
Pure standard library + numpy for the Monte Carlo part.
"""
import math

try:
    import numpy as np
except ImportError:  # analytic part is pure stdlib
    np = None

from dsm_spur_model import FC_GOOD, F0, T_DCO_PS, spur_dbc
from loop_model import F_REF

DT_PS = 1.0                    # TDC resolution (Day-2/5 default)
BETA_SPUR_BUDGET = 1e-3        # 0.1% -> -60 dBc in-band (Day 6)



# ------------------------------------------------------------ validation
def _finite(name, x):
    if not math.isfinite(x):
        raise ValueError(f"{name} must be finite")
    return x


def _positive(name, x):
    _finite(name, x)
    if x <= 0:
        raise ValueError(f"{name} must be positive")
    return x


def _nonnegative(name, x):
    _finite(name, x)
    if x < 0:
        raise ValueError(f"{name} must be non-negative")
    return x

# ------------------------------------------------------------ analytic
def tau_cycles(mu):
    """LMS convergence time constant in reference cycles (12/mu)."""
    _positive("mu", mu)
    return 12.0 / mu


def beta_rms_analytic(mu, sigma_w_ps, dt_ps=DT_PS, t_dco_ps=T_DCO_PS):
    """Steady-state beta_err rms, dithered-linear quantizer assumed.

    sigma_w_ps is the analog observation noise at the detector; the
    TDC quantization variance dt^2/12 is added.  Invalid in the
    undithered dead-zone stall regime (see stall_beta / simulation).
    """
    _positive("mu", mu)
    _nonnegative("sigma_w_ps", sigma_w_ps)
    _positive("dt_ps", dt_ps)
    _positive("t_dco_ps", t_dco_ps)
    var_w = sigma_w_ps ** 2 + dt_ps ** 2 / 12.0
    return math.sqrt(mu * var_w / (2.0 * t_dco_ps ** 2))


def mu_for_beta_rms(beta_rms, sigma_w_ps, dt_ps=DT_PS, t_dco_ps=T_DCO_PS):
    """Step size that meets a steady-state beta_rms target."""
    _positive("beta_rms", beta_rms)
    _nonnegative("sigma_w_ps", sigma_w_ps)
    _positive("dt_ps", dt_ps)
    _positive("t_dco_ps", t_dco_ps)
    var_w = sigma_w_ps ** 2 + dt_ps ** 2 / 12.0
    return 2.0 * t_dco_ps ** 2 * beta_rms ** 2 / var_w


def stall_beta(dt_ps=DT_PS, t_dco_ps=T_DCO_PS):
    """Undithered dead-zone stall bound |beta_err| < dt/T_DCO.

    Below this the whole residual sawtooth fits inside the TDC dead
    zone, y[n] = 0 identically, and the LMS gradient is exactly zero.
    """
    _positive("dt_ps", dt_ps)
    _positive("t_dco_ps", t_dco_ps)
    return dt_ps / t_dco_ps


def drift_lag(rate_per_s, mu, f_ref=F_REF):
    """Steady-state beta lag under linear drift rate r [/s]."""
    _finite("rate_per_s", rate_per_s)
    _positive("mu", mu)
    _positive("f_ref", f_ref)
    return 12.0 * rate_per_s / (mu * f_ref)


def critical_dither_ps(dt_ps=DT_PS, min_ratio=0.2):
    """Approximate Gaussian observation sigma [ps] to break the TDC dead zone.

    When sigma_w / dt_ps drops below ~0.2, Gaussian noise rarely pushes small
    residuals across +/- dt/2, causing undithered stall near dt/T_DCO.
    """
    _positive("dt_ps", dt_ps)
    _positive("min_ratio", min_ratio)
    return min_ratio * dt_ps


def max_drift_rate_per_s(mu, beta_budget=BETA_SPUR_BUDGET, sigma_w_ps=0.3,
                         dt_ps=DT_PS, t_dco_ps=T_DCO_PS, f_ref=F_REF):
    """Maximum trackable fractional gain drift rate [1/s] within beta_budget.

    Splits beta_budget^2 = beta_rms(mu, sigma_w)^2 + drift_lag(r_max, mu)^2.
    Returns feasible=False and r_max=0.0 if LMS estimation noise alone exceeds
    beta_budget.
    """
    _positive("mu", mu)
    _positive("beta_budget", beta_budget)
    _nonnegative("sigma_w_ps", sigma_w_ps)
    _positive("dt_ps", dt_ps)
    _positive("t_dco_ps", t_dco_ps)
    _positive("f_ref", f_ref)
    b_rms = beta_rms_analytic(mu, sigma_w_ps, dt_ps=dt_ps, t_dco_ps=t_dco_ps)
    rem_sq = beta_budget ** 2 - b_rms ** 2
    if rem_sq <= 0.0:
        return {
            "beta_rms": b_rms,
            "drift_budget": 0.0,
            "max_drift_per_s": 0.0,
            "max_drift_pct_per_h": 0.0,
            "feasible": False,
        }
    rem = math.sqrt(rem_sq)
    r_max = rem * mu * f_ref / 12.0
    return {
        "beta_rms": b_rms,
        "drift_budget": rem,
        "max_drift_per_s": r_max,
        "max_drift_pct_per_h": r_max * 3600.0 * 100.0,
        "feasible": True,
    }


def calibration_design_summary(alpha=0.001, mu=1e-3, sigma_w_ps=0.3,
                               dt_ps=DT_PS, t_dco_ps=T_DCO_PS, f_ref=F_REF,
                               fc=556e3, f0=F0, beta_budget=BETA_SPUR_BUDGET,
                               drift_per_s=0.0):
    """Analytic operating-point summary for background DTC LMS calibration.

    Combines convergence time constant, dead-zone stall floor, steady-state
    LMS estimation noise, linear drift lag, and fractional spur margin.
    Behavioral-model estimate (not silicon).
    """
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)) \
            or not math.isfinite(alpha) or not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be finite and in (0, 1)")
    _positive("mu", mu)
    _nonnegative("sigma_w_ps", sigma_w_ps)
    _positive("dt_ps", dt_ps)
    _positive("t_dco_ps", t_dco_ps)
    _positive("f_ref", f_ref)
    _positive("fc", fc)
    _positive("f0", f0)
    _positive("beta_budget", beta_budget)
    _finite("drift_per_s", drift_per_s)
    tau = tau_cycles(mu)
    b_stall = stall_beta(dt_ps=dt_ps, t_dco_ps=t_dco_ps)
    b_rms = beta_rms_analytic(mu, sigma_w_ps, dt_ps=dt_ps, t_dco_ps=t_dco_ps)
    b_lag = abs(drift_lag(drift_per_s, mu, f_ref=f_ref))
    dither_ratio = sigma_w_ps / dt_ps
    breakthrough = dither_ratio >= 0.2
    # In the undithered stall regime the error hangs near stall_beta instead of
    # decaying to beta_rms_analytic; report the conservative effective RMS floor.
    b_eff = math.hypot(b_rms, b_lag) if breakthrough else max(b_stall, math.hypot(b_rms, b_lag))
    drift_info = max_drift_rate_per_s(
        mu, beta_budget=beta_budget, sigma_w_ps=sigma_w_ps,
        dt_ps=dt_ps, t_dco_ps=t_dco_ps, f_ref=f_ref,
    )
    return {
        "tau_cycles": tau,
        "tau_ms": tau / f_ref * 1e3,
        "stall_beta": b_stall,
        "stall_spur_dbc": spur_from_beta_rms(alpha, b_stall, fc=fc),
        "beta_rms": b_rms,
        "drift_lag": b_lag,
        "effective_beta_rms": b_eff,
        "residual_spur_dbc": spur_from_beta_rms(alpha, b_eff, fc=fc),
        "dither_ratio": dither_ratio,
        "breakthrough_likely": breakthrough,
        "meets_spur_budget": b_eff <= beta_budget,
        "max_drift_per_s": drift_info["max_drift_per_s"],
    }


def spur_from_beta_rms(alpha, beta_rms, fc=FC_GOOD):
    """Fractional spur (dBc) for a fluctuating residual, Day-6 formula."""
    return spur_dbc(alpha, beta_rms, fc=fc)[0][1]


# ---------------------------------------------------------- Monte Carlo
def simulate_cal(alpha=0.001, beta0=0.01, mu=1e-3, sigma_ps=0.3,
                 dt_ps=DT_PS, drift_per_s=0.0, n=None, seed=20261228):
    """Time-domain LMS calibration against the quantized TDC residual.

    Measurement m[n] = beta_err[n]*s[n]*T_DCO + N(0, sigma_ps), passed
    through the dead-zone TDC quantizer (step dt_ps); beta_hat updates
    by mu*y*s/T_DCO.  True beta drifts linearly at drift_per_s.
    Returns tail (second-half) beta_err mean/rms, the spur implied by
    the tail rms at this alpha, and the first cycle where a 2000-cycle
    block mean of |beta_err| falls below the 0.1% spur budget
    (None if never).
    """
    if np is None:
        raise ImportError("simulate_cal needs numpy")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")
    _finite("beta0", beta0)
    _positive("mu", mu)
    _nonnegative("sigma_ps", sigma_ps)
    _positive("dt_ps", dt_ps)
    _finite("drift_per_s", drift_per_s)
    if n is not None and (not isinstance(n, int) or isinstance(n, bool)
                          or n < 4000):
        raise ValueError("n must be an integer >= 4000 "
                         "(two 2000-cycle settle blocks)")
    if n is None:  # tail must start well past convergence
        n = max(400_000, int(30 * tau_cycles(mu)))
    rng = np.random.default_rng(seed)
    s = ((np.arange(n) * alpha) % 1.0) - 0.5
    noise = rng.normal(0.0, sigma_ps, n) if sigma_ps else np.zeros(n)
    beta_hat = 0.0
    errs = np.empty(n)
    drift_per_cycle = drift_per_s / F_REF
    for i in range(n):
        err = beta0 + drift_per_cycle * i - beta_hat
        errs[i] = err
        m = err * s[i] * T_DCO_PS + noise[i]
        y = 0.0 if abs(m) < dt_ps / 2 else round(m / dt_ps) * dt_ps
        beta_hat += mu * y * s[i] / T_DCO_PS
    tail = errs[n // 2:]
    rms = float(np.sqrt(np.mean(tail ** 2)))
    block = 2000
    settle = None
    nb = n // block
    block_mean = np.abs(errs[:nb * block].reshape(nb, block)).mean(axis=1)
    below = np.nonzero(block_mean < BETA_SPUR_BUDGET)[0]
    if len(below):
        settle = int(below[0] * block)
    return {"beta_err_mean_tail": float(tail.mean()),
            "beta_err_rms_tail": rms,
            "spur_dbc_tail": spur_from_beta_rms(alpha, rms),
            "settle_cycles": settle,
            "tau_cycles": tau_cycles(mu)}


if __name__ == "__main__":
    print("== fixed beta (no calibration), alpha=0.001, fc=556 kHz ==")
    for beta in (0.01, 0.0036, 0.001):
        print(f"beta {beta*100:5.2f}%: spur "
              f"{spur_from_beta_rms(0.001, beta):6.1f} dBc")
    print(f"undithered stall bound dt/T_DCO = {stall_beta()*100:.2f}%")

    print("\n== LMS mu sweep (sigma_w=0.3 ps, dt=1 ps, beta0=1%) ==")
    for mu in (1e-2, 1e-3, 1e-4):
        r = simulate_cal(mu=mu)
        print(f"mu {mu:.0e}: tau {r['tau_cycles']/F_REF*1e3:7.3f} ms  "
              f"beta_rms sim {r['beta_err_rms_tail']*100:.4f}%  "
              f"analytic {beta_rms_analytic(mu, 0.3)*100:.4f}%  "
              f"spur {r['spur_dbc_tail']:.1f} dBc  "
              f"settle(<0.1%) {r['settle_cycles']} cycles")

    print("\n== dither sweep (mu=1e-3, beta0=1%): dead-zone breakthrough ==")
    for sigma in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 1.0):
        r = simulate_cal(sigma_ps=sigma)
        print(f"sigma {sigma:4.2f} ps: beta_rms {r['beta_err_rms_tail']*100:.4f}%  "
              f"mean {r['beta_err_mean_tail']*100:+.4f}%  "
              f"spur {r['spur_dbc_tail']:.1f} dBc")

    print("\n== drift tracking (mu=1e-3, sigma=0.3 ps) ==")
    for rate in (1e-6, 1e-5, 1e-4):
        r = simulate_cal(drift_per_s=rate)
        print(f"r {rate:.0e}/s ({rate*3600*100:.2f}%/h): "
              f"lag sim {r['beta_err_mean_tail']*100:+.4f}%  "
              f"analytic {drift_lag(rate, 1e-3)*100:.4f}%  "
              f"rms {r['beta_err_rms_tail']*100:.4f}%")
