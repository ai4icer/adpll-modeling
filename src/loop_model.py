"""Day 4: discrete-time PI loop filter design for the ADPLL model.

Normalization (same as adpll_rnm.sv): phase error in ps (time units),
TDC output in 1 ps LSBs, DLF output in DCO codes, one update per
reference cycle. Plant: one DCO code (freq step df) drifts the time
error by g = df/f0 * Tref[ps] per sample, so loop gain scales as
df/f0 ~ f0^2 under the cubic capacitor law (df ~ f0^3), i.e. a 4.3x
span over 2.4-5 GHz, not the 9x step span alone.

Open loop: L(z) = (Kp + Ki/(1-z^-1)) * g/(1-z^-1) * z^-delay,
optionally times a first-order IIR pole (1-a)/(1-a z^-1),
a = exp(-2 pi f_pole/f_ref), for the extra-pole study.
Type-II loop: PI zero at f_c/zero_ratio by design_pi().

Day 4 formal version (2026-12-14) extends the 2026-12-13 prep with
gain margin, closed-loop poles (Durand-Kerner), coefficient
quantization, a generalized jitter integral (preset / TDC step /
gain error / extra pole), and a discrete time-domain simulator with
optional TDC/DCO quantizers for step-response and limit-cycle checks.
Pure standard library; run directly to print the design table.
"""
import cmath
import math

F_REF = 40e6


def _pos_finite(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite, "
                         f"got {value!r}")
    return value


def _finite(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


def _delay(value):
    # A negative delay is non-causal: open_loop() would silently turn
    # it into a phase advance and simulate_loop() into zero delay,
    # so the two views of the same loop disagreed.
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"delay must be a non-negative integer, "
                         f"got {value!r}")
    return value


def _pole_hz(value):
    # None means "no extra pole"; an explicit 0/negative used to be
    # falsy-ignored or give an unstable IIR coefficient a > 1.
    return None if value is None else _pos_finite("pole_hz", value)


def plant_gain_ps(step_hz: float, f0: float, f_ref: float = F_REF) -> float:
    """Time-error drift per DCO code per ref sample, in ps."""
    _pos_finite("step_hz", step_hz)
    _pos_finite("f0", f0)
    _pos_finite("f_ref", f_ref)
    return step_hz / f0 / f_ref * 1e12


def step_at(f0: float, f_nom: float = 3.6e9, step_nom: float = 10e3) -> float:
    """Cubic-law DCO step at carrier f0 (Day 3 result)."""
    _pos_finite("f0", f0)
    _pos_finite("f_nom", f_nom)
    _pos_finite("step_nom", step_nom)
    return step_nom * (f0 / f_nom) ** 3


def open_loop(f: float, kp: float, ki: float, g: float,
              delay: int = 1, f_ref: float = F_REF,
              pole_hz: float = None) -> complex:
    _pos_finite("f_ref", f_ref)
    _pos_finite("f", f)
    if f > f_ref / 2 * (1 + 1e-9):  # tolerate grid-endpoint rounding
        raise ValueError(f"f must be <= f_ref/2 (Nyquist), got {f!r}")
    _finite("kp", kp)
    _finite("ki", ki)
    _finite("g", g)
    _delay(delay)
    pole_hz = _pole_hz(pole_hz)
    z = cmath.exp(2j * math.pi * f / f_ref)
    d = 1 - z ** -1
    loop = (kp + ki / d) * g / d * z ** -delay
    if pole_hz:
        a = math.exp(-2 * math.pi * pole_hz / f_ref)
        loop *= (1 - a) / (1 - a * z ** -1)
    return loop


def design_pi(fc: float, g: float, zero_ratio: float = 4.0,
              f_ref: float = F_REF, pole_hz: float = None) -> tuple:
    """Kp, Ki for crossover fc with PI zero at fc/zero_ratio.

    Ki/Kp = 2*pi*fz/f_ref (discrete integrator approx); Kp solved
    exactly for |L(fc)| = 1 (delay does not affect magnitude; the
    optional extra pole's magnitude at fc is divided out).
    """
    _pos_finite("f_ref", f_ref)
    _pos_finite("fc", fc)
    if fc >= f_ref / 2:
        # Above Nyquist the discrete design equations still return
        # numbers, but for a crossover that cannot exist sampled.
        raise ValueError(f"fc must be < f_ref/2 (Nyquist), got {fc!r}")
    _pos_finite("g", g)
    _pos_finite("zero_ratio", zero_ratio)
    pole_hz = _pole_hz(pole_hz)
    r = 2 * math.pi * (fc / zero_ratio) / f_ref
    z = cmath.exp(2j * math.pi * fc / f_ref)
    d = 1 - z ** -1
    kp = abs(d) / (g * abs(1 + r / d))
    if pole_hz:
        a = math.exp(-2 * math.pi * pole_hz / f_ref)
        kp /= abs((1 - a) / (1 - a * z ** -1))
    return kp, kp * r


def metrics(kp: float, ki: float, g: float, delay: int = 1,
            f_ref: float = F_REF, pole_hz: float = None,
            n_grid: int = 20000) -> dict:
    """Crossover, phase/gain margin, peaking, noise bandwidth."""
    _finite("kp", kp)
    _finite("ki", ki)
    _pos_finite("g", g)
    _delay(delay)
    _pos_finite("f_ref", f_ref)
    pole_hz = _pole_hz(pole_hz)
    if isinstance(n_grid, bool) or not isinstance(n_grid, int) \
            or n_grid < 1:
        raise ValueError(f"n_grid must be a positive integer, "
                         f"got {n_grid!r}")
    # crossover by bisection on log f (|L| decreasing through 1 in
    # every configuration swept on Day 4; verified vs the prep grid)
    lo, hi = 3.0, math.log10(f_ref / 2)
    if abs(open_loop(10 ** lo, kp, ki, g, delay, f_ref, pole_hz)) < 1:
        cross = None
    else:
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if abs(open_loop(10 ** mid, kp, ki, g, delay,
                             f_ref, pole_hz)) > 1:
                lo = mid
            else:
                hi = mid
        cross = 10 ** (0.5 * (lo + hi))
    pm = None
    if cross:
        pm = 180 + math.degrees(cmath.phase(
            open_loop(cross, kp, ki, g, delay, f_ref, pole_hz)))
        if pm > 180:  # phase wrapped past -180: unstable
            pm -= 360
    peak = peak_f = nbw = 0.0
    gm_db = gm_f = None
    prev_f = prev_v = prev_ph = None
    unwrap = 0.0
    n = n_grid
    for i in range(n + 1):
        f = 10 ** (2 + i * (math.log10(f_ref / 2) - 2) / n)
        loop = open_loop(f, kp, ki, g, delay, f_ref, pole_hz)
        h = loop / (1 + loop)
        v = abs(h) ** 2
        if abs(h) > peak:
            peak, peak_f = abs(h), f
        if prev_f is not None:
            nbw += 0.5 * (v + prev_v) * (f - prev_f)
        # gain margin: first unwrapped phase crossing of -180 deg
        ph = math.degrees(cmath.phase(loop))
        if prev_ph is None:
            unwrap = ph
        else:
            dph = (ph - prev_ph + 180) % 360 - 180
            prev_unwrap = unwrap
            unwrap += dph
            if gm_db is None and prev_unwrap > -180 >= unwrap \
                    and f > 1000:
                gm_db = -20 * math.log10(abs(loop))
                gm_f = f
        prev_f, prev_v, prev_ph = f, v, ph
    if gm_db is None and delay % 2 == 1 and not pole_hz:
        # odd delay: L(f_ref/2) = -(Kp+Ki/2)*g/2 is exactly on the
        # -180 deg axis at Nyquist; the grid endpoint can miss the
        # crossing, so use the closed form.
        gm_db = -20 * math.log10((kp + ki / 2) * g / 2)
        gm_f = f_ref / 2
    return {"fc_hz": cross, "pm_deg": pm,
            "peak_db": 20 * math.log10(peak), "peak_f_hz": peak_f,
            "nbw_hz": nbw, "gm_db": gm_db, "gm_f_hz": gm_f}


def closed_loop_poles(kp: float, ki: float, g: float,
                      delay: int = 1) -> list:
    """Roots of (z-1)^2 z^delay + g z (Kp(z-1) + Ki z) = 0.

    Durand-Kerner iteration, pure stdlib. No extra pole (the IIR pole
    case is covered by metrics()/simulate_loop() instead).
    """
    _finite("kp", kp)
    _finite("ki", ki)
    _finite("g", g)
    _delay(delay)
    deg = delay + 2
    coeff = [0.0] * (deg + 1)  # descending powers
    # (z-1)^2 z^delay = z^(delay+2) - 2 z^(delay+1) + z^delay
    coeff[0] += 1.0
    coeff[1] += -2.0
    coeff[2] += 1.0
    # g z (Kp(z-1) + Ki z) = g(Kp+Ki) z^2 - g Kp z
    coeff[deg - 2] += g * (kp + ki)
    coeff[deg - 1] += -g * kp
    roots = [cmath.exp(2j * math.pi * i / deg + 0.3j) * 0.9
             for i in range(deg)]
    for _ in range(500):
        delta = 0.0
        for i in range(deg):
            num = 0j
            for c in coeff:
                num = num * roots[i] + c
            den = 1 + 0j
            for j in range(deg):
                if j != i:
                    den *= roots[i] - roots[j]
            step = num / den
            roots[i] -= step
            delta = max(delta, abs(step))
        if delta < 1e-14:
            break
    return roots


def quantize_coeff(kp: float, ki: float, kp_frac_bits: int,
                   ki_frac_bits: int) -> tuple:
    """Round Kp/Ki to fixed-point grids 2^-bits (round-to-nearest)."""
    _finite("kp", kp)
    _finite("ki", ki)
    for name, bits in (("kp_frac_bits", kp_frac_bits),
                       ("ki_frac_bits", ki_frac_bits)):
        if isinstance(bits, bool) or not isinstance(bits, int) or bits < 0:
            raise ValueError(f"{name} must be a non-negative integer, "
                             f"got {bits!r}")
    q = lambda x, b: round(x * 2 ** b) / 2 ** b
    return q(kp, kp_frac_bits), q(ki, ki_frac_bits)


def simulate_loop(kp: float, ki: float, g: float, delay: int = 1,
                  n: int = 2000, phase_step_ps: float = 0.0,
                  drift_ps_per_sample: float = 0.0,
                  tdc_lsb_ps: float = None,
                  dco_code_lsb: float = None,
                  pole_hz: float = None,
                  f_ref: float = F_REF) -> list:
    """Discrete linearized loop, returns phase-error series [ps].

    e[n+1] = e[n] - g*u[n-delay] + drift, u = Kp*e_q + I,
    I += Ki*e_q. drift = df/f0*Tref[ps] models a frequency offset
    the integrator must absorb. Optional quantizers: TDC rounding of
    e to tdc_lsb_ps, DCO rounding of u to dco_code_lsb (1 = integer
    codes, no DSM dither). Optional extra IIR pole on u.
    """
    _finite("kp", kp)
    _finite("ki", ki)
    _finite("g", g)
    _delay(delay)
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ValueError(f"n must be a non-negative integer, got {n!r}")
    _finite("phase_step_ps", phase_step_ps)
    _finite("drift_ps_per_sample", drift_ps_per_sample)
    # None disables a quantizer; an explicit non-positive LSB used to
    # be falsy-ignored (0) or sign-flip the quantized value (< 0).
    if tdc_lsb_ps is not None:
        _pos_finite("tdc_lsb_ps", tdc_lsb_ps)
    if dco_code_lsb is not None:
        _pos_finite("dco_code_lsb", dco_code_lsb)
    pole_hz = _pole_hz(pole_hz)
    _pos_finite("f_ref", f_ref)
    e = phase_step_ps
    integ = 0.0
    pipe = [0.0] * max(delay, 0)
    a = math.exp(-2 * math.pi * pole_hz / f_ref) if pole_hz else None
    u_filt = 0.0
    out = []
    for _ in range(n):
        out.append(e)
        e_q = (round(e / tdc_lsb_ps) * tdc_lsb_ps
               if tdc_lsb_ps else e)
        integ += ki * e_q
        u = kp * e_q + integ
        if a is not None:
            u_filt = a * u_filt + (1 - a) * u
            u = u_filt
        if dco_code_lsb:
            u = round(u / dco_code_lsb) * dco_code_lsb
        if delay > 0:
            u_del = pipe.pop(0)
            pipe.append(u)
        else:
            u_del = u
        e = e - g * u_del + drift_ps_per_sample
    return out


def settling(series: list, f_ref: float = F_REF,
             frac: float = 0.01) -> dict:
    """Settle time to frac of initial |error|, overshoot, peak."""
    _pos_finite("f_ref", f_ref)
    _finite("frac", frac)
    if not 0 < frac <= 1:
        raise ValueError(f"frac must be in (0, 1], got {frac!r}")
    for value in series:
        _finite("series value", value)
    e0 = abs(series[0]) if series else 0.0
    band = frac * e0
    last_out = 0
    for i, e in enumerate(series):
        if abs(e) > band:
            last_out = i
    peak = max((abs(e) for e in series), default=0.0)
    sign0 = 1 if series and series[0] >= 0 else -1
    overshoot = max((-sign0 * e for e in series), default=0.0)
    return {"settle_samples": last_out + 1,
            "settle_us": (last_out + 1) / f_ref * 1e6,
            "peak_ps": peak,
            "overshoot_ps": max(overshoot, 0.0),
            "overshoot_frac": (max(overshoot, 0.0) / e0 if e0 else 0.0)}


def jitter_components(kp: float, ki: float, g: float, dco_params,
                      delay: int = 1, tdc_dt: float = 1e-12,
                      step_hz: float = None, pole_hz: float = None,
                      n_grid: int = 4000,
                      f_ref: float = F_REF) -> dict:
    """RMS jitter components (fs) through the real loop TF.

    TDC white floor through low-pass L/(1+L); DCO phase noise and
    unshaped freq-quant noise through high-pass 1/(1+L). No reference
    noise, no DSM shaping (Day 5/6 add those). Integrated
    100 Hz..f_ref/2 on a log grid. dco_params is a dco_model
    DCOParams already moved to the operating carrier; step_hz is the
    local DCO step for the quant term (defaults to params.freq_step).
    """
    from dco_model import tdc_floor_db
    _finite("kp", kp)
    _finite("ki", ki)
    _pos_finite("g", g)
    _delay(delay)
    _pos_finite("tdc_dt", tdc_dt)
    pole_hz = _pole_hz(pole_hz)
    _pos_finite("f_ref", f_ref)
    if isinstance(n_grid, bool) or not isinstance(n_grid, int) \
            or n_grid < 1:
        raise ValueError(f"n_grid must be a positive integer, "
                         f"got {n_grid!r}")
    f0 = dco_params.f0
    step = step_hz if step_hz is not None else dco_params.freq_step
    _pos_finite("step_hz", step)
    l_tdc = 10 ** (tdc_floor_db(f0, tdc_dt, f_ref) / 10)
    s_f = (step ** 2 / 12) / (f_ref / 2)
    # dco_model.pn_linear inlined (identical algebra, hoisted powers):
    # L(f) = A*1e12*(1/f^2 + f_corner/f^3) + floor, A as below.
    pn_a = (10.0 ** (dco_params.pn_1mhz_db / 10.0)
            / (1.0 + dco_params.f_corner / 1e6))
    pn_floor = 10.0 ** (dco_params.floor_db / 10.0)
    f_corner = dco_params.f_corner
    totals = [0.0, 0.0, 0.0]
    prev = None
    n = n_grid
    for i in range(n + 1):
        f = 10 ** (2 + i * (math.log10(f_ref / 2) - 2) / n)
        loop = open_loop(f, kp, ki, g, delay, f_ref, pole_hz)
        hlp = abs(loop / (1 + loop)) ** 2
        hhp = abs(1 / (1 + loop)) ** 2
        pn = pn_a * 1e12 * (1.0 / (f * f) + f_corner / (f * f * f)) \
            + pn_floor
        vals = (l_tdc * hlp, pn * hhp, s_f / (2 * f * f) * hhp)
        if prev:
            df = f - prev[0]
            for j in range(3):
                totals[j] += 0.5 * (vals[j] + prev[1][j]) * df
        prev = (f, vals)
    conv = lambda x: math.sqrt(2 * x) / (2 * math.pi * f0) * 1e15
    tdc, dco, quant = (conv(t) for t in totals)
    return {"tdc_fs": tdc, "dco_fs": dco, "quant_fs": quant,
            "total_fs": math.sqrt(tdc ** 2 + dco ** 2 + quant ** 2),
            "total_noquant_fs": math.sqrt(tdc ** 2 + dco ** 2)}


def jitter_real_tf(fc: float, f0: float = 3.6e9, zero_ratio: float = 4.0,
                   delay: int = 1) -> dict:
    """Prep-compatible wrapper: LC preset, gain-scheduled design.

    Note (Day 4 fix): the quant term now uses the local cubic-law
    step step_at(f0); the prep version used a flat 10 kHz at every
    carrier. Identical at 3.6 GHz, different at the band edges.
    """
    from dco_model import DCOParams
    p = DCOParams(f0=f0)
    g = plant_gain_ps(step_at(f0), f0)
    kp, ki = design_pi(fc, g, zero_ratio)
    out = jitter_components(kp, ki, g, p, delay,
                            step_hz=step_at(f0))
    out.update({"kp": kp, "ki": ki})
    return out


if __name__ == "__main__":
    g36 = plant_gain_ps(10e3, 3.6e9)
    print(f"plant gain @3.6GHz = {g36:.5f} ps/code/sample")
    for f0 in (2.4e9, 3.6e9, 5.0e9):
        g = plant_gain_ps(step_at(f0), f0)
        print(f"f0={f0/1e9:.1f}GHz step={step_at(f0)/1e3:.2f}kHz "
              f"g={g:.5f} ratio={g/g36:.3f}")
    print("\nexisting RNM Kp=3.2 Ki=0.35:", metrics(3.2, 0.35, g36, 1))
    print("\ndesign table (zero=fc/4, delay=1):")
    for fc in (300e3, 500e3, 650e3, 771e3, 1e6):
        kp, ki = design_pi(fc, g36)
        m = metrics(kp, ki, g36, 1)
        j = jitter_real_tf(fc)
        print(f"fc={fc/1e3:.0f}k Kp={kp:.3f} Ki={ki:.4f} "
              f"PM={m['pm_deg']:.1f} peak={m['peak_db']:.2f}dB"
              f"@{m['peak_f_hz']/1e3:.0f}k NBW={m['nbw_hz']/1e3:.0f}k "
              f"jitter tdc/dco/quant/total="
              f"{j['tdc_fs']:.1f}/{j['dco_fs']:.1f}/"
              f"{j['quant_fs']:.1f}/{j['total_fs']:.1f} fs")
    kp, ki = design_pi(771e3, g36)
    print("\ncarrier extremes, fc=771k design, unnormalized vs "
          "gain-scheduled x(3.6/f0)^2:")
    for f0 in (2.4e9, 3.6e9, 5.0e9):
        g = plant_gain_ps(step_at(f0), f0)
        s = (3.6e9 / f0) ** 2
        print(f"f0={f0/1e9:.1f}GHz unnorm={metrics(kp, ki, g, 1)}")
        print(f"f0={f0/1e9:.1f}GHz norm  ={metrics(kp*s, ki*s, g, 1)}")
    print("\nlatency sensitivity @fc=771k:",
          [(d, round(metrics(kp, ki, g36, d)['pm_deg'], 1),
            round(metrics(kp, ki, g36, d)['peak_db'], 2))
           for d in (0, 1, 2, 3)])
