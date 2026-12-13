"""Day 4 prep: discrete-time PI loop filter design for the ADPLL model.

Normalization (same as adpll_rnm.sv): phase error in ps (time units),
TDC output in 1 ps LSBs, DLF output in DCO codes, one update per
reference cycle. Plant: one DCO code (freq step df) drifts the time
error by g = df/f0 * Tref[ps] per sample, so loop gain scales as
df/f0 ~ f0^2 under the cubic capacitor law (df ~ f0^3), i.e. a 4.3x
span over 2.4-5 GHz, not the 9x step span alone.

Open loop: L(z) = (Kp + Ki/(1-z^-1)) * g/(1-z^-1) * z^-delay.
Pure standard library; run directly to print the design table.
"""
import cmath
import math

F_REF = 40e6


def plant_gain_ps(step_hz: float, f0: float, f_ref: float = F_REF) -> float:
    """Time-error drift per DCO code per ref sample, in ps."""
    return step_hz / f0 / f_ref * 1e12


def step_at(f0: float, f_nom: float = 3.6e9, step_nom: float = 10e3) -> float:
    """Cubic-law DCO step at carrier f0 (Day 3 result)."""
    return step_nom * (f0 / f_nom) ** 3


def open_loop(f: float, kp: float, ki: float, g: float,
              delay: int = 1, f_ref: float = F_REF) -> complex:
    z = cmath.exp(2j * math.pi * f / f_ref)
    d = 1 - z ** -1
    return (kp + ki / d) * g / d * z ** -delay


def design_pi(fc: float, g: float, zero_ratio: float = 4.0,
              f_ref: float = F_REF) -> tuple:
    """Kp, Ki for crossover fc with PI zero at fc/zero_ratio.

    Ki/Kp = 2*pi*fz/f_ref (discrete integrator approx); Kp solved
    exactly for |L(fc)| = 1 (delay does not affect magnitude).
    """
    r = 2 * math.pi * (fc / zero_ratio) / f_ref
    z = cmath.exp(2j * math.pi * fc / f_ref)
    d = 1 - z ** -1
    kp = abs(d) / (g * abs(1 + r / d))
    return kp, kp * r


def metrics(kp: float, ki: float, g: float, delay: int = 1,
            f_ref: float = F_REF) -> dict:
    """Crossover, phase margin, closed-loop peaking, noise bandwidth."""
    cross = None
    prev = None
    for i in range(4500):
        f = 10 ** (3 + i * 0.001)
        m = abs(open_loop(f, kp, ki, g, delay, f_ref))
        if prev and prev[1] >= 1 >= m:
            cross = f
            break
        prev = (f, m)
    pm = None
    if cross:
        pm = 180 + math.degrees(cmath.phase(
            open_loop(cross, kp, ki, g, delay, f_ref)))
    peak = peak_f = nbw = 0.0
    prev_f = prev_v = None
    n = 20000
    for i in range(n + 1):
        f = 10 ** (2 + i * (math.log10(f_ref / 2) - 2) / n)
        h = open_loop(f, kp, ki, g, delay, f_ref)
        h = h / (1 + h)
        v = abs(h) ** 2
        if abs(h) > peak:
            peak, peak_f = abs(h), f
        if prev_f is not None:
            nbw += 0.5 * (v + prev_v) * (f - prev_f)
        prev_f, prev_v = f, v
    return {"fc_hz": cross, "pm_deg": pm,
            "peak_db": 20 * math.log10(peak), "peak_f_hz": peak_f,
            "nbw_hz": nbw}


def jitter_real_tf(fc: float, f0: float = 3.6e9, zero_ratio: float = 4.0,
                   delay: int = 1) -> dict:
    """RMS jitter (fs) with real loop TF instead of brick wall.

    TDC floor through low-pass L/(1+L); DCO phase noise and unshaped
    freq-quant noise through high-pass 1/(1+L). No reference noise,
    no DSM shaping. Integrated 100 Hz..f_ref/2 on a log grid.
    """
    from dco_model import DCOParams, pn_linear, tdc_floor_db
    p = DCOParams(f0=f0)
    g = plant_gain_ps(step_at(f0), f0)
    kp, ki = design_pi(fc, g, zero_ratio)
    l_tdc = 10 ** (tdc_floor_db(f0) / 10)
    s_f = (p.freq_step ** 2 / 12) / (F_REF / 2)
    totals = [0.0, 0.0, 0.0]
    prev = None
    n = 4000
    for i in range(n + 1):
        f = 10 ** (2 + i * (math.log10(F_REF / 2) - 2) / n)
        loop = open_loop(f, kp, ki, g, delay)
        hlp = abs(loop / (1 + loop)) ** 2
        hhp = abs(1 / (1 + loop)) ** 2
        vals = (l_tdc * hlp, pn_linear(p, f) * hhp,
                s_f / (2 * f * f) * hhp)
        if prev:
            df = f - prev[0]
            for j in range(3):
                totals[j] += 0.5 * (vals[j] + prev[1][j]) * df
        prev = (f, vals)
    conv = lambda x: math.sqrt(2 * x) / (2 * math.pi * f0) * 1e15
    tdc, dco, quant = (conv(t) for t in totals)
    return {"kp": kp, "ki": ki, "tdc_fs": tdc, "dco_fs": dco,
            "quant_fs": quant,
            "total_fs": math.sqrt(tdc ** 2 + dco ** 2 + quant ** 2)}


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
