#!/usr/bin/env python3
"""Delta-sigma modulator (DSM) model for fractional-N division.

The DSM dithers the feedback divider between integer ratios so the
*average* division is N + alpha (0 <= alpha < 1), and shapes the
quantization error of that dithering out of the loop bandwidth:

    Y(z) = alpha + (1 - z^-1)^L * E(z)        L = modulator order

This module provides, in pure standard library:

* ``dsm_sequence`` -- divider-increment sequences for a first-order
  error-feedback modulator (order=1) and a MASH 1-1-1 (order=3).
  The sequence mean converges to alpha; the values are the amount
  added to the integer divider ratio each reference cycle.
* ``shaping_gain_db`` / ``inband_shaped_noise_db`` -- the
  |1 - z^-1|^L noise-shaping transfer and its average power gain
  inside a loop bandwidth, relative to unshaped white quantization
  noise.  This is a *relative* suppression figure: it excludes the
  quantizer variance, the loop transfer function and any
  detector/DTC cancellation, so it is not by itself an output
  phase-noise or spur level in dBc/Hz / dBc.
* ``tone_offset_hz`` / ``peak_tone`` -- fractional-spur tone
  prediction.  A first-order DSM driven by a rational alpha is
  periodic, so its error is not white: it concentrates in tones at
  multiples of f_ref * min(alpha, 1 - alpha).  Near-integer alpha
  (alpha -> 0 or 1) puts that tone at a low offset, inside a
  typical loop bandwidth, where shaping is weakest -- the classic
  near-integer fractional-spur problem.  ``peak_tone`` measures the
  largest non-DC tone of an actual sequence by FFT, in dB relative
  to one divider LSB (sequence domain, before loop transfer).

All numbers are behavioral-model estimates under these stated
assumptions, not silicon measurements.  Run directly for a table.
"""
import cmath
import math

F_REF = 40e6
ORDERS = (1, 3)


def _validate(alpha, order):
    if not 0.0 <= alpha < 1.0:
        raise ValueError(f"alpha must be in [0, 1), got {alpha!r}")
    if order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}, got {order!r}")


def _validate_f_ref(f_ref):
    # A negative f_ref silently flips tone offsets and shaping
    # bands; zero/NaN/inf crash deep in a division or poison every
    # comparison.  Fail fast, naming the parameter.
    if not math.isfinite(f_ref) or f_ref <= 0:
        raise ValueError(f"f_ref must be positive and finite, got {f_ref!r}")


def dsm_sequence(alpha, n, order=3):
    """Divider increments (added to integer N) for ``n`` ref cycles.

    order=1: first-order error feedback, values in {0, 1}.
    order=3: MASH 1-1-1, values in [-3, 4]; the wider swing is the
    price of third-order shaping and matters for divider/DTC range.
    Deterministic: accumulators start at zero.
    """
    _validate(alpha, order)
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError(f"n must be an integer >= 1, got {n!r}")
    seq = []
    if order == 1:
        acc = 0.0
        for _ in range(n):
            acc += alpha
            y = math.floor(acc)
            acc -= y
            seq.append(y)
        return seq
    # MASH 1-1-1: three first-order stages, error of each feeds the
    # next; outputs combined with (1-z^-1) and (1-z^-1)^2 so the
    # first two stages' errors cancel, leaving (1-z^-1)^3 shaping.
    acc = [0.0, 0.0, 0.0]
    y2_prev = 0
    y3_prev = y3_prev2 = 0
    for _ in range(n):
        x = alpha
        ys = []
        for stage in range(3):
            acc[stage] += x
            y = math.floor(acc[stage])
            acc[stage] -= y
            ys.append(y)
            x = acc[stage]  # quantization error feeds next stage
        y1, y2, y3 = ys
        seq.append(y1 + (y2 - y2_prev)
                   + (y3 - 2 * y3_prev + y3_prev2))
        y2_prev = y2
        y3_prev2, y3_prev = y3_prev, y3
    return seq


def shaping_gain_db(order, f_hz, f_ref=F_REF):
    """|1 - z^-1|^L shaping gain (dB) at offset ``f_hz``.

    0 dB means the quantization error passes unattenuated at that
    offset; negative values are suppression.  At f_ref/2 the gain
    is +6.02*L dB -- the shaped noise piles up at high offsets,
    where the loop must reject it.
    """
    if order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}, got {order!r}")
    _validate_f_ref(f_ref)
    if not 0.0 <= f_hz <= f_ref / 2:
        raise ValueError(f"f_hz must be in [0, f_ref/2], got {f_hz!r}")
    mag = abs(2.0 * math.sin(math.pi * f_hz / f_ref))
    if mag == 0.0:
        return -math.inf
    return 20.0 * order * math.log10(mag)


def inband_shaped_noise_db(order, f_bw_hz, f_ref=F_REF):
    """Average shaped-noise power gain inside [0, f_bw], in dB.

    Relative to unshaped white quantization noise of the same total
    variance.  Numerical (Simpson) integral of |2 sin(pi f/f_ref)|^2L
    over the band, divided by the bandwidth.  Excludes loop transfer
    and quantizer variance -- see module docstring.
    """
    if order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}, got {order!r}")
    _validate_f_ref(f_ref)
    if not 0.0 < f_bw_hz <= f_ref / 2:
        raise ValueError(f"f_bw_hz must be in (0, f_ref/2], got {f_bw_hz!r}")
    steps = 2000  # even, for Simpson
    h = f_bw_hz / steps

    def power(f):
        return abs(2.0 * math.sin(math.pi * f / f_ref)) ** (2 * order)

    total = power(0.0) + power(f_bw_hz)
    for i in range(1, steps):
        total += (4.0 if i % 2 else 2.0) * power(i * h)
    avg = total * h / 3.0 / f_bw_hz
    return 10.0 * math.log10(avg)


def tone_offset_hz(alpha, f_ref=F_REF):
    """Fundamental fractional-tone offset for a first-order DSM.

    Tones sit at multiples of f_ref * min(alpha, 1 - alpha); alpha
    near 0 or 1 (near-integer division) puts the fundamental at a
    low offset.  Returns 0 for integer division (alpha = 0).
    """
    if not 0.0 <= alpha < 1.0:
        raise ValueError(f"alpha must be in [0, 1), got {alpha!r}")
    _validate_f_ref(f_ref)
    return f_ref * min(alpha, 1.0 - alpha)


def _fft(values):
    """Iterative radix-2 FFT; len(values) must be a power of two."""
    n = len(values)
    j = 0
    a = list(values)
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
        ang = -2j * math.pi / length
        wlen = cmath.exp(ang)
        for i in range(0, n, length):
            w = 1 + 0j
            for k in range(length // 2):
                u = a[i + k]
                v = a[i + k + length // 2] * w
                a[i + k] = u + v
                a[i + k + length // 2] = u - v
                w *= wlen
        length *= 2
    return a


def peak_tone(seq, f_ref=F_REF, f_max_hz=None):
    """Largest non-DC tone of a divider sequence up to ``f_max_hz``.

    Returns (offset_hz, level_db) with the level in dB relative to
    one divider LSB (a full-scale sine of amplitude 1 LSB reads
    0 dB), measured on the largest power-of-two prefix of ``seq``
    with no window -- exact for the periodic sequences a rational
    alpha produces when the period divides the FFT length, and
    approximate (spectral leakage) otherwise.  Pass ``f_max_hz``
    near the loop bandwidth for fractional-spur work: over the full
    Nyquist band the peak is just the shaped-noise pile-up near
    f_ref/2, not a spur.  Sequence domain: apply the loop transfer
    before quoting an output spur.
    """
    _validate_f_ref(f_ref)
    if any(not math.isfinite(v) for v in seq):
        # A NaN sample makes every FFT bin NaN, no bin ever beats
        # the initial best, and the failure surfaces as a None
        # arithmetic crash far from the bad input.
        raise ValueError("seq samples must all be finite")
    if f_max_hz is None:
        f_max_hz = f_ref / 2
    if not 0.0 < f_max_hz <= f_ref / 2:
        raise ValueError(
            f"f_max_hz must be in (0, f_ref/2], got {f_max_hz!r}")
    n = 1
    while n * 2 <= len(seq):
        n *= 2
    if n < 4:
        raise ValueError("need at least 4 sequence samples")
    spectrum = _fft([complex(v, 0.0) for v in seq[:n]])
    best_bin, best_mag = None, -1.0
    k_max = max(1, int(f_max_hz / f_ref * n))
    for k in range(1, k_max + 1):
        mag = abs(spectrum[k])
        if mag > best_mag:
            best_bin, best_mag = k, mag
    # Sine amplitude from a single FFT bin (x2 except at Nyquist).
    amp = best_mag / n if best_bin == n // 2 else 2.0 * best_mag / n
    level_db = 20.0 * math.log10(amp) if amp > 0 else -math.inf
    return best_bin * f_ref / n, level_db


def main():
    print("== DSM noise shaping (f_ref = 40 MHz, sequence domain) ==")
    for f_bw in (100e3, 600e3, 1e6):
        print(f"in-band shaped-noise gain, BW={f_bw/1e3:.0f} kHz: "
              f"order-1 {inband_shaped_noise_db(1, f_bw):6.1f} dB   "
              f"MASH 1-1-1 {inband_shaped_noise_db(3, f_bw):6.1f} dB"
              "  (rel. unshaped white, excl. loop transfer)")
    print("\n== Fractional tones (8192-cycle sequences) ==")
    for alpha in (0.25, 0.1, 0.01, 0.99):
        for order in ORDERS:
            seq = dsm_sequence(alpha, 8192, order=order)
            off, lvl = peak_tone(seq, f_max_hz=1e6)
            mean = sum(seq) / len(seq)
            tone = (f"{off/1e3:7.1f} kHz at {lvl:6.1f} dB/LSB"
                    if lvl > -math.inf else "none in band")
            print(f"alpha={alpha:<5} order={order}  mean={mean:.5f}  "
                  f"range=[{min(seq)}, {max(seq)}]  "
                  f"peak tone <=1 MHz {tone}"
                  f"  (1st-order tone grid "
                  f"{tone_offset_hz(alpha)/1e3:.1f} kHz)")
    print("\nNear-integer alpha (0.01 / 0.99) puts the tone grid at "
          "400 kHz,\ninside a ~600 kHz loop bandwidth, where shaping "
          "is weakest.")


if __name__ == "__main__":
    main()
