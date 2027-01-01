#!/usr/bin/env python3
"""Tests for the reference-tier / optimal-bandwidth cross-check.

Pins the brick-wall identity (minimum at the PSD crossing), the
closed-form brick-wall integral against a numeric integral of the
source PSDs, and the tier table anchors.  All numbers are
behavioral-model values (100 Hz-20 MHz integration), not silicon.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from noise_model import NoiseConfig, jitter, source_psd
from ref_bandwidth_model import (bandwidth_row, bandwidth_table,
                                 brickwall_jitter_fs, psd_crossing_hz)


class TestCrossing(unittest.TestCase):
    def test_crossing_equalizes_psds(self):
        cfg = NoiseConfig(ref="good", dco="lc")
        fx = psd_crossing_hz(cfg)
        self.assertAlmostEqual(fx / 1e3, 503, delta=3)
        s = source_psd(cfg, fx)
        ratio_db = 10 * math.log10((s["ref"] + s["tdc"])
                                   / (s["dco"] + s["quant"] + s["dlf"]))
        self.assertAlmostEqual(ratio_db, 0.0, delta=0.01)

    def test_noisier_reference_moves_crossing_down(self):
        crosses = [psd_crossing_hz(NoiseConfig(ref="good", dco="lc",
                                               ref_shift_db=shift))
                   for shift in (-3.0, 0.0, 3.0)]
        self.assertTrue(crosses[0] > crosses[1] > crosses[2])

    def test_crossing_guards(self):
        cfg = NoiseConfig()
        for lo, hi in ((1e6, 100.0), (0.0, 1e6), (100.0, math.inf)):
            with self.assertRaises(ValueError):
                psd_crossing_hz(cfg, f_lo=lo, f_hi=hi)


class TestBrickwall(unittest.TestCase):
    def test_closed_form_matches_numeric_integral(self):
        cfg = NoiseConfig(ref="good", dco="lc")
        fc_bw = 600e3
        # numeric: trapezoid of L_in below the wall, L_hp above it
        n = 20000
        lo, hi = math.log10(100.0), math.log10(20e6)
        total = 0.0
        prev = None
        for i in range(n + 1):
            f = 10.0 ** (lo + (hi - lo) * i / n)
            s = source_psd(cfg, f)
            v = (s["ref"] + s["tdc"]) if f < fc_bw else \
                (s["dco"] + s["quant"] + s["dlf"])
            if prev is not None:
                total += 0.5 * (v + prev[1]) * (f - prev[0])
            prev = (f, v)
        numeric_fs = math.sqrt(2.0 * total) \
            / (2.0 * math.pi * cfg.f0) * 1e15
        closed = brickwall_jitter_fs(cfg, fc_bw)["total_fs"]
        self.assertAlmostEqual(closed, numeric_fs,
                               delta=0.005 * numeric_fs)

    def test_brickwall_minimum_at_crossing(self):
        cfg = NoiseConfig(ref="cheap", dco="lc")
        fx = psd_crossing_hz(cfg)
        j0 = brickwall_jitter_fs(cfg, fx)["total_fs"]
        for scale in (0.7, 0.85, 1.18, 1.4):
            self.assertLess(j0, brickwall_jitter_fs(
                cfg, fx * scale)["total_fs"])

    def test_brickwall_underestimates_real_transfer(self):
        # peaking / PI zero / delay: brick wall at 600 kHz is
        # optimistic vs the real transfer functions (183 vs 208 fs)
        cfg = NoiseConfig(ref="good", dco="lc", fc=600e3)
        self.assertAlmostEqual(
            brickwall_jitter_fs(cfg, 600e3)["total_fs"], 183.4,
            delta=0.5)
        self.assertAlmostEqual(jitter(cfg)["total_fs"], 208.5,
                               delta=0.5)

    def test_brickwall_guards(self):
        cfg = NoiseConfig()
        for bad in (50.0, 20e6, -1.0, math.nan):
            with self.assertRaises(ValueError):
                brickwall_jitter_fs(cfg, bad)


class TestBandwidthRow(unittest.TestCase):
    def test_good_lc_anchor(self):
        r = bandwidth_row(NoiseConfig(ref="good", dco="lc"))
        self.assertAlmostEqual(r["fc_cross_hz"] / 1e3, 503, delta=3)
        self.assertAlmostEqual(r["fc_opt_hz"] / 1e3, 558, delta=5)
        self.assertAlmostEqual(r["jitter_opt_fs"], 208.3, delta=0.5)
        self.assertFalse(r["at_cap"])
        self.assertLess(r["penalty_cross_pct"], 0.5)
        self.assertLess(r["penalty_fixed_pct"], 0.5)
        self.assertLess(r["flat1_lo_hz"], 600e3)
        self.assertGreater(r["flat1_hi_hz"], 600e3)

    def test_cheap_lc_crossing_below_optimum(self):
        # noisy reference: real optimum sits well above the crossing
        # (ratio ~0.70) yet the jitter penalty stays under 0.5%
        r = bandwidth_row(NoiseConfig(ref="cheap", dco="lc"))
        self.assertAlmostEqual(r["cross_over_opt"], 0.70, delta=0.03)
        self.assertAlmostEqual(r["jitter_opt_fs"], 630.2, delta=1.0)
        self.assertLess(r["penalty_cross_pct"], 0.5)

    def test_ring_optimum_hits_cap(self):
        r = bandwidth_row(NoiseConfig(ref="good", dco="ring"))
        self.assertTrue(r["at_cap"])
        self.assertTrue(r["cross_above_cap"])
        self.assertIsNone(r["penalty_cross_pct"])
        self.assertAlmostEqual(r["fc_opt_hz"], 2e6, delta=1e3)
        # fixed 600 kHz is far from optimal for the ring preset
        self.assertGreater(r["penalty_fixed_pct"], 50.0)

    def test_row_guards(self):
        cfg = NoiseConfig()
        for kw in ({"fc_cap": 0}, {"fc_cap": 5e3}, {"fc_fixed": -1}):
            with self.assertRaises(ValueError):
                bandwidth_row(cfg, **kw)

    def test_row_guards_name_nyquist_parameter(self):
        # At/above f_ref/2 the error must name fc_cap/fc_fixed, not
        # surface deep inside jitter() as a bare fc complaint.
        cfg = NoiseConfig()          # f_ref = 40 MHz
        for kw, name in (({"fc_cap": 20e6}, "fc_cap"),
                         ({"fc_cap": 100e6}, "fc_cap"),
                         ({"fc_fixed": 30e6}, "fc_fixed"),
                         ({"fc_cap": True}, "fc_cap"),
                         ({"fc_fixed": "600k"}, "fc_fixed")):
            with self.assertRaises(ValueError) as cm:
                bandwidth_row(cfg, **kw)
            self.assertIn(name, str(cm.exception))

    def test_table_selection_guards(self):
        for kw in ({"refs": ()}, {"dcos": ()}, {"refs": "good"},
                   {"dcos": "lc"}, {"refs": ("good", "good")},
                   {"dcos": ("lc", "lc")}):
            with self.assertRaises(ValueError):
                bandwidth_table(**kw)


if __name__ == "__main__":
    unittest.main()
