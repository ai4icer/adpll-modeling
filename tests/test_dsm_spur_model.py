#!/usr/bin/env python3
"""Guards for src/dsm_spur_model.py (Day 6 fractional spur / DTC budget).

Out-of-domain inputs used to fail deep (math domain error, division by
zero in the harmonic loop, FFT of an empty tail) or, worse, silently
alias: alpha=2 simulated as a different fractional ratio, a negative
DSM order inverted the noise shaping, and a NaN spur target returned a
NaN beta budget.  Headline numbers must stay put.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from dsm_spur_model import (beta_for_spur, shaped_quant_jitter,
                            simulate_residual, spur_dbc)


class TestDsmSpurGuards(unittest.TestCase):
    def test_headline_numbers_unchanged(self):
        off, dbc = spur_dbc(0.001, 0.01)[0]
        self.assertAlmostEqual(off, 40e3, delta=1.0)
        self.assertAlmostEqual(dbc, -39.8, delta=0.5)
        self.assertAlmostEqual(beta_for_spur(-60, 0.001), 0.001,
                               delta=0.0002)
        self.assertAlmostEqual(shaped_quant_jitter(0)["quant_fs"], 49.6,
                               delta=0.5)
        self.assertEqual(spur_dbc(0.0, 0.01), [(0.0, -300.0)])
        self.assertEqual(spur_dbc(0.01, 0.0), [(0.0, -300.0)])

    def test_alpha_domain(self):
        for bad in (-0.1, 1.0, 1.5, math.nan, math.inf, True):
            with self.assertRaises(ValueError):
                spur_dbc(bad, 0.01)
            with self.assertRaises(ValueError):
                beta_for_spur(-60, bad)
            with self.assertRaises(ValueError):
                simulate_residual(alpha=bad, n=10)

    def test_beta_and_harmonics(self):
        with self.assertRaises(ValueError):
            spur_dbc(0.01, -0.01)
        with self.assertRaises(ValueError):
            spur_dbc(0.01, math.nan)
        for bad_h in ((0,), (-1,), (1.5,), (True,)):
            with self.assertRaises(ValueError):
                spur_dbc(0.01, 0.01, harmonics=bad_h)
        # Harmonics past Nyquist are still dropped, not an error.
        self.assertEqual(spur_dbc(0.4, 0.01, harmonics=(1, 2))[0][0],
                         0.4 * 40e6)

    def test_beta_for_spur_target(self):
        for bad in (math.nan, math.inf, 3.0):
            with self.assertRaises(ValueError):
                beta_for_spur(bad, 0.001)

    def test_order_domain(self):
        for bad in (-1, 1.5, True, "1"):
            with self.assertRaises(ValueError):
                shaped_quant_jitter(bad)

    def test_simulate_residual_domain(self):
        for kw in (dict(dt_ps=0.0), dict(dt_ps=-1.0), dict(beta=-0.1),
                   dict(dither_ps=-1.0), dict(ref_sigma_ps=math.nan),
                   dict(dco_sigma_ps=-1.0), dict(dco_dsm_order=2),
                   dict(n=0), dict(n=1), dict(n=100.5), dict(fc=0.0)):
            with self.assertRaises(ValueError):
                simulate_residual(n=100, **kw) if "n" not in kw else \
                    simulate_residual(**kw)


if __name__ == "__main__":
    unittest.main()
