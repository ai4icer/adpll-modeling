#!/usr/bin/env python3
"""Offline tests for the Day 5 noise-transfer model input guards.

Several nonsense configurations used to return plausible but wrong
jitter instead of failing: a negative TDC resolution squares away in
the floor formula, gain_err=0 silently opens the loop, and delay=-1
is a non-causal advance. Unknown presets surfaced as a bare KeyError
deep inside the integration grid. These tests pin the fail-fast
behaviour and confirm the default headline number is unchanged.
Behavioral model only; nothing here is silicon measurement.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from noise_model import (NoiseConfig, jitter, log_grid, optimal_fc,
                         ref_integral_linear, ref_pn_db)


class TestNoiseConfigValidation(unittest.TestCase):
    def test_defaults_unchanged(self):
        self.assertAlmostEqual(jitter(NoiseConfig())["total_fs"],
                               212.09, delta=0.05)

    def test_nonpositive_physical_parameters_rejected(self):
        for kw in ({"f0": -3.6e9}, {"f0": 0}, {"fc": 0}, {"fc": -800e3},
                   {"dt_ps": -1.0}, {"dt_ps": 0}, {"zero_ratio": 0},
                   {"f_ref": 0}, {"gain_err": 0}, {"gain_err": -1.0},
                   {"dco_corner_scale": 0}, {"step_hz": -10e3},
                   {"pole_hz": 0}, {"dlf_lsb_code": -0.5}):
            with self.assertRaises(ValueError, msg=str(kw)):
                NoiseConfig(**kw)

    def test_nonfinite_parameters_rejected(self):
        for kw in ({"f0": math.inf}, {"fc": math.nan},
                   {"ref_shift_db": math.inf},
                   {"dco_pn_shift_db": math.nan}):
            with self.assertRaises(ValueError, msg=str(kw)):
                NoiseConfig(**kw)

    def test_delay_must_be_nonnegative_integer_cycles(self):
        for bad in (-1, 1.5, True):
            with self.assertRaises(ValueError, msg=repr(bad)):
                NoiseConfig(delay=bad)
        NoiseConfig(delay=0)  # zero pipeline delay is legitimate

    def test_unknown_presets_rejected_with_choices(self):
        with self.assertRaisesRegex(ValueError, "unknown ref preset"):
            NoiseConfig(ref="bogus")
        with self.assertRaisesRegex(ValueError, "unknown dco preset"):
            NoiseConfig(dco="bogus")
        NoiseConfig(ref="none")  # documented off switch still works


class TestBandValidation(unittest.TestCase):
    def test_jitter_band_must_be_ordered(self):
        cfg = NoiseConfig()
        for lo, hi in ((1e6, 100.0), (100.0, 100.0), (0.0, 1e6),
                       (-100.0, 1e6), (100.0, math.inf)):
            with self.assertRaises(ValueError, msg=f"{lo}..{hi}"):
                jitter(cfg, f_lo=lo, f_hi=hi, n_grid=10)

    def test_log_grid_guards(self):
        self.assertEqual(len(log_grid(100.0, 1e6, 10)), 11)
        for args in ((1e6, 100.0, 10), (100.0, 1e6, 0),
                     (100.0, 1e6, -3), (0.0, 1e6, 10)):
            with self.assertRaises(ValueError, msg=str(args)):
                log_grid(*args)

    def test_ref_template_guards(self):
        with self.assertRaises(ValueError):
            ref_pn_db("bogus", 1e3)
        with self.assertRaises(ValueError):
            ref_pn_db("good", 0)
        with self.assertRaises(ValueError):
            ref_integral_linear("good", 1e6, 100.0)

    def test_optimal_fc_range_guard(self):
        with self.assertRaises(ValueError):
            optimal_fc(NoiseConfig(), fc_lo=2e6, fc_hi=10e3)


if __name__ == "__main__":
    unittest.main()
