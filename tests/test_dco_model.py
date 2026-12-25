#!/usr/bin/env python3
"""Day 3 DCO-model guards: nonsense inputs fail fast.

A negative frequency step used to square away in the quantization
formulas, a negative flicker corner quietly reshaped the Leeson
spectrum, a NaN offset returned NaN phase noise, the numeric jitter
integral with n=0 returned exactly zero, and a tuning position
outside [-1, 1] could drive KDCO negative.  All of these now raise
ValueError with the offending parameter named.  Preset numbers are
unchanged (pinned in test_models.py).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from dco_model import (DCOParams, LC_PRESET, code_of_freq, freq_of_code,
                       integrated_jitter_numeric_s, integrated_jitter_s,
                       kdco_at, optimal_bw, pn_components_db, pn_db,
                       quant_jitter_s, step_at_freq, tdc_floor_db,
                       tdc_jitter_s, with_f0)


class TestParamsGuards(unittest.TestCase):
    def test_nonsense_params_rejected(self):
        for kwargs in ({"f0": 0.0}, {"f0": -3.6e9},
                       {"freq_step": -10e3}, {"freq_step": 0.0},
                       {"kdco_hz_per_lsb": -10e3},
                       {"f_corner": -300e3},
                       {"pn_1mhz_db": math.nan},
                       {"floor_db": math.inf},
                       {"kdco_nonlin": -1.0},
                       {"kdco_nonlin": -1.5}):
            with self.assertRaises(ValueError, msg=str(kwargs)):
                DCOParams(**kwargs)

    def test_zero_corner_is_legitimate(self):
        # Pure 1/f^2 + floor (no flicker upconversion) stays allowed,
        # and the flicker component reports -inf rather than crashing.
        p = DCOParams(f_corner=0.0)
        self.assertEqual(pn_components_db(p, 1e6)["flicker_db"], -math.inf)
        self.assertTrue(math.isfinite(pn_db(p, 1e6)))


class TestSpectrumGuards(unittest.TestCase):
    def test_bad_offsets_rejected(self):
        for f_off in (0.0, -1e6, math.nan, math.inf):
            with self.assertRaises(ValueError, msg=str(f_off)):
                pn_db(LC_PRESET, f_off)
            with self.assertRaises(ValueError, msg=str(f_off)):
                pn_components_db(LC_PRESET, f_off)

    def test_numeric_integral_guards_and_agreement(self):
        with self.assertRaises(ValueError):
            integrated_jitter_numeric_s(LC_PRESET, 300e3, n=0)
        with self.assertRaises(ValueError):
            integrated_jitter_numeric_s(LC_PRESET, 300e3, n=2.5)
        with self.assertRaises(ValueError):
            integrated_jitter_numeric_s(LC_PRESET, 40e6, 300e3)
        analytic = integrated_jitter_s(LC_PRESET, 300e3)
        numeric = integrated_jitter_numeric_s(LC_PRESET, 300e3)
        self.assertAlmostEqual(numeric / analytic, 1.0, delta=1e-3)


class TestQuantAndTdcGuards(unittest.TestCase):
    def test_quant_bandwidth_bounded_by_nyquist(self):
        with self.assertRaises(ValueError):
            quant_jitter_s(LC_PRESET, 30e6)          # > f_ref/2
        with self.assertRaises(ValueError):
            quant_jitter_s(LC_PRESET, -300e3)
        # Exactly at Nyquist the brick-wall integral is empty: zero.
        self.assertEqual(quant_jitter_s(LC_PRESET, 20e6), 0.0)

    def test_negative_dt_not_squared_away(self):
        with self.assertRaises(ValueError):
            tdc_jitter_s(3.6e9, 300e3, dt=-1e-12)
        with self.assertRaises(ValueError):
            tdc_floor_db(3.6e9, dt=0.0)
        self.assertEqual(tdc_jitter_s(3.6e9, 0.0), 0.0)

    def test_optimal_bw_range_guards(self):
        with self.assertRaises(ValueError):
            optimal_bw(LC_PRESET, bw_lo=2e6, bw_hi=10e3)
        with self.assertRaises(ValueError):
            optimal_bw(LC_PRESET, bw_hi=40e6)        # >= f_ref
        with self.assertRaises(ValueError):
            optimal_bw(LC_PRESET, bw_hi=30e6, include_quant=True)


class TestTuningCurveGuards(unittest.TestCase):
    def test_kdco_position_range(self):
        p = DCOParams(kdco_nonlin=0.5)
        self.assertGreater(kdco_at(p, 0.0), kdco_at(p, 1.0))
        for x in (-1.5, 2.0, math.nan):
            with self.assertRaises(ValueError, msg=str(x)):
                kdco_at(p, x)

    def test_frequency_sign_and_roundtrip(self):
        with self.assertRaises(ValueError):
            code_of_freq(LC_PRESET, -3.6e9)
        with self.assertRaises(ValueError):
            step_at_freq(LC_PRESET, 0.0)
        with self.assertRaises(ValueError):
            with_f0(LC_PRESET, -2.4e9)
        code = code_of_freq(LC_PRESET, 3.7e9)
        self.assertAlmostEqual(freq_of_code(LC_PRESET, code), 3.7e9,
                               delta=1.0)


if __name__ == "__main__":
    unittest.main()
