#!/usr/bin/env python3
"""Guards for dsm_model input validation + headline shaping numbers."""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import dsm_model as d  # noqa: E402


class TestDsmGuards(unittest.TestCase):
    def test_bad_f_ref_rejected_everywhere(self):
        for bad in (0, -40e6, math.nan, math.inf):
            with self.assertRaises(ValueError):
                d.tone_offset_hz(0.25, f_ref=bad)
            with self.assertRaises(ValueError):
                d.shaping_gain_db(1, 1e6, f_ref=bad)
            with self.assertRaises(ValueError):
                d.inband_shaped_noise_db(3, 600e3, f_ref=bad)
            with self.assertRaises(ValueError):
                d.peak_tone([0, 1, 0, 1], f_ref=bad)

    def test_non_integer_n_rejected(self):
        for bad in (10.5, True, 0, -4):
            with self.assertRaises(ValueError):
                d.dsm_sequence(0.25, bad)

    def test_non_finite_sequence_rejected(self):
        with self.assertRaises(ValueError):
            d.peak_tone([0, 1, math.nan, 1] * 4)
        with self.assertRaises(ValueError):
            d.peak_tone([0, 1, math.inf, 1] * 4)

    def test_headline_numbers_unchanged(self):
        self.assertAlmostEqual(d.inband_shaped_noise_db(3, 600e3), -70.0,
                               delta=0.2)
        self.assertAlmostEqual(d.inband_shaped_noise_db(1, 600e3), -25.3,
                               delta=0.2)
        seq = d.dsm_sequence(0.01, 8192, order=1)
        off, lvl = d.peak_tone(seq, f_max_hz=1e6)
        self.assertAlmostEqual(off, 400e3, delta=5e3)
        self.assertAlmostEqual(lvl, -34.2, delta=0.5)
        self.assertAlmostEqual(sum(d.dsm_sequence(0.25, 4096)) / 4096,
                               0.25, delta=0.01)


if __name__ == "__main__":
    unittest.main()
