#!/usr/bin/env python3
"""Day 2 TDC-model guards: nonsense inputs fail fast.

Negative resolution used to square away in the phase-noise floor,
a negative spur amplitude silently returned the -300 dBc floor, an
unknown INL shape with peak 0 silently meant "ideal", and non
power-of-two FFT lengths crashed deep inside the butterfly. All of
these now raise ValueError with the offending parameter named.
Headline numbers are unchanged (pinned in test_models.py).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from tdc_model import (TDC, fft, inl_profile, largest_tone, n_codes_for,
                       periodogram_psd, spur_dbc_from_time_error,
                       tdc_jitter_contrib_fs, tdc_phase_noise_dbc_hz)

F_REF = 40e6
F_OUT = 3.6e9


class TestTheoryGuards(unittest.TestCase):
    def test_negative_resolution_not_squared_away(self):
        with self.assertRaises(ValueError):
            tdc_phase_noise_dbc_hz(-1.0, F_OUT, F_REF)
        with self.assertRaises(ValueError):
            tdc_phase_noise_dbc_hz(1.0, F_OUT, 0.0)
        with self.assertRaises(ValueError):
            tdc_jitter_contrib_fs(1.0, -1e5, F_REF)
        self.assertEqual(tdc_jitter_contrib_fs(1.0, 0.0, F_REF), 0.0)

    def test_spur_amplitude_sign(self):
        with self.assertRaises(ValueError):
            spur_dbc_from_time_error(-1.0, F_OUT)
        self.assertEqual(spur_dbc_from_time_error(0.0, F_OUT), -300.0)
        # Sinusoidal 1 ps amplitude at 3.6 GHz: 20log10(beta/2).
        self.assertAlmostEqual(spur_dbc_from_time_error(1.0, F_OUT),
                               -38.93, delta=0.05)

    def test_n_codes_for_validates(self):
        self.assertEqual(n_codes_for(1.0, F_OUT), 278)
        for bad in ((0.0, F_OUT), (1.0, -F_OUT), (math.inf, F_OUT)):
            with self.assertRaises(ValueError, msg=str(bad)):
                n_codes_for(*bad)


class TestInlAndTdcGuards(unittest.TestCase):
    def test_unknown_shape_rejected_even_at_zero_peak(self):
        with self.assertRaises(ValueError):
            inl_profile(16, "bogus", 0.0)
        with self.assertRaises(ValueError):
            inl_profile(1, "random", sigma_dnl=0.1)
        with self.assertRaises(ValueError):
            inl_profile(16, "bow", -0.5)
        self.assertEqual(inl_profile(4, "ideal"), [0.0] * 4)
        bow = inl_profile(5, "bow", 0.5)
        self.assertAlmostEqual(max(bow), 0.5)

    def test_tdc_config_validated(self):
        for kwargs in ({"dt_res_ps": -1.0},
                       {"n_codes": 1},
                       {"n_codes": 8, "inl": [0.0] * 7},
                       {"n_codes": 8, "inl": [math.nan] * 8},
                       {"gain_err": -1.0},
                       {"offset_lsb": math.inf}):
            with self.assertRaises(ValueError, msg=str(kwargs)):
                TDC(**kwargs)
        tdc = TDC(1.0, 8)
        with self.assertRaises(ValueError):
            tdc.quantize(math.nan)
        code, recon, err = tdc.quantize(0.4)
        self.assertEqual((code, recon), (4, 0.0))
        self.assertAlmostEqual(err, -0.4)


class TestSpectralGuards(unittest.TestCase):
    def test_fft_length_must_be_power_of_two(self):
        with self.assertRaises(ValueError):
            fft([1.0, 2.0, 3.0])
        with self.assertRaises(ValueError):
            fft([])
        self.assertEqual(fft([1.0]), [1.0 + 0.0j])

    def test_periodogram_and_tone_guards(self):
        with self.assertRaises(ValueError):
            periodogram_psd([0.0] * 3, F_REF)
        with self.assertRaises(ValueError):
            periodogram_psd([0.0] * 8, -F_REF)
        with self.assertRaises(ValueError):
            largest_tone([1.0, 2.0])
        tone = [math.sin(2 * math.pi * 3 * k / 64) for k in range(64)]
        bin_k, amp, frac = largest_tone(tone)
        self.assertEqual(bin_k, 3)
        self.assertAlmostEqual(amp, 1.0, delta=0.01)
        self.assertGreater(frac, 0.99)


if __name__ == "__main__":
    unittest.main()
