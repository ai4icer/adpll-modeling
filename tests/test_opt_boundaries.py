#!/usr/bin/env python3
"""Tests for DTC drift-headroom, discrete spur-folding, and band-parity boundaries.

All checks verify internal mathematical consistency and behavioral-model
boundary behavior (not silicon measurements).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from dsm_spur_model import fold_tone_hz, simulate_residual, spur_margin_report
from dtc_cal_model import (
    BETA_SPUR_BUDGET,
    calibration_design_summary,
    critical_dither_ps,
    max_drift_rate_per_s,
    simulate_cal,
    stall_beta,
)
from noise_model import NoiseConfig
from ref_bandwidth_model import band_comparison_table


class TestDtcCalibrationBudget(unittest.TestCase):
    def test_critical_dither_and_drift_budget_boundaries(self):
        self.assertAlmostEqual(critical_dither_ps(dt_ps=1.0, min_ratio=0.25), 0.25)
        ok = max_drift_rate_per_s(mu=1e-3, sigma_w_ps=0.3)
        self.assertTrue(ok["feasible"])
        self.assertLess(ok["beta_rms"], BETA_SPUR_BUDGET)
        self.assertAlmostEqual(
            math.hypot(ok["beta_rms"], ok["drift_budget"]),
            BETA_SPUR_BUDGET,
            delta=1e-12,
        )
        # Re-evaluating calibration summary at 99% of r_max stays within spur budget.
        s = calibration_design_summary(
            mu=1e-3, sigma_w_ps=0.3, drift_per_s=0.99 * ok["max_drift_per_s"]
        )
        self.assertTrue(s["meets_spur_budget"])
        self.assertTrue(s["breakthrough_likely"])
        self.assertLess(s["residual_spur_dbc"], -59.5)

        # Excessive LMS step size pushes random estimation noise past BETA_SPUR_BUDGET.
        too_fast = max_drift_rate_per_s(mu=1.0, sigma_w_ps=0.5)
        self.assertFalse(too_fast["feasible"])
        self.assertEqual(too_fast["max_drift_per_s"], 0.0)

    def test_summary_conservative_in_undithered_stall(self):
        s_stall = calibration_design_summary(mu=1e-3, sigma_w_ps=0.0)
        mc_stall = simulate_cal(sigma_ps=0.0, n=120_000)
        self.assertFalse(s_stall["breakthrough_likely"])
        self.assertFalse(s_stall["meets_spur_budget"])
        self.assertAlmostEqual(s_stall["effective_beta_rms"], stall_beta(), delta=1e-6)
        self.assertGreater(mc_stall["beta_err_rms_tail"], 0.8 * stall_beta())

    def test_domain_guards(self):
        for bad in (0.0, -1.0, math.nan, math.inf):
            with self.assertRaises(ValueError):
                critical_dither_ps(dt_ps=bad)
            with self.assertRaises(ValueError):
                max_drift_rate_per_s(mu=bad)
        with self.assertRaises(ValueError):
            calibration_design_summary(alpha=0.0)
        with self.assertRaises(ValueError):
            calibration_design_summary(alpha=1.0)


class TestDsmSpurMarginAndBandParity(unittest.TestCase):
    def test_discrete_folding_and_bessel_saturation_check(self):
        self.assertAlmostEqual(fold_tone_hz(32e6, f_ref=40e6), 8e6, delta=1e-6)
        rep = spur_margin_report(alpha=0.4, beta=0.005, harmonics=(1, 2, 3))
        tones = {t["harmonic"]: t for t in rep["tones"]}
        self.assertEqual(len(tones), 3)
        # 2 * 0.4 * 40 MHz = 32 MHz folds back to 8 MHz; 3 * 0.4 * 40 MHz = 48 MHz -> 8 MHz
        self.assertAlmostEqual(tones[1]["folded_offset_hz"], 16e6, delta=1.0)
        self.assertAlmostEqual(tones[2]["folded_offset_hz"], 8e6, delta=1.0)
        self.assertAlmostEqual(tones[3]["folded_offset_hz"], 8e6, delta=1.0)
        self.assertTrue(rep["small_angle_valid"])

        # Large beta breaks small-angle assumption and flags Bessel deviation
        rep_large = spur_margin_report(alpha=0.001, beta=0.25, harmonics=(1,))
        self.assertFalse(rep_large["small_angle_valid"])
        self.assertLess(rep_large["peak_bessel_dbc"], rep_large["peak_spur_dbc"])

        # In-band small-beta fundamental matches time-domain FFT peak spur within 1.5 dB
        rep_fft = spur_margin_report(alpha=0.001, beta=0.01, harmonics=(1,))
        sim = simulate_residual(alpha=0.001, beta=0.01, n=16384)
        self.assertAlmostEqual(rep_fft["peak_spur_dbc"], sim["spur_dbc"], delta=1.5)

    def test_band_comparison_monotonic_jitter(self):
        rows = band_comparison_table(ref="good", dco="lc")
        self.assertEqual(len(rows), 3)
        self.assertGreater(rows[0]["jitter_opt_fs"], rows[1]["jitter_opt_fs"])
        self.assertGreater(rows[1]["jitter_opt_fs"], rows[2]["jitter_opt_fs"])
        # Narrower low-frequency cut lets higher low-frequency VCO weight pull optimal fc up
        self.assertGreaterEqual(rows[2]["fc_opt_hz"], rows[0]["fc_opt_hz"] - 5e3)

    def test_band_comparison_guards(self):
        with self.assertRaises(ValueError):
            band_comparison_table(bands=(("bad", 100.0, 30e6),))  # > f_ref/2
        with self.assertRaises(ValueError):
            spur_margin_report(alpha=0.1, beta=0.01, harmonics=())


if __name__ == "__main__":
    unittest.main()
