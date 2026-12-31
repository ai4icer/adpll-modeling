#!/usr/bin/env python3
"""Regression tests for the background DTC LMS calibration model.

Pins the analytic anchors (tau, steady-state variance, dead-zone stall
bound, drift lag) and the Monte Carlo headline: with sigma_w = 0.3 ps
observation noise the calibration breaks through the TDC dead zone and
holds beta_rms far below the 0.1% (-60 dBc) spur budget, while with
no dither it stalls at dt/T_DCO = 0.36% (-48.7 dBc).  All values are
behavioral-model estimates under the assumptions in
src/dtc_cal_model.py, not silicon measurement.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from dtc_cal_model import (beta_rms_analytic, drift_lag, mu_for_beta_rms,
                           simulate_cal, spur_from_beta_rms, stall_beta,
                           tau_cycles)


class TestAnalytic(unittest.TestCase):
    def test_tau(self):
        self.assertAlmostEqual(tau_cycles(1e-3), 12_000.0)
        with self.assertRaises(ValueError):
            tau_cycles(0.0)

    def test_stall_bound_above_spur_budget(self):
        # dt/T_DCO = 0.36% > 0.1% budget: undithered LMS cannot reach
        # -60 dBc; spur at the stall bound is about -48.7 dBc.
        self.assertAlmostEqual(stall_beta(), 0.0036, places=4)
        self.assertAlmostEqual(spur_from_beta_rms(0.001, stall_beta()),
                               -48.7, delta=0.3)

    def test_beta_rms_and_inverse(self):
        rms = beta_rms_analytic(1e-3, 0.3)
        self.assertAlmostEqual(rms * 100, 0.0034, delta=0.0005)
        self.assertAlmostEqual(mu_for_beta_rms(rms, 0.3), 1e-3, places=6)

    def test_drift_lag_negligible(self):
        # Even 36%/h drift lags by only 3e-8 at mu = 1e-3.
        self.assertAlmostEqual(drift_lag(1e-4, 1e-3), 3e-8, delta=1e-9)


class TestMonteCarlo(unittest.TestCase):
    def test_undithered_stalls(self):
        r = simulate_cal(sigma_ps=0.0, n=200_000)
        self.assertAlmostEqual(r["beta_err_rms_tail"], stall_beta(),
                               delta=0.0005)
        self.assertGreater(r["spur_dbc_tail"], -55.0)  # fails -60 dBc

    def test_dithered_breakthrough(self):
        r = simulate_cal(sigma_ps=0.3, n=600_000)
        self.assertLess(r["beta_err_rms_tail"], 1e-4)   # << 0.1% budget
        self.assertLess(r["spur_dbc_tail"], -75.0)
        self.assertIsNotNone(r["settle_cycles"])
        self.assertLess(r["settle_cycles"], 100_000)    # < 2.5 ms

    def test_sim_matches_analytic_within_2x(self):
        r = simulate_cal(mu=1e-2, sigma_ps=0.3, n=400_000)
        ratio = r["beta_err_rms_tail"] / beta_rms_analytic(1e-2, 0.3)
        self.assertTrue(0.5 < ratio < 2.0, ratio)


class TestGuards(unittest.TestCase):
    """Out-of-domain inputs fail fast instead of squaring away
    (negative sigma/dt) or returning NaN/plausible-but-wrong values."""

    def test_mu_must_be_positive_finite(self):
        for bad in (0.0, -1e-3, math.nan, math.inf):
            with self.assertRaises(ValueError):
                tau_cycles(bad)
            with self.assertRaises(ValueError):
                beta_rms_analytic(bad, 0.3)
            with self.assertRaises(ValueError):
                drift_lag(1e-5, bad)

    def test_sigma_and_dt_domains(self):
        with self.assertRaises(ValueError):
            beta_rms_analytic(1e-3, -0.3)      # would square away
        with self.assertRaises(ValueError):
            beta_rms_analytic(1e-3, 0.3, dt_ps=0.0)
        with self.assertRaises(ValueError):
            beta_rms_analytic(1e-3, 0.3, t_dco_ps=-277.8)
        with self.assertRaises(ValueError):
            stall_beta(dt_ps=-1.0)
        with self.assertRaises(ValueError):
            mu_for_beta_rms(-1e-4, 0.3)        # would square away
        with self.assertRaises(ValueError):
            mu_for_beta_rms(1e-4, math.nan)

    def test_drift_lag_domains(self):
        with self.assertRaises(ValueError):
            drift_lag(math.inf, 1e-3)
        with self.assertRaises(ValueError):
            drift_lag(1e-5, 1e-3, f_ref=0.0)

    def test_simulate_domains(self):
        for kw in ({"mu": 0.0}, {"mu": math.nan}, {"sigma_ps": -0.1},
                   {"dt_ps": 0.0}, {"beta0": math.inf},
                   {"drift_per_s": math.nan}, {"n": 3999},
                   {"n": 4000.5}, {"alpha": 0.0}, {"alpha": 1.0}):
            with self.assertRaises(ValueError, msg=str(kw)):
                simulate_cal(**kw)


if __name__ == "__main__":
    unittest.main()
