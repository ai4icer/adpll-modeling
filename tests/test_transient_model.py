#!/usr/bin/env python3
"""Offline tests for the Day 7 lock/transient model.

Run from the repository root:
    python3 -m unittest discover -s tests -v
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

import transient_model as tm


class TestWrapAndSettle(unittest.TestCase):
    def test_wrap_to_half_open_interval(self):
        self.assertEqual(tm.wrap_to(0.0, 25000.0), 0.0)
        self.assertEqual(tm.wrap_to(12500.0, 25000.0), -12500.0)
        self.assertEqual(tm.wrap_to(-12500.0, 25000.0), -12500.0)
        self.assertAlmostEqual(tm.wrap_to(26000.0, 25000.0), 1000.0)

    def test_settle_time_last_exit(self):
        s, us = tm.settle_time([100.0, 5.0, 50.0, 1.0, 0.5], band=10.0)
        self.assertEqual(s, 3)
        self.assertAlmostEqual(us, 3 / 40e6 * 1e6)
        self.assertEqual(tm.settle_time([1.0, -1.0], band=10.0), (0, 0.0))
        self.assertEqual(tm.settle_time([100.0, 100.0], band=10.0),
                         (None, None))


class TestSimulate(unittest.TestCase):
    def test_small_offset_locks_without_slips(self):
        res = tm.simulate(n=8000, df0_hz=0.1e6)
        m = tm.lock_metrics(res)
        self.assertTrue(m["locked"])
        self.assertEqual(m["slips"], 0)
        self.assertIsNotNone(m["settle_e10ps_us"])

    def test_gear_shift_switches_to_tracking(self):
        res = tm.simulate(n=8000, df0_hz=1e6, fc=300e3, fc_acq=1.2e6)
        self.assertIsNotNone(res["switched_at"])
        self.assertTrue(tm.lock_metrics(res)["locked"])

    def test_invalid_configs_fail_fast(self):
        bad = [
            dict(n=0), dict(delay=-1), dict(tdc_mode="bogus"),
            dict(tdc_mode="clip"),                # clip_ps missing
            dict(tdc_mode="clip", clip_ps=-1.0),
            dict(wrap_ps=0.0), dict(tdc_lsb_ps=0.0),
            dict(anti_windup="bogus"), dict(u_min=10, u_max=-10),
            dict(fc=float("nan")), dict(gain_err=0.0),
            dict(sigma_w_ps=-1.0), dict(switch_hold=0),
        ]
        for kw in bad:
            with self.assertRaises(ValueError, msg=str(kw)):
                tm.simulate(**kw)

    def test_lock_metrics_rejects_empty_series(self):
        empty = {"e_ps": [], "e_meas_ps": [], "df_err_hz": [],
                 "slips": 0, "switched_at": None}
        with self.assertRaises(ValueError):
            tm.lock_metrics(empty)


if __name__ == "__main__":
    unittest.main()
