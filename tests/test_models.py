#!/usr/bin/env python3
"""Offline regression tests for the headline model numbers.

Pure standard library; run from the repository root:
    python3 -m unittest discover -s tests -v
These pin the numbers quoted in README.md / docs/ so a refactor that
silently moves a headline result fails loudly. Tolerances reflect the
rounding used in the docs, not measurement accuracy -- every value is a
behavioral-model estimate under the documented assumptions.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from tdc_model import tdc_phase_noise_dbc_hz, tdc_jitter_contrib_fs
from dco_model import LC_PRESET, RING_PRESET, pn_db, optimal_bw
from loop_model import (design_pi, jitter_real_tf, metrics, plant_gain_ps,
                        step_at)
from dsm_spur_model import beta_for_spur, shaped_quant_jitter, spur_dbc
from dsm_model import (dsm_sequence, inband_shaped_noise_db, peak_tone,
                       shaping_gain_db, tone_offset_hz)

F_REF = 40e6
F_OUT = 3.6e9


class TestTdc(unittest.TestCase):
    def test_in_band_floor(self):
        self.assertAlmostEqual(
            tdc_phase_noise_dbc_hz(1.0, F_OUT, F_REF), -119.72, delta=0.05)

    def test_jitter_scales_with_sqrt_bandwidth(self):
        j100 = tdc_jitter_contrib_fs(1.0, 100e3, F_REF)
        j400 = tdc_jitter_contrib_fs(1.0, 400e3, F_REF)
        self.assertAlmostEqual(j400 / j100, 2.0, delta=0.01)


class TestDco(unittest.TestCase):
    def test_preset_anchors(self):
        self.assertAlmostEqual(pn_db(LC_PRESET, 1e6), -124.0, delta=0.2)
        self.assertAlmostEqual(pn_db(RING_PRESET, 1e6), -105.0, delta=0.2)

    def test_lc_brickwall_optimum(self):
        bw, total = optimal_bw(LC_PRESET, include_quant=True)
        self.assertAlmostEqual(bw / 1e3, 771, delta=15)
        self.assertAlmostEqual(total * 1e15, 77.9, delta=1.5)


class TestLoop(unittest.TestCase):
    def test_plant_gain_span_is_f0_squared(self):
        g = {f0: plant_gain_ps(step_at(f0), f0)
             for f0 in (2.4e9, 3.6e9, 5.0e9)}
        self.assertAlmostEqual(g[3.6e9], 0.06944, delta=0.0001)
        # Step span is 9x (cubic law); loop-gain span is ~4.34x.
        self.assertAlmostEqual(g[5.0e9] / g[2.4e9], 4.34, delta=0.02)

    def test_design_point_771khz(self):
        g = plant_gain_ps(step_at(F_OUT), F_OUT)
        kp, ki = design_pi(771e3, g)
        self.assertAlmostEqual(kp, 1.667, delta=0.01)
        self.assertAlmostEqual(ki, 0.0505, delta=0.001)
        m = metrics(kp, ki, g, delay=1)
        self.assertAlmostEqual(m["fc_hz"] / 1e3, 771, delta=10)
        self.assertAlmostEqual(m["pm_deg"], 72.7, delta=0.5)
        self.assertAlmostEqual(m["peak_db"], 1.32, delta=0.05)

    def test_gain_scheduling_aligns_crossover(self):
        g36 = plant_gain_ps(step_at(F_OUT), F_OUT)
        kp, ki = design_pi(771e3, g36)
        for f0 in (2.4e9, 5.0e9):
            g = plant_gain_ps(step_at(f0), f0)
            scale = (F_OUT / f0) ** 2
            m = metrics(kp * scale, ki * scale, g, delay=1)
            self.assertAlmostEqual(m["fc_hz"] / 1e3, 771, delta=15)

    def test_real_tf_jitter(self):
        j = jitter_real_tf(771e3)
        self.assertAlmostEqual(j["tdc_fs"], 80.9, delta=1.0)
        self.assertAlmostEqual(j["dco_fs"], 63.1, delta=1.0)
        self.assertAlmostEqual(j["quant_fs"], 42.4, delta=1.0)
        self.assertAlmostEqual(j["total_fs"], 111.0, delta=1.5)


class TestDsm(unittest.TestCase):
    def test_sequence_mean_and_range(self):
        for alpha in (0.0, 0.01, 0.25, 0.5, 0.99):
            for order, lo, hi in ((1, 0, 1), (3, -3, 4)):
                seq = dsm_sequence(alpha, 100_000, order=order)
                self.assertAlmostEqual(sum(seq) / len(seq), alpha,
                                       delta=2e-4)
                self.assertGreaterEqual(min(seq), lo)
                self.assertLessEqual(max(seq), hi)

    def test_invalid_inputs_rejected(self):
        for bad in ((-0.1, 10, 1), (1.0, 10, 1), (0.5, 0, 1),
                    (0.5, 10, 2)):
            with self.assertRaises(ValueError, msg=str(bad)):
                dsm_sequence(*bad[:2], order=bad[2])

    def test_inband_shaping_suppression(self):
        # Headline table in docs/dsm-model-notes.md (600 kHz loop BW).
        self.assertAlmostEqual(inband_shaped_noise_db(1, 600e3),
                               -25.3, delta=0.2)
        self.assertAlmostEqual(inband_shaped_noise_db(3, 600e3),
                               -70.0, delta=0.2)
        # Wider bandwidth admits shaped noise; Nyquist pile-up is
        # +6.02 dB per order.
        self.assertGreater(inband_shaped_noise_db(3, 1e6),
                           inband_shaped_noise_db(3, 100e3))
        self.assertAlmostEqual(shaping_gain_db(3, F_REF / 2),
                               18.06, delta=0.01)

    def test_near_integer_tone(self):
        self.assertAlmostEqual(tone_offset_hz(0.01), 400e3, delta=1.0)
        self.assertAlmostEqual(tone_offset_hz(0.99), 400e3, delta=1.0)
        self.assertEqual(tone_offset_hz(0.0), 0.0)
        off1, lvl1 = peak_tone(dsm_sequence(0.01, 8192, order=1),
                               f_max_hz=1e6)
        off3, lvl3 = peak_tone(dsm_sequence(0.01, 8192, order=3),
                               f_max_hz=1e6)
        self.assertAlmostEqual(off1 / 1e3, 400, delta=10)
        self.assertAlmostEqual(lvl1, -34.2, delta=1.0)
        # MASH suppresses the in-band peak by roughly another 33 dB.
        self.assertLess(lvl3, lvl1 - 25)

    def test_dco_quant_dsm_first_order_optimal(self):
        # Day 6: Nyquist pile-up through H_hp~1 makes order-1 optimal;
        # order 0 reproduces the Day-5 unshaped component (49.6 fs).
        q = [shaped_quant_jitter(o)["quant_fs"] for o in (0, 1, 2, 3)]
        self.assertAlmostEqual(q[0], 49.6, delta=0.5)
        self.assertLess(q[1], q[2]); self.assertLess(q[2], q[3])
        self.assertAlmostEqual(q[1], 18.0, delta=1.0)

    def test_dtc_beta_budget(self):
        # In-band fractional spur: -60 dBc needs ~0.1% DTC gain accuracy.
        self.assertAlmostEqual(beta_for_spur(-60, 0.001), 0.001, delta=0.0002)
        off, dbc = spur_dbc(0.001, 0.01)[0]
        self.assertAlmostEqual(off, 40e3, delta=1.0)
        self.assertAlmostEqual(dbc, -39.8, delta=0.5)


if __name__ == "__main__":
    unittest.main()
