#!/usr/bin/env python3
"""Day 4 loop-model guards: nonsense inputs fail fast.

A negative DCO step/carrier used to return a negative plant gain, a
crossover above Nyquist still produced Kp/Ki, a negative delay was a
phase advance in open_loop() but zero delay in simulate_loop() (and
an IndexError in closed_loop_poles()), and explicit non-positive
quantizer LSBs / extra-pole frequencies were falsy-ignored or
sign-flipped.  All of these now raise ValueError naming the
parameter.  Design numbers are unchanged (pinned in test_models.py).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from loop_model import (closed_loop_poles, design_pi, metrics, open_loop,
                        plant_gain_ps, quantize_coeff, settling,
                        simulate_loop, step_at)

G36 = plant_gain_ps(10e3, 3.6e9)


class TestPlantGuards(unittest.TestCase):
    def test_negative_step_or_carrier_rejected(self):
        for fn in (lambda: plant_gain_ps(-10e3, 3.6e9),
                   lambda: plant_gain_ps(10e3, -3.6e9),
                   lambda: plant_gain_ps(10e3, 3.6e9, f_ref=0),
                   lambda: step_at(-3.6e9),
                   lambda: step_at(3.6e9, step_nom=0)):
            with self.assertRaises(ValueError):
                fn()

    def test_design_point_unchanged(self):
        self.assertAlmostEqual(G36, 0.06944444444444445)
        kp, ki = design_pi(771e3, G36)
        self.assertAlmostEqual(kp, 1.667210047771244)
        self.assertAlmostEqual(ki, 0.05047828400189218)


class TestDesignGuards(unittest.TestCase):
    def test_crossover_above_nyquist_rejected(self):
        with self.assertRaises(ValueError):
            design_pi(30e6, G36)  # f_ref/2 = 20 MHz

    def test_negative_gain_or_zero_ratio_rejected(self):
        for fn in (lambda: design_pi(771e3, -G36),
                   lambda: design_pi(771e3, G36, zero_ratio=-4.0),
                   lambda: design_pi(771e3, G36, pole_hz=0),
                   lambda: design_pi(float("nan"), G36)):
            with self.assertRaises(ValueError):
                fn()

    def test_open_loop_frequency_bounds(self):
        with self.assertRaises(ValueError):
            open_loop(0.0, 3.0, 0.3, G36)
        with self.assertRaises(ValueError):
            open_loop(21e6, 3.0, 0.3, G36)
        # Nyquist itself (and grid-endpoint rounding) stays legal.
        self.assertTrue(math.isfinite(abs(open_loop(20e6, 3.0, 0.3, G36))))


class TestDelayConsistency(unittest.TestCase):
    def test_negative_delay_rejected_everywhere(self):
        kp, ki = design_pi(771e3, G36)
        for fn in (lambda: open_loop(1e6, kp, ki, G36, delay=-1),
                   lambda: simulate_loop(kp, ki, G36, delay=-1),
                   lambda: closed_loop_poles(kp, ki, G36, delay=-1),
                   lambda: metrics(kp, ki, G36, delay=1.5)):
            with self.assertRaises(ValueError):
                fn()

    def test_poles_inside_unit_circle_at_design_point(self):
        kp, ki = design_pi(771e3, G36)
        for pole in closed_loop_poles(kp, ki, G36, delay=1):
            self.assertLess(abs(pole), 1.0)


class TestSimulateAndSettlingGuards(unittest.TestCase):
    def test_nonpositive_lsb_rejected_not_ignored(self):
        kp, ki = design_pi(771e3, G36)
        for kwargs in ({"tdc_lsb_ps": 0}, {"tdc_lsb_ps": -1.0},
                       {"dco_code_lsb": -1.0}, {"pole_hz": -1e6},
                       {"n": -5}):
            with self.assertRaises(ValueError):
                simulate_loop(kp, ki, G36, **kwargs)

    def test_quantize_negative_bits_rejected(self):
        with self.assertRaises(ValueError):
            quantize_coeff(3.2, 0.35, -2, 8)
        self.assertEqual(quantize_coeff(3.2, 0.35, 2, 2), (3.25, 0.25))

    def test_settling_frac_bounds(self):
        for frac in (0.0, -0.1, 1.5, float("nan")):
            with self.assertRaises(ValueError):
                settling([100.0, 1.0], frac=frac)
        out = settling([100.0, 50.0, 0.5, 0.1])
        self.assertEqual(out["settle_samples"], 2)

    def test_metrics_grid_guard(self):
        kp, ki = design_pi(771e3, G36)
        with self.assertRaises(ValueError):
            metrics(kp, ki, G36, n_grid=0)


if __name__ == "__main__":
    unittest.main()
