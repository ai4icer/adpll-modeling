#!/usr/bin/env python3
"""Quickstart: headline numbers from the TDC / DCO / loop models.

Run from the repository root:  python3 examples/quickstart.py
Pure standard library; no third-party packages needed.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from tdc_model import tdc_phase_noise_dbc_hz, tdc_jitter_contrib_fs
from dco_model import LC_PRESET, RING_PRESET, pn_db, optimal_bw
from loop_model import design_pi, metrics, plant_gain_ps, jitter_real_tf
from dsm_model import dsm_sequence, inband_shaped_noise_db, peak_tone

F_REF = 40e6
F_OUT = 3.6e9

print("== TDC (1 ps resolution, 40 MHz ref, 3.6 GHz out) ==")
print(f"in-band phase-noise floor : {tdc_phase_noise_dbc_hz(1.0, F_OUT, F_REF):.2f} dBc/Hz")
for bw in (100e3, 500e3, 1e6):
    print(f"jitter contrib @BW={bw/1e3:.0f} kHz : {tdc_jitter_contrib_fs(1.0, bw, F_REF):.1f} fs rms")

print("\n== DCO presets (model assumptions, see README) ==")
for name, p in (("LC", LC_PRESET), ("ring", RING_PRESET)):
    bw, tot = optimal_bw(p, include_quant=True)
    print(f"{name:4s} L(1 MHz)={pn_db(p, 1e6):.1f} dBc/Hz  "
          f"brick-wall optimal BW={bw/1e3:.0f} kHz  total jitter={tot*1e15:.1f} fs")

print("\n== PI loop design @ fc=771 kHz, 3.6 GHz ==")
g = plant_gain_ps(10e3, F_OUT)
kp, ki = design_pi(771e3, g)
m = metrics(kp, ki, g, delay=1)
j = jitter_real_tf(771e3)
print(f"Kp={kp:.3f} Ki={ki:.4f}  phase margin={m['pm_deg']:.1f} deg  "
      f"peaking={m['peak_db']:.2f} dB")
print(f"real-transfer-function jitter: TDC {j['tdc_fs']:.1f} / DCO {j['dco_fs']:.1f} / "
      f"freq-quant {j['quant_fs']:.1f} / total {j['total_fs']:.1f} fs rms")

print("\n== DSM fractional divider (600 kHz loop BW) ==")
for order in (1, 3):
    seq = dsm_sequence(0.01, 8192, order=order)
    off, lvl = peak_tone(seq, f_max_hz=1e6)
    print(f"order={order}: in-band shaped-noise gain "
          f"{inband_shaped_noise_db(order, 600e3):.1f} dB, "
          f"alpha=0.01 peak tone <=1 MHz {off/1e3:.0f} kHz "
          f"at {lvl:.1f} dB/LSB (sequence domain)")
