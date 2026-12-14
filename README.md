# adpll-modeling

English | [简体中文](README.zh-CN.md)

Behavioral modeling of an all-digital fractional-N PLL (ADPLL):
**TDC + digital PI loop filter + DCO**, with the non-idealities that usually
only exist inside proprietary EDA flows — TDC quantization/INL, DCO
phase-noise spectra and KDCO nonlinearity, frequency-quantization noise,
fractional spurs, and loop dynamics — implemented as small, readable,
pure-Python models you can run anywhere.

> 中文简介：全数字锁相环（ADPLL）行为级建模开源项目，包含 TDC 量化/INL、
> DCO 相位噪声与增益非线性、数字环路滤波器等模型，纯 Python 标准库实现，
> 附 SystemVerilog 实数模型与 Verilog-AMS 等效模型。所有数字均为模型假设
> 下的仿真结果，非流片实测。

## Why

Open, runnable behavioral models of fractional-N ADPLLs are scarce: most
published know-how is locked in papers (equations without code) or
commercial simulators. This project builds the model chain block by block,
validates each block against closed-form theory and Monte Carlo sweeps, and
keeps every assumption explicit so results can be reproduced and challenged.

## Target spec (model baseline)

| Parameter | Value |
|---|---|
| Architecture | All-digital PLL, fractional-N |
| Reference | 40 MHz |
| Output | 2.4–5 GHz (default 3.6 GHz) |
| TDC resolution | ~1 ps (swept 0.5–10 ps) |
| DCO fine step | ~10 kHz at 3.6 GHz |
| Loop bandwidth | 10 kHz–2 MHz (design prior ≈ 0.65–0.8 MHz, LC preset) |

## What's implemented

- **`src/tdc_model.py`** — TDC quantizer with INL profiles (bow/cubic/sine +
  random-DNL accumulation), gain error, offset; in-band phase-noise floor,
  jitter contribution, spur conversion formulas.
- **`src/dco_model.py`** — Leeson three-segment phase-noise spectrum
  (1/f³ + 1/f² + floor) with LC/ring presets, KDCO bow + capacitor-bank
  cubic law, tuning curve and inverse, frequency-quantization noise,
  brick-wall jitter budgeting and optimal-bandwidth search.
- **`src/loop_model.py`** — discrete-time PI loop-filter design (z-domain):
  plant gain vs carrier, gain scheduling, phase margin / peaking / noise
  bandwidth, jitter through the real transfer functions.
- **`src/sweep_tdc.py` / `src/sweep_dco.py`** — Monte Carlo / grid sweeps
  (pure stdlib, deterministic seeds, streaming JSONL output). Reference
  runs: 24,075 TDC rows and 408,292 DCO rows.
- **`hdl/adpll_rnm.sv`** — real-number SystemVerilog model of the full loop
  (runs under Icarus Verilog / Verilator); **`hdl/adpll_rnm_noisy.sv`** adds
  per-cycle DCO/reference jitter; **`hdl/adpll_va.va`** is the Verilog-AMS
  equivalent for commercial AMS simulators.
- **`docs/`** — model notes with findings, validation, and caveats
  (`tdc-model-notes.md`, `dco-model-notes.md`, `loop-model-notes.md`).
- **`tests/test_models.py`** — offline regression tests pinning the
  headline numbers quoted here and in `docs/`.
- **`figures/`** — selected plots from the sweep analyses.

## Headline results (model assumptions — not silicon)

- Ideal 1 ps TDC in-band floor: **−119.73 dBc/Hz** simulated vs −119.72
  theory (3.6 GHz out, 40 MHz ref). INL raises it as `1/12 + Var(INL)`;
  shape matters more than peak.
- TDC effective gain collapses when locked residual σ ≲ 0.5 LSB
  (dead-zone / bang-bang regime) — frequency-domain white-noise models are
  invalid there; the time-domain quantizer is provided for that regime.
- Fractional sawtooth spur ≈ **−48.9 dBc** (detector-equivalent) for an
  ideal 1 ps TDC, set by resolution/INL, positioned by the fractional word.
- LC DCO preset (−124 dBc/Hz @1 MHz, an assumption calibrated to public
  typical values): brick-wall optimal bandwidth ≈ 771 kHz, ≈ 78 fs total
  jitter including unshaped frequency-quantization noise. Real-transfer-
  function integration gives ≈ 111 fs (TDC/DCO/quant ≈ 81/63/42 fs) —
  brick-wall numbers are priors, not final specs.
- KDCO cubic law makes the DCO step vary 9× over 2.4–5 GHz; loop gain
  scheduling (∝ (3.6 GHz/f₀)² in time-error units) keeps bandwidth aligned
  (≈773 kHz at all three band points in the current design).

![Phase-noise contributions](figures/adpll_pn_contributions.png)

## Quickstart

No dependencies beyond Python 3.8+ (standard library only).

```bash
python3 examples/quickstart.py     # headline TDC / DCO / loop numbers
python3 src/tdc_model.py           # TDC floor table + INL self-check
python3 src/dco_model.py           # DCO presets, jitter vs bandwidth
python3 src/loop_model.py          # PI design table, gain scheduling
python3 src/sweep_tdc.py --out tdc_sweep.jsonl --scale 0.1   # quick sweep
python3 src/sweep_dco.py --out dco_sweep.jsonl --deadline-s 60
python3 -m unittest discover -s tests -v   # headline-number regression tests
```

HDL real-number model (Icarus Verilog):

```bash
iverilog -g2012 -o /tmp/adpll_rnm.vvp hdl/adpll_rnm.sv && vvp /tmp/adpll_rnm.vvp
```

## Roadmap

- [x] Architecture survey and modeling plan
- [x] TDC model: quantization PSD, INL/DNL, spur tones, Monte Carlo
- [x] DCO model: phase-noise spectrum, KDCO nonlinearity, quantization noise
- [x] Digital loop filter: z-domain design, stability, gain scheduling
- [x] Noise transfer: per-source transfer functions and jitter integration
      (output spectrum plot still to come)
- [ ] DSM and fractional spurs: noise shaping, spur prediction
- [ ] Lock / transient time-domain simulation
- [ ] Interactive visualization (parameter panel, spectrum/lock/spur plots)
- [ ] Integration check against published ADPLL benchmarks

## Assumptions and honesty notes

DCO presets, reference-noise floor, and similar inputs are **model
assumptions** calibrated to publicly reported typical values — they are not
measurements of any specific chip, and jitter figures move with them.
Detector-equivalent spur levels exclude loop transfer and DSM shaping
unless stated. Where a simplified approximation is known to be optimistic
(e.g. brick-wall bandwidth), the docs say so and give the corrected number.

## License

MIT — see [LICENSE](LICENSE).
