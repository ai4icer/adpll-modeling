[English](README.md) | 简体中文

# adpll-modeling

全数字小数分频锁相环（ADPLL）行为级建模：
**TDC + 数字 PI 环路滤波器 + DCO**，涵盖通常只能在专有 EDA 流程中建模的非理想因素，包括 TDC 量化/INL、DCO 相位噪声谱与 KDCO 非线性、频率量化噪声、小数分频杂散以及环路动态特性。所有模型均采用纯 Python 实现，精简易读，可在任何环境中运行。

> 中文简介：全数字锁相环（ADPLL）行为级建模开源项目，包含 TDC 量化/INL、
> DCO 相位噪声与增益非线性、数字环路滤波器等模型，纯 Python 标准库实现，
> 附 SystemVerilog 实数模型与 Verilog-AMS 等效模型。所有数字均为模型假设
> 下的仿真结果，非流片实测。

## 项目动机

开源且可直接运行的小数分频 ADPLL 行为级模型十分稀缺。大多数已公开的技术知识仅见于论文（有公式但无代码）或商业仿真器中。本项目逐个模块构建完整的模型链，对照闭式理论解和蒙特卡洛扫描结果验证各个模块，并明确列出所有假设，以便复现结果并对其提出质疑。

## 目标规格（模型基线）

| 参数 | 数值 |
|---|---|
| 架构 | 全数字锁相环，小数分频（fractional-N） |
| 参考频率 | 40 MHz |
| 输出频率 | 2.4–5 GHz（默认 3.6 GHz） |
| TDC 分辨率 | ~1 ps（扫描范围 0.5–10 ps） |
| DCO 微调步长 | 3.6 GHz 时约 10 kHz |
| 环路带宽 | 10 kHz–2 MHz（LC 预设下的设计先验值 ≈ 0.65–0.8 MHz） |

## 已实现的功能

- **`src/tdc_model.py`** — TDC 量化器，支持多种 INL 曲线（弓形/三次/正弦 + 随机 DNL 累积）、增益误差和偏移；提供带内相位噪声底、抖动贡献及杂散换算公式。
- **`src/dco_model.py`** — Leeson 三段式相位噪声谱（1/f³ + 1/f² + 噪声底），提供 LC/环形振荡器预设，支持 KDCO 弓形非线性 + 电容阵列三次方律、调谐曲线及其反函数、频率量化噪声、砖墙滤波器近似下的抖动预算及最优带宽搜索。
- **`src/loop_model.py`** — 离散时间 PI 环路滤波器设计（z 域），涵盖被控对象增益随载波频率的变化、增益调度、相位裕度/增益峰化/噪声带宽，以及基于实际传递函数的抖动计算。
- **`src/sweep_tdc.py` / `src/sweep_dco.py`** — 蒙特卡洛扫描/网格扫描（仅使用 Python 标准库，采用确定性随机种子，流式输出 JSONL）。参考运行结果包含 24,075 行 TDC 数据和 408,292 行 DCO 数据。
- **`hdl/adpll_rnm.sv`** — 完整环路的 SystemVerilog 实数模型（可在 Icarus Verilog / Verilator 下运行）；**`hdl/adpll_rnm_noisy.sv`** 在此基础上加入逐周期 DCO/参考时钟抖动；**`hdl/adpll_va.va`** 为适用于商业 AMS 仿真器的 Verilog-AMS 等效模型。
- **`docs/`** — 模型说明文档，包含研究结果、验证过程及注意事项（`tdc-model-notes.md`、`dco-model-notes.md`、`loop-model-notes.md`）。
- **`src/noise_model.py`** — 噪声传递模型，含 premium/good/cheap 三档参考噪声：各噪声源输出谱与经实际传递函数积分的抖动。
- **`src/dsm_model.py` / `src/dsm_spur_model.py` / `src/dtc_cal_model.py`** — Delta-sigma 小数分频、分数杂散预算与 DTC 增益后台 LMS 校准（含 TDC 死区停滞界）。
- **`src/transient_model.py`** — 时域锁定/瞬态模型：分数 TDC 回绕与饱和捕获、变速获取。
- **`src/ref_bandwidth_model.py`** — 参考档×DCO 预设下的最优环路带宽解析交叉验证。
- **`src/adpll_app.py`** — Streamlit 交互面板（17 参数、5 标签页），计算层可独立导入并有测试覆盖；仅本地使用，无公开演示。
- **`tests/`** — 离线回归测试（90 项），核验本文及 `docs/` 中引用的关键数值，并对各模型做越界输入 fail-fast 守卫。
- **`figures/`** — 参数扫描分析的精选图表。

## 主要结果（基于模型假设，非芯片实测）

- 理想 1 ps TDC 的带内相位噪声底仿真值为 **−119.73 dBc/Hz**，理论值为 −119.72 dBc/Hz（输出频率 3.6 GHz，参考频率 40 MHz）。INL 使噪声底按 `1/12 + Var(INL)` 的规律升高，其曲线形状比峰值影响更大。
- 当锁定状态下的残余误差 σ ≲ 0.5 LSB 时，TDC 有效增益会急剧下降（死区/‌bang-bang 工作区）。此时频域白噪声模型失效，项目提供了适用于该工作区的时域量化器。
- 对于理想 1 ps TDC，小数分频锯齿波杂散约为 **−48.9 dBc**（折算至鉴相器端），其幅度由分辨率/INL 决定，频率位置由小数分频控制字决定。
- LC DCO 预设（−124 dBc/Hz @1 MHz，基于公开典型值校准的模型假设）下，经实际传递函数积分 100 Hz–20 MHz：**参考噪声是最大源**。总抖动 premium 参考档 134 fs（最优带宽 663 kHz）、**good 参考档 208 fs（556 kHz；参考/DCO/TDC/量化 ≈ 174/78/68/50 fs）**、cheap 参考档 630 fs（357 kHz）。无参考噪声的 111 fs 与砖墙近似 78 fs 仅为对比案例，不是设计规格。报抖动必带积分带与参考档。
- 集成（Day 9）：默认工作点 **208 fs**（100 Hz–20 MHz、good 参考、LC DCO、1 ps TDC、fc=600 kHz），距 10,980 点网格最优仅 1.1%；最好建模点 **112 fs**（100 Hz–20 MHz、premium 参考、0.5 ps TDC、fc≈956 kHz）。锁定蒙特卡洛 99.87%（72,000 次），建立时间 1.03 µs。均为行为级模型结果，非流片实测。
- KDCO 三次方律使 DCO 步长在 2.4–5 GHz 范围内变化达 9 倍；环路增益调度（以时间误差为单位时 ∝ (3.6 GHz/f₀)²）使带宽保持一致（当前设计中，三个频段采样点的带宽均 ≈ 773 kHz）。

![相位噪声贡献](figures/adpll_pn_contributions.png)

## 快速开始

仅需 Python 3.8+（仅使用标准库），无其他依赖。

```bash
python3 examples/quickstart.py     # TDC / DCO / 环路关键数值
python3 src/tdc_model.py           # TDC 噪声底表格 + INL 自检
python3 src/dco_model.py           # DCO 预设、抖动与带宽的关系
python3 src/loop_model.py          # PI 设计表格、增益调度
python3 src/sweep_tdc.py --out tdc_sweep.jsonl --scale 0.1   # 快速扫描
python3 src/sweep_dco.py --out dco_sweep.jsonl --deadline-s 60
python3 -m unittest discover -s tests -v   # 关键数值回归测试
```

HDL 实数模型（Icarus Verilog）：

```bash
iverilog -g2012 -o /tmp/adpll_rnm.vvp hdl/adpll_rnm.sv && vvp /tmp/adpll_rnm.vvp
```

## 路线图

- [x] 架构调研与建模计划
- [x] TDC 模型：量化功率谱密度（PSD）、INL/DNL、杂散谱线、蒙特卡洛仿真
- [x] DCO 模型：相位噪声谱、KDCO 非线性、量化噪声
- [x] 数字环路滤波器：z 域设计、稳定性、增益调度
- [x] 噪声传递：各噪声源的传递函数及抖动积分
- [x] DSM 与小数分频杂散：噪声整形、杂散预测、DTC 后台校准
- [x] 锁定过程/瞬态时域仿真
- [x] 交互式可视化（参数面板、频谱图/锁定过程图/杂散图）
- [x] 对照已发表的 ADPLL 基准数据进行集成验证

## 模型假设与局限性说明

DCO 预设、参考时钟噪声底及类似输入均为根据公开报道的典型值校准的**模型假设**，并非任何特定芯片的实测数据，抖动数值也会随这些假设而变化。除非另有说明，折算至鉴相器端的杂散电平均未计入环路传递特性和 DSM 噪声整形的影响。对于已知会产生偏乐观结果的简化近似（例如砖墙滤波器带宽近似），文档中均明确指出并给出修正后的数值。

## 许可证

MIT — 详见 [LICENSE](LICENSE)。