#!/usr/bin/env python3
"""Day 8: Streamlit visualization for the all-digital ADPLL model.

Architecture: TDC + digital loop filter (PI) + DCO, fractional-N,
f_ref = 40 MHz, f0 = 2.4-5 GHz. This file is only a view layer: every
number comes from the Day 2-7 model modules in src/
(noise_model / loop_model / dsm_spur_model / transient_model), so the
UI can never drift from the validated reports.

Defaults are the Day 5/6/7 rulings, not arbitrary slider middles:
  f0 3.6 GHz, fc 600 kHz (Day 5 LC recommendation; good-ref optimum
  556 kHz), ref tier "good", TDC 1 ps, LC DCO, alpha 0.001 / DTC
  residual beta 1 %, DCO-quant DSM order 1 (Day 6 optimum),
  gear-shift acquisition fc_acq 1.5 MHz / switch 10 ps / clip 250 ps /
  conditional anti-windup (Day 7).

Dual caliber (Day 5/6): linear-PSD jitter, fractional-spur tones and
the TDC dead-zone limit cycle are reported side by side and are never
RSS-combined. Jitter always carries its integration band.

Run:  streamlit run src/adpll_app.py        (see requirements.txt)
The compute_* functions below are importable without Streamlit and are
covered by test_adpll_app.py.
"""
import csv
import io
import json
import math
from dataclasses import asdict, dataclass, replace

from noise_model import NoiseConfig, jitter, log_grid, spectrum
from loop_model import (closed_loop_poles, design_pi, metrics, open_loop,
                        plant_gain_ps, step_at)
from dsm_spur_model import beta_for_spur, shaped_quant_jitter, spur_dbc
from transient_model import lock_metrics, simulate

F_REF = 40e6

DEFAULTS = dict(
    f0_ghz=3.6, fc_khz=600.0, zero_ratio=4.0, delay=1, dt_ps=1.0,
    dco="lc", ref="good", gain_err=1.0, f_lo_hz=100.0,
    alpha=0.001, beta_pct=1.0, dsm_order=1,
    df0_mhz=10.0, fc_acq_khz=1500.0, clip_ps=250.0,
    tdc_mode="clip", horizon_us=60.0,
)


@dataclass(frozen=True)
class Params:
    f0_ghz: float = DEFAULTS["f0_ghz"]
    fc_khz: float = DEFAULTS["fc_khz"]
    zero_ratio: float = DEFAULTS["zero_ratio"]
    delay: int = DEFAULTS["delay"]
    dt_ps: float = DEFAULTS["dt_ps"]
    dco: str = DEFAULTS["dco"]
    ref: str = DEFAULTS["ref"]
    gain_err: float = DEFAULTS["gain_err"]
    f_lo_hz: float = DEFAULTS["f_lo_hz"]
    alpha: float = DEFAULTS["alpha"]
    beta_pct: float = DEFAULTS["beta_pct"]
    dsm_order: int = DEFAULTS["dsm_order"]
    df0_mhz: float = DEFAULTS["df0_mhz"]
    fc_acq_khz: float = DEFAULTS["fc_acq_khz"]
    clip_ps: float = DEFAULTS["clip_ps"]
    tdc_mode: str = DEFAULTS["tdc_mode"]
    horizon_us: float = DEFAULTS["horizon_us"]

    def noise_cfg(self) -> NoiseConfig:
        return NoiseConfig(f0=self.f0_ghz * 1e9, fc=self.fc_khz * 1e3,
                           zero_ratio=self.zero_ratio, delay=self.delay,
                           dt_ps=self.dt_ps, dco=self.dco, ref=self.ref,
                           gain_err=self.gain_err)


# ---------------------------------------------------------------- compute
def compute_noise(p: Params) -> dict:
    """Jitter components + spectrum + per-decade bands (Day 5 model)."""
    cfg = p.noise_cfg()
    j = jitter(cfg, f_lo=p.f_lo_hz, n_grid=4000)
    rows = spectrum(cfg, log_grid(max(p.f_lo_hz, 100.0), F_REF / 2, 320))
    return {"jitter": j, "spectrum": rows,
            "band_label": f"{p.f_lo_hz:g} Hz–{F_REF/2/1e6:g} MHz"}


def compute_loop(p: Params) -> dict:
    """Bode data, margins, poles, jitter-vs-fc curve (Day 4/5 models)."""
    cfg = p.noise_cfg()
    kp, ki, g, step = cfg.loop_coeffs()
    m = metrics(kp, ki, g, p.delay, n_grid=6000)
    freqs = log_grid(1e3, F_REF / 2, 320)
    bode = []
    for f in freqs:
        loop = open_loop(f, kp, ki, g, p.delay)
        bode.append({
            "f_hz": f,
            "open_mag_db": 20 * math.log10(abs(loop)),
            "open_phase_deg": math.degrees(math.atan2(loop.imag,
                                                      loop.real)),
            "hlp_db": 20 * math.log10(abs(loop / (1 + loop))),
            "hhp_db": 20 * math.log10(abs(1 / (1 + loop))),
        })
    poles = closed_loop_poles(kp, ki, g * 1.0, p.delay)
    curve = []
    for fc in log_grid(10e3, 2e6, 41):
        r = jitter(replace(cfg, fc=fc), f_lo=p.f_lo_hz,
                   n_grid=1500, bands=False)
        curve.append({"fc_khz": fc / 1e3, "total_fs": r["total_fs"],
                      "ref_fs": r["ref_fs"], "tdc_fs": r["tdc_fs"],
                      "dco_fs": r["dco_fs"], "quant_fs": r["quant_fs"]})
    best = min(curve, key=lambda r: r["total_fs"])
    return {"kp": kp, "ki": ki, "g_ps_per_code": g, "step_hz": step,
            "metrics": m, "bode": bode, "curve": curve, "best_fc": best,
            "max_pole_mag": max(abs(z) for z in poles)}


def compute_dsm(p: Params) -> dict:
    """Fractional spur + DCO-quant DSM shaping (Day 6 model)."""
    fc = p.fc_khz * 1e3
    f0 = p.f0_ghz * 1e9
    beta = p.beta_pct / 100.0
    here = spur_dbc(p.alpha, beta, fc=fc, f0=f0,
                    harmonics=(1, 2, 3))
    vs_alpha = [{"alpha": a,
                 "spur_dbc": spur_dbc(a, beta, fc=fc, f0=f0)[0][1],
                 "offset_khz": min(a, 1 - a) * F_REF / 1e3}
                for a in log_grid(1e-4, 0.5, 160)]
    vs_beta = [{"beta_pct": b * 100,
                "spur_dbc": spur_dbc(p.alpha, b, fc=fc, f0=f0)[0][1]}
               for b in log_grid(1e-4, 0.1, 120)]
    orders = []
    for order in (0, 1, 2, 3):
        r = shaped_quant_jitter(order, cfg=p.noise_cfg(),
                                f_lo=p.f_lo_hz, n_grid=3000)
        orders.append({"order": order, "quant_fs": r["quant_fs"],
                       "total_fs": r["total_fs"]})
    return {"harmonics": [{"offset_khz": o / 1e3, "spur_dbc": d}
                          for o, d in here],
            "vs_alpha": vs_alpha, "vs_beta": vs_beta, "orders": orders,
            "danger_alpha": fc / F_REF,
            "beta_for_-60_pct": beta_for_spur(-60.0, p.alpha, fc=fc,
                                              f0=f0) * 100,
            "beta_for_-70_pct": beta_for_spur(-70.0, p.alpha, fc=fc,
                                              f0=f0) * 100}


def _transient(p: Params, fc_acq_khz):
    n = max(400, int(p.horizon_us * 40))          # 40 samples / us
    res = simulate(n=n, f0=p.f0_ghz * 1e9, fc=p.fc_khz * 1e3,
                   zero_ratio=p.zero_ratio, delay=p.delay,
                   df0_hz=p.df0_mhz * 1e6, tdc_mode=p.tdc_mode,
                   clip_ps=p.clip_ps if p.tdc_mode == "clip" else None,
                   tdc_lsb_ps=p.dt_ps,
                   fc_acq=(fc_acq_khz * 1e3
                           if fc_acq_khz != p.fc_khz else None),
                   switch_ps=10.0, anti_windup="conditional",
                   gain_err=p.gain_err, dsm1=(p.dsm_order >= 1))
    return res, lock_metrics(res)


def compute_transient(p: Params) -> dict:
    """Lock waveform + gear-vs-fixed comparison (Day 7 model)."""
    res, m = _transient(p, p.fc_acq_khz)
    _, m_fixed = _transient(p, p.fc_khz)
    t_us = [i / 40.0 for i in range(len(res["e_ps"]))]
    return {"t_us": t_us, "e_ps": res["e_ps"],
            "e_meas_ps": res["e_meas_ps"],
            "df_err_mhz": [v / 1e6 for v in res["df_err_hz"]],
            "u": res["u"], "metrics": m, "metrics_fixed_fc": m_fixed}


def compute_all(p: Params) -> dict:
    return {"noise": compute_noise(p), "loop": compute_loop(p),
            "dsm": compute_dsm(p), "transient": compute_transient(p)}


# ----------------------------------------------------------------- export
def spectrum_csv(noise: dict) -> str:
    buf = io.StringIO()
    rows = noise["spectrum"]
    w = csv.DictWriter(buf, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def transient_csv(tr: dict) -> str:
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["t_us", "e_ps", "e_meas_ps", "df_err_mhz", "u_code"])
    for i, t in enumerate(tr["t_us"]):
        w.writerow([t, tr["e_ps"][i], tr["e_meas_ps"][i],
                    tr["df_err_mhz"][i], tr["u"][i]])
    return buf.getvalue()


def summary_json(p: Params, all_: dict) -> str:
    j = all_["noise"]["jitter"]
    payload = {
        "params": asdict(p),
        "jitter_band": all_["noise"]["band_label"],
        "jitter_fs": {k: j[k] for k in
                      ("total_fs", "ref_fs", "tdc_fs", "dco_fs",
                       "quant_fs")},
        "loop": {"kp": all_["loop"]["kp"], "ki": all_["loop"]["ki"],
                 "metrics": all_["loop"]["metrics"],
                 "best_fc": all_["loop"]["best_fc"]},
        "spur_harmonics": all_["dsm"]["harmonics"],
        "dsm_orders": all_["dsm"]["orders"],
        "lock": all_["transient"]["metrics"],
        "note": "Behavioral model (Day 2-7), not silicon. Spur/limit-"
                "cycle not RSS-combined with PSD jitter.",
    }
    return json.dumps(payload, indent=1, ensure_ascii=False)


# --------------------------------------------------------------------- UI
def main():  # pragma: no cover - exercised via Streamlit AppTest
    import plotly.graph_objects as go
    import streamlit as st

    st.set_page_config(page_title="ADPLL 建模", layout="wide")
    st.title("全数字 ADPLL 建模")
    st.caption("TDC + 数字环路滤波器 (PI) + DCO · 分数分频 · "
               "f_ref = 40 MHz · 行为级模型（Day 2–7），非硅实测")

    alpha_vals = [float(f"{v:.6g}") for v in log_grid(1e-4, 0.5, 121)]
    defaults = dict(DEFAULTS)
    defaults["alpha"] = min(alpha_vals, key=lambda v: abs(v - 0.001))
    defaults["fc_khz"] = 600          # int: must match select_slider options
    defaults["fc_acq_khz"] = 1500
    for k, v in defaults.items():
        st.session_state.setdefault(k, v)
    sb = st.sidebar
    sb.header("参数")
    if sb.button("恢复 Day 5/6/7 默认值"):
        for k, v in defaults.items():
            st.session_state[k] = v
    f0 = sb.slider("输出频率 f0 (GHz)", 2.4, 5.0, key="f0_ghz", step=0.05)
    fc_vals = sorted({round(v) for v in log_grid(10e3, 2e6, 61)} | {600})
    fc = sb.select_slider("环路带宽 fc (kHz)", fc_vals, key="fc_khz")
    zr = sb.slider("PI 零点比 fc/fz", 2.0, 8.0, key="zero_ratio", step=0.5)
    delay = sb.slider("环路延迟 (采样)", 0, 3, key="delay")
    dt = sb.select_slider("TDC 分辨率 (ps)", [0.5, 1.0, 2.0, 5.0, 10.0],
                          key="dt_ps")
    dco = sb.selectbox("DCO 类型", ["lc", "ring"], key="dco",
                       format_func=lambda x: {"lc": "LC", "ring": "Ring"}[x])
    ref = sb.selectbox("参考源档位", ["premium", "good", "cheap", "none"],
                       key="ref")
    gain = sb.slider("环路增益误差 ×", 0.5, 2.0, key="gain_err", step=0.05)
    f_lo = sb.selectbox("抖动积分下限 (Hz)", [100.0, 1000.0, 10000.0],
                        key="f_lo_hz")
    sb.subheader("分数分频 / DSM")
    alpha = sb.select_slider("分数 α", alpha_vals, key="alpha")
    beta = sb.slider("DTC 残差 β (%)", 0.01, 5.0, key="beta_pct", step=0.01)
    order = sb.selectbox("DCO 量化 DSM 阶数", [0, 1, 2, 3],
                         key="dsm_order")
    sb.subheader("锁定瞬态")
    df0 = sb.slider("初始频偏 df0 (MHz)", -50.0, 50.0, key="df0_mhz", step=0.5)
    fc_acq = sb.select_slider("捕获带宽 fc_acq (kHz)",
                              [300, 600, 1000, 1500, 2000],
                              key="fc_acq_khz")
    mode = sb.selectbox("TDC 模式", ["clip", "wrap", "none"],
                        key="tdc_mode")
    clip = sb.select_slider("TDC 饱和 clip (±ps)",
                            [50.0, 100.0, 250.0, 500.0, 1000.0],
                            key="clip_ps")
    horizon = sb.slider("仿真时长 (µs)", 10.0, 200.0, key="horizon_us", step=10.0)

    p = Params(f0_ghz=f0, fc_khz=float(fc), zero_ratio=zr, delay=delay,
               dt_ps=dt, dco=dco, ref=ref, gain_err=gain, f_lo_hz=f_lo,
               alpha=alpha, beta_pct=beta, dsm_order=order,
               df0_mhz=df0, fc_acq_khz=float(fc_acq), clip_ps=clip,
               tdc_mode=mode, horizon_us=horizon)

    @st.cache_data(show_spinner=False)
    def cached(pp):
        return compute_all(pp)

    all_ = cached(p)
    noise, loop, dsm, tr = (all_["noise"], all_["loop"], all_["dsm"],
                            all_["transient"])
    j, m = noise["jitter"], loop["metrics"]
    spur1 = dsm["harmonics"][0]["spur_dbc"] if dsm["harmonics"] else None

    c = st.columns(5)
    c[0].metric(f"总抖动 ({noise['band_label']})",
                f"{j['total_fs']:.0f} fs")
    c[1].metric("相位裕度 PM", f"{m['pm_deg']:.0f}°" if m["pm_deg"]
                else "—")
    c[2].metric("分数杂散 (基波)",
                f"{spur1:.1f} dBc" if spur1 is not None else "—")
    lk = tr["metrics"]["settle_e10ps_us"]
    c[3].metric("锁定 |e|<10ps", f"{lk:.2f} µs" if lk is not None
                else "未锁定")
    c[4].metric("最优 fc (曲线)", f"{loop['best_fc']['fc_khz']:.0f} kHz")
    if alpha < dsm["danger_alpha"]:
        st.warning(f"α={alpha:g} < fc/f_ref={dsm['danger_alpha']:.4f}："
                   "分数杂散落在环路带宽内（Day 6 危险区），"
                   "靠 DTC 残差 β 决定杂散，环路几乎不抑制。")
    st.caption("双口径：PSD 抖动、杂散音调、TDC 死区极限环并列报告，"
               "不做 RSS 合并（Day 5/6 定稿）。")

    tab_pn, tab_loop, tab_dsm, tab_lock, tab_exp = st.tabs(
        ["相位噪声", "环路", "DSM 与杂散", "锁定瞬态", "导出与说明"])

    with tab_pn:
        rows = noise["spectrum"]
        fig = go.Figure()
        for key, name in (("total_db", "总"), ("ref_db", "参考"),
                          ("tdc_db", "TDC"), ("dco_db", "DCO"),
                          ("quant_db", "DCO 量化(未整形)")):
            fig.add_scatter(x=[r["f_hz"] for r in rows],
                            y=[r[key] for r in rows], name=name,
                            mode="lines")
        fig.update_layout(xaxis_type="log", xaxis_title="偏移 (Hz)",
                          yaxis_title="L(f) (dBc/Hz)",
                          title="输出相位噪声谱（各源经传递函数）",
                          height=460)
        st.plotly_chart(fig, width="stretch")
        comp = {k: j[k + "_fs"] for k in ("ref", "tdc", "dco", "quant")}
        fig2 = go.Figure(go.Bar(x=list(comp), y=list(comp.values())))
        fig2.update_layout(yaxis_title="抖动 (fs)",
                           title=f"抖动分量（{noise['band_label']}，"
                                 "方差相加）", height=320)
        st.plotly_chart(fig2, width="stretch")
        st.dataframe(j["bands"], width="stretch")

    with tab_loop:
        b = loop["bode"]
        fig = go.Figure()
        for key, name in (("open_mag_db", "|L| 开环"),
                          ("hlp_db", "|H_lp| 参考/TDC"),
                          ("hhp_db", "|H_hp| DCO")):
            fig.add_scatter(x=[r["f_hz"] for r in b],
                            y=[r[key] for r in b], name=name, mode="lines")
        fig.update_layout(xaxis_type="log", xaxis_title="频率 (Hz)",
                          yaxis_title="幅度 (dB)", height=420,
                          title="环路传递函数")
        st.plotly_chart(fig, width="stretch")
        st.write({
            "实际交越 fc (kHz)": (m["fc_hz"] or 0) / 1e3,
            "PM (°)": m["pm_deg"], "GM (dB)": m["gm_db"],
            "峰化 (dB)": m["peak_db"], "噪声带宽 (kHz)": m["nbw_hz"] / 1e3,
            "Kp (code/ps)": loop["kp"], "Ki (code/ps)": loop["ki"],
            "DCO 步长 (kHz)": loop["step_hz"] / 1e3,
            "最大闭环极点 |z|": loop["max_pole_mag"],
        })
        curve = loop["curve"]
        fig = go.Figure()
        for key, name in (("total_fs", "总"), ("ref_fs", "参考"),
                          ("tdc_fs", "TDC"), ("dco_fs", "DCO"),
                          ("quant_fs", "量化")):
            fig.add_scatter(x=[r["fc_khz"] for r in curve],
                            y=[r[key] for r in curve], name=name,
                            mode="lines")
        fig.add_vline(x=p.fc_khz, line_dash="dash")
        fig.update_layout(xaxis_type="log", xaxis_title="fc (kHz)",
                          yaxis_title="抖动 (fs)", height=420,
                          title="抖动 vs 环路带宽（虚线=当前 fc）")
        st.plotly_chart(fig, width="stretch")

    with tab_dsm:
        st.dataframe(dsm["harmonics"], width="stretch")
        st.write(f"α={alpha:g} 处达到 −60 dBc 需 β ≤ "
                 f"{dsm['beta_for_-60_pct']:.3f}%，−70 dBc 需 β ≤ "
                 f"{dsm['beta_for_-70_pct']:.3f}%（基波，Day 6 公式）。")
        fig = go.Figure(go.Scatter(
            x=[r["alpha"] for r in dsm["vs_alpha"]],
            y=[r["spur_dbc"] for r in dsm["vs_alpha"]], mode="lines"))
        fig.add_vline(x=dsm["danger_alpha"], line_dash="dash")
        fig.update_layout(xaxis_type="log", xaxis_title="α",
                          yaxis_title="杂散 (dBc)", height=400,
                          title="分数杂散 vs α（虚线 α=fc/f_ref）")
        st.plotly_chart(fig, width="stretch")
        fig = go.Figure(go.Scatter(
            x=[r["beta_pct"] for r in dsm["vs_beta"]],
            y=[r["spur_dbc"] for r in dsm["vs_beta"]], mode="lines"))
        fig.update_layout(xaxis_type="log", xaxis_title="β (%)",
                          yaxis_title="杂散 (dBc)", height=400,
                          title="分数杂散 vs DTC 残差 β")
        st.plotly_chart(fig, width="stretch")
        st.subheader("DCO 量化 DSM 阶数（Day 6：一阶最优）")
        st.dataframe(dsm["orders"], width="stretch")

    with tab_lock:
        fig = go.Figure()
        fig.add_scatter(x=tr["t_us"], y=tr["e_ps"], name="相位误差 e",
                        mode="lines")
        fig.add_scatter(x=tr["t_us"], y=tr["e_meas_ps"],
                        name="TDC 测量", mode="lines")
        fig.update_layout(xaxis_title="t (µs)", yaxis_title="ps",
                          height=400, title="锁定波形")
        st.plotly_chart(fig, width="stretch")
        fig = go.Figure(go.Scatter(x=tr["t_us"], y=tr["df_err_mhz"],
                                   mode="lines"))
        fig.update_layout(xaxis_title="t (µs)",
                          yaxis_title="频率误差 (MHz)", height=360,
                          title="频率误差")
        st.plotly_chart(fig, width="stretch")
        st.write({"变带宽 (当前 fc_acq)": tr["metrics"],
                  "不变带宽": tr["metrics_fixed_fc"]})

    with tab_exp:
        st.download_button("下载相位噪声谱 CSV", spectrum_csv(noise),
                           "adpll_spectrum.csv", "text/csv")
        st.download_button("下载锁定波形 CSV", transient_csv(tr),
                           "adpll_transient.csv", "text/csv")
        st.download_button("下载参数+结果 JSON", summary_json(p, all_),
                           "adpll_summary.json", "application/json")
        st.markdown(
            "### 模型与口径\n"
            "- 频域：Day 5 线性噪声传递（参考三档模板、TDC 白噪声地板、"
            "DCO Leeson 谱、未整形量化噪声）；抖动积分带见页首指标。\n"
            "- 杂散：Day 6 分频 DSM + DTC 残差公式；DCO 量化 DSM "
            "整形单独列表。\n"
            "- 瞬态：Day 7 时域递推（clip/wrap TDC、变带宽、"
            "conditional 抗饱和）；锁定判据 |e|<10 ps 且块平均 "
            "|Δf|<10 kHz。\n"
            "- 局限：行为级模型，未含 PVT/电源噪声、TDC INL 的谱内"
            "效应与死区极限环的 PSD（极限环残差见瞬态尾部 RMS）。\n"
            "- 运行：`pip install -r requirements.txt && "
            "streamlit run src/adpll_app.py`")


if __name__ == "__main__":
    main()
