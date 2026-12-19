#!/usr/bin/env python3
"""Day 9 paper-anchor comparison + figures.

Puts the Day 1 literature anchors through the Day 2-7 behavioral model
at matched (or explicitly approximated) conditions, and quantifies the
gap to advanced DTC-assisted fractional-N PLLs. All literature numbers
are from the Day 1 report (public abstracts / open access); integration
bands and reference frequencies differ per paper and are stated.

Outputs: day9_paper_anchors.json, day9_fig1_paper_gap.png,
day9_fig2_sensitivity.png (needs matplotlib; numbers still written
without it).
"""
import json
import math
import os
import sys
from dataclasses import replace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from noise_model import NoiseConfig, jitter, spectrum, optimal_fc
from dco_model import tdc_floor_db
from dsm_spur_model import spur_dbc, beta_for_spur

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")


def fom_db(jitter_fs, power_mw):
    """Standard jitter FoM: 20log10(sigma_t/1s) + 10log10(P/1mW)."""
    return 20 * math.log10(jitter_fs * 1e-15) + 10 * math.log10(power_mw)


def main():
    out = {}

    # --- 1. TDC in-band floor: formula vs model spectrum -------------
    cfg = NoiseConfig(f0=3.6e9, fc=600e3, ref="none", dco="lc",
                      dt_ps=1.0, include_quant=False)
    rows = spectrum(cfg, [10e3, 100e3, 300e3])
    out["tdc_floor"] = {
        "formula_db_3.6ghz_dt1ps": tdc_floor_db(3.6e9, 1e-12, 40e6),
        "model_tdc_db_at_offsets": {f"{int(r['f_hz']/1e3)}khz":
                                    r["tdc_db"] for r in rows},
        "model_total_db_at_offsets": {f"{int(r['f_hz']/1e3)}khz":
                                      r["total_db"] for r in rows},
    }

    # --- 2. GRO-TDC ADPLL anchor (IEEE Access 2024, open) ------------
    # 6.2 ps GRO-TDC, 3.6 GHz, 0.94 ps int / 0.99 ps frac rms,
    # ref spur -69.38 dBc, 12.22 mW, 65 nm. Ref freq not in abstract:
    # model at 40 MHz, sweep ref tier, optimize fc per tier.
    gro = {}
    for ref in ("none", "premium", "good", "cheap"):
        c = NoiseConfig(f0=3.6e9, dt_ps=6.2, ref=ref, dco="lc")
        fc_opt, r = optimal_fc(c)
        gro[ref] = {"fc_opt_khz": fc_opt / 1e3,
                    "total_fs": r["total_fs"], "tdc_fs": r["tdc_fs"],
                    "ref_fs": r["ref_fs"], "dco_fs": r["dco_fs"]}
    # bracket: paper DCO type / ref quality unknown from abstract;
    # ring DCO or degraded LC PN brackets the measured 0.94 ps
    for label, kw in (("ring/good", dict(dco="ring", ref="good")),
                      ("lc+10dB/good", dict(dco="lc", ref="good",
                                            dco_pn_shift_db=10.0)),
                      ("ring/cheap", dict(dco="ring", ref="cheap"))):
        c = NoiseConfig(f0=3.6e9, dt_ps=6.2, **kw)
        fc_opt, r = optimal_fc(c)
        gro[label] = {"fc_opt_khz": fc_opt / 1e3,
                      "total_fs": r["total_fs"], "tdc_fs": r["tdc_fs"],
                      "ref_fs": r["ref_fs"], "dco_fs": r["dco_fs"]}
    out["gro_tdc_anchor"] = {
        "paper": {"dt_ps": 6.2, "f0_ghz": 3.6, "jitter_int_ps": 0.94,
                  "jitter_frac_ps": 0.99, "ref_spur_dbc": -69.38,
                  "power_mw": 12.22},
        "model_by_ref_tier": gro,
        "note": "ref freq / integration band not in public abstract; "
                "model 40 MHz, 100 Hz-20 MHz, LC preset",
    }

    # --- 3. MASH dsm-TDC anchor (TU Delft abstract) ------------------
    # 50 MHz ref, 2 GHz out, 800 kHz BW, 420 fs (1 kHz-30 MHz),
    # in-band PN < -110 dBc/Hz, 10.7 mW. Model ref template is
    # anchored at a 40 MHz carrier; used as-is (approx, stated).
    mash = {}
    for ref in ("premium", "good"):
        for dt in (0.5, 1.0, 2.0):
            c = NoiseConfig(f0=2.0e9, fc=800e3, dt_ps=dt, ref=ref,
                            dco="lc", f_ref=50e6)
            r = jitter(c, f_lo=1e3, f_hi=30e6, n_grid=3000, bands=False)
            row = spectrum(c, [100e3])[0]
            mash[f"{ref}/dt{dt}"] = {"total_fs_1k_30M": r["total_fs"],
                                     "total_db_100khz": row["total_db"]}
    for label, kw in (("ring/good/dt1", dict(dco="ring", ref="good",
                                             dt_ps=1.0)),
                      ("lc+6dB/cheap/dt2",
                       dict(dco="lc", ref="cheap", dt_ps=2.0,
                            dco_pn_shift_db=6.0))):
        c = NoiseConfig(f0=2.0e9, fc=800e3, f_ref=50e6, **kw)
        r = jitter(c, f_lo=1e3, f_hi=30e6, n_grid=3000, bands=False)
        mash[label] = {"total_fs_1k_30M": r["total_fs"]}
    out["mash_dsm_tdc_anchor"] = {
        "paper": {"f_ref_mhz": 50, "f0_ghz": 2.0, "bw_khz": 800,
                  "jitter_fs_1k_30M": 420, "inband_pn_dbc_hz": -110,
                  "power_mw": 10.7},
        "model": mash,
    }

    # --- 4. Bandpass dsm-TDC anchor (Electronics 2026, open) ---------
    # 3.2 GHz, in-band PN -120 dBc/Hz @1 MHz, BW > 1 MHz.
    bp = {}
    for fc in (600e3, 1e6, 1.5e6):
        for ref in ("premium", "good"):
            c = NoiseConfig(f0=3.2e9, fc=fc, dt_ps=1.0, ref=ref,
                            dco="lc")
            row = spectrum(c, [1e6])[0]
            bp[f"fc{int(fc/1e3)}k/{ref}"] = {
                "total_db_1mhz": row["total_db"],
                "tdc_db_1mhz": row["tdc_db"],
                "dco_db_1mhz": row["dco_db"],
                "ref_db_1mhz": row["ref_db"]}
    out["bandpass_dsm_tdc_anchor"] = {
        "paper": {"f0_ghz": 3.2, "pn_1mhz_dbc_hz": -120,
                  "tdc_rms_noise_fs_1mhz": 183},
        "model": bp,
        "tdc_floor_formula_db_3.2ghz_dt1ps":
            tdc_floor_db(3.2e9, 1e-12, 40e6),
    }

    # --- 5. Gap to advanced DTC-assisted PLLs ------------------------
    # Best this model can do (premium ref, dt 0.5 ps, optimized fc)
    # vs ISSCC 2024/25 DTC-assisted silicon (34-96 fs, spur -61..-75).
    best_cfg = NoiseConfig(f0=3.6e9, dt_ps=0.5, ref="premium",
                           dco="lc", zero_ratio=8.0)
    fc_opt, r_best = optimal_fc(best_cfg)
    default = jitter(NoiseConfig(f0=3.6e9, fc=600e3, ref="good",
                                 dco="lc", dt_ps=1.0),
                     n_grid=3000, bands=False)
    out["advanced_gap"] = {
        "model_default_fs": default["total_fs"],
        "model_best_fs": r_best["total_fs"],
        "model_best_fc_khz": fc_opt / 1e3,
        "model_best_components_fs": {k: r_best[k] for k in
                                     ("ref_fs", "tdc_fs", "dco_fs",
                                      "quant_fs")},
        "paper_range_fs": [34, 96],
        "paper_spur_range_dbc": [-75, -61],
        "model_spur_alpha0.001_beta1pct_dbc":
            spur_dbc(0.001, 0.01)[0][1],
        "beta_pct_for_-61dbc_alpha0.001":
            beta_for_spur(-61.0, 0.001) * 100,
        "beta_pct_for_-70dbc_alpha0.001":
            beta_for_spur(-70.0, 0.001) * 100,
        "fom_sensitivity_db": {
            f"{j}fs": {f"{p}mw": fom_db(j, p) for p in (5, 10, 20)}
            for j in (round(default["total_fs"]),
                      round(r_best["total_fs"]), 96, 57.3, 34)},
        "note": "model has no power model; FoM rows are sensitivity "
                "at assumed power, not a silicon claim. Advanced "
                "papers mostly use ~100 MHz ref + DTC cancellation; "
                "this spec is 40 MHz ref, plain TDC.",
    }

    # --- 6. One-at-a-time sensitivity around the default -------------
    base = NoiseConfig(f0=3.6e9, fc=600e3, ref="good", dco="lc",
                       dt_ps=1.0)
    base_fs = jitter(base, n_grid=2000, bands=False)["total_fs"]
    variants = {
        "ref premium": replace(base, ref="premium"),
        "ref cheap": replace(base, ref="cheap"),
        "dt 0.5ps": replace(base, dt_ps=0.5),
        "dt 2ps": replace(base, dt_ps=2.0),
        "dt 5ps": replace(base, dt_ps=5.0),
        "DCO ring": replace(base, dco="ring"),
        "DCO PN +3dB": replace(base, dco_pn_shift_db=3.0),
        "DCO PN -3dB": replace(base, dco_pn_shift_db=-3.0),
        "fc 300k": replace(base, fc=300e3),
        "fc 1MHz": replace(base, fc=1e6),
        "fc 2MHz": replace(base, fc=2e6),
        "zero_ratio 2": replace(base, zero_ratio=2.0),
        "zero_ratio 8": replace(base, zero_ratio=8.0),
        "delay 2": replace(base, delay=2),
        "gain x0.5": replace(base, gain_err=0.5),
        "gain x2": replace(base, gain_err=2.0),
        "f0 2.4GHz": replace(base, f0=2.4e9),
        "f0 5GHz": replace(base, f0=5.0e9),
    }
    sens = {}
    for name, c in variants.items():
        fs = jitter(c, n_grid=2000, bands=False)["total_fs"]
        sens[name] = {"total_fs": fs, "delta_pct":
                      (fs / base_fs - 1) * 100}
    out["sensitivity"] = {"base_fs": base_fs, "variants": sens}

    with open(os.path.join(DATA, "day9_paper_anchors.json"), "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))

    # --- figures ------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib missing, figures skipped")
        return

    # fig1: jitter ladder model vs paper
    labels = ["ISSCC25\nmultipath", "ISSCC24\nDTC", "ISSCC24\nRLS cal",
              "ISSCC24\ncascaded", "model best\nprem/dt0.5",
              "model default\ngood/dt1", "MASH\nDSM-TDC*",
              "GRO-TDC"]
    vals = [34, 57.3, 88, 143.7, r_best["total_fs"],
            default["total_fs"], 420, 940]
    colors = ["#7f7f7f"] * 4 + ["#1f77b4", "#ff7f0e"] + ["#7f7f7f"] * 2
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.bar(labels, vals, color=colors)
    ax.set_yscale("log")
    ax.set_ylabel("rms jitter (fs, log)")
    ax.set_title("Day 9: model vs paper jitter anchors "
                 "(bands/refs differ, see report; *1k-30MHz)")
    for i, v in enumerate(vals):
        ax.text(i, v * 1.12, f"{v:.0f}", ha="center", fontsize=9)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "day9_fig1_paper_gap.png"), dpi=150)
    plt.close(fig)

    # fig2: sensitivity tornado
    items = sorted(sens.items(), key=lambda kv: kv[1]["delta_pct"])
    fig, ax = plt.subplots(figsize=(8.5, 5))
    ax.barh([k for k, _ in items],
            [v["delta_pct"] for _, v in items],
            color=["#2ca02c" if v["delta_pct"] < 0 else "#d62728"
                   for _, v in items])
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("total jitter change vs default 208 fs (%)")
    ax.set_title("Day 9: one-at-a-time sensitivity (100 Hz-20 MHz, "
                 "good/LC/dt1ps/fc600k)")
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "day9_fig2_sensitivity.png"),
                dpi=150)
    plt.close(fig)
    print("figures written")


if __name__ == "__main__":
    main()
