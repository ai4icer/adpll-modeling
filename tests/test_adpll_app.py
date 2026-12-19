#!/usr/bin/env python3
"""Day 8 tests: UI compute layer vs Day 5/6/7 headline anchors + corners.
Run: python3 tests/test_adpll_app.py   (no Streamlit needed for these)"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

from adpll_app import (Params, compute_all, compute_dsm, compute_loop,
                       compute_noise, compute_transient, spectrum_csv,
                       summary_json, transient_csv)


def main():
    fails = []
    def check(name, cond, detail=""):
        print(("PASS" if cond else "FAIL"), name, detail)
        if not cond:
            fails.append(name)

    t0 = time.time()
    d = compute_all(Params())
    print(f"compute_all default: {time.time()-t0:.2f}s")
    j = d["noise"]["jitter"]
    # Day 5: fc=600k good/LC/dt1 total 208.5 fs (556k optimum 208.3)
    check("day5 jitter@600k", abs(j["total_fs"] - 208.5) < 1.5, f"{j['total_fs']:.1f}fs")
    j556 = compute_noise(Params(fc_khz=556.0))["jitter"]
    check("day5 jitter@556k", abs(j556["total_fs"] - 208.3) < 1.5, f"{j556['total_fs']:.1f}fs")
    check("components RSS", abs(math.sqrt(sum(j[k]**2 for k in
          ("ref_fs","tdc_fs","dco_fs","quant_fs"))) - j["total_fs"]) < 0.01)
    check("spectrum rows", len(d["noise"]["spectrum"]) == 321)
    check("bands present", len(j["bands"]) >= 5)

    lp = d["loop"]
    check("PM sane", 40 < lp["metrics"]["pm_deg"] < 80, f"{lp['metrics']['pm_deg']:.1f}")
    check("poles stable", lp["max_pole_mag"] < 1.0, f"{lp['max_pole_mag']:.4f}")
    check("best fc near 556k", 300 < lp["best_fc"]["fc_khz"] < 900,
          f"{lp['best_fc']['fc_khz']:.0f}kHz {lp['best_fc']['total_fs']:.1f}fs")

    dsm = d["dsm"]
    # Day 6: alpha=0.001 beta=1% fc=556k -> -39.8 dBc @40kHz; at 600k similar
    check("day6 spur", abs(dsm["harmonics"][0]["spur_dbc"] + 39.8) < 1.0,
          f"{dsm['harmonics'][0]['spur_dbc']:.1f}dBc")
    check("spur offset", abs(dsm["harmonics"][0]["offset_khz"] - 40) < 0.1)
    o = {r["order"]: r for r in dsm["orders"]}
    check("dsm order1 best", o[1]["total_fs"] == min(r["total_fs"] for r in o.values()),
          str({k: round(v["total_fs"],1) for k,v in o.items()}))
    check("beta -60", 0.05 < dsm["beta_for_-60_pct"] < 0.2,
          f"{dsm['beta_for_-60_pct']:.3f}%")

    tr = d["transient"]
    check("day7 gear locks", tr["metrics"]["locked"] is True,
          f"e10={tr['metrics']['settle_e10ps_us']}us")
    check("gear faster than fixed",
          (tr["metrics"]["settle_e10ps_us"] or 1e9) <=
          (tr["metrics_fixed_fc"]["settle_e10ps_us"] or 1e9),
          f"{tr['metrics']['settle_e10ps_us']} vs {tr['metrics_fixed_fc']['settle_e10ps_us']}")

    # UI corner sweep: every slider extreme must compute finite numbers
    corners = [Params(f0_ghz=2.4, fc_khz=10.0, dt_ps=10.0, ref="cheap", dco="ring"),
               Params(f0_ghz=5.0, fc_khz=2000.0, dt_ps=0.5, ref="premium", delay=3),
               Params(fc_khz=2000.0, gain_err=2.0, delay=2, alpha=0.5, beta_pct=5.0),
               Params(alpha=0.0001, beta_pct=0.01, df0_mhz=-50.0, tdc_mode="wrap"),
               Params(df0_mhz=50.0, clip_ps=50.0, fc_acq_khz=600.0, ref="none")]
    for i, p in enumerate(corners):
        r = compute_all(p)
        vals = [r["noise"]["jitter"]["total_fs"], r["loop"]["max_pole_mag"],
                r["dsm"]["harmonics"][0]["spur_dbc"]]
        check(f"corner{i} finite", all(math.isfinite(v) for v in vals), str(vals))

    check("csv export", spectrum_csv(d["noise"]).count("\n") > 300
          and transient_csv(tr).count("\n") > 2000)
    check("json export", '"total_fs"' in summary_json(Params(), d))
    print("FAILURES:", fails or "none")
    raise SystemExit(1 if fails else 0)


if __name__ == "__main__":
    main()
