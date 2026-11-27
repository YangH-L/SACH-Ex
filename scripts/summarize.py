#!/usr/bin/env python3
"""Prints the summary numbers quoted in the text of the experiments section.

usage: python3 -I scripts/summarize.py <results_dir>
"""
import io
import math
import os
import sys

import pandas as pd

RES = sys.argv[1]


def read(name):
    p = os.path.join(RES, name + ".csv")
    if not os.path.exists(p):
        return None
    # older versions of sach_exp wrote the model name "CSH-(k,P)-core" unquoted
    txt = open(p).read().replace("CSH-(k,P)-core", "CSH-core")
    return pd.read_csv(io.StringIO(txt))


def hdr(t):
    print("\n== " + t)


b = read("build")
if b is not None:
    hdr("construction (full depth): union-find vs recursive peeling")
    f = b[b.kcap == -1].copy()
    f["sp"] = f.t_forest_peel / f.t_forest
    done = f[f.t_forest_peel > 0]
    unf = f[f.t_forest_peel < 0]
    for _, r in f.iterrows():
        print(f"  {r.dataset:13s} {r.metapath:10s} lv={int(r.levels):5d} uf={r.t_forest:9.3f}s "
              f"peel={r.t_forest_peel:9.2f}s sp={r.t_forest_peel / r.t_forest:8.1f}")
    print(f"  finished: {len(done)}  speedup min {done.sp.min():.2f} median {done.sp.median():.1f} "
          f"max {done.sp.max():.0f}; unfinished (> budget): {len(unf)} of {len(f)}")
    c = b[b.kcap == 64]
    print("  K=64 total build time range: %.3f - %.1f s" % (c.t_total.min(), c.t_total.max()))
    big = b[(b.kcap == 64) & b.dataset.isin(["dblp_full", "foursquare"])]
    for _, r in big.iterrows():
        print(f"  big {r.dataset} {r.metapath}: total {r.t_total:.1f}s forest {r.t_forest:.1f}s "
              f"peel {r.t_forest_peel:.1f} hsci {r.hsci_MB:.0f}MB hscci {r.hscci_MB:.0f}MB EP {r.EP_MB:.0f}MB "
              f"peak {r.peak_MB:.0f}MB")
    c = c.copy()
    c["r_hsci"] = c.hsci_MB / c.EP_MB
    c["r_hscci"] = c.hscci_MB / c.EP_MB
    c["r_hh"] = c.hsci_MB / c.hscci_MB
    print("  HSCI/HSCCI size ratio: median %.1f max %.1f" % (c.r_hh.median(), c.r_hh.max()))
    print("  HSCCI smaller than E_P on %d of %d; HSCI smaller than E_P on %d" %
          ((c.r_hscci < 1).sum(), len(c), (c.r_hsci < 1).sum()))
    dense = c[c.EP_MB > 15]
    for _, r in dense.iterrows():
        print(f"  dense {r.dataset} {r.metapath}: hsci {r.hsci_MB:.1f} hscci {r.hscci_MB:.1f} EP {r.EP_MB:.1f}")

q = read("query")
if q is not None:
    hdr("query times (ms per query)")
    q = q[q.nq > 0].copy()
    for col in ["HSCI_ms", "HSCCI_F_ms", "HSCCI_M_ms", "HSCQ_ms", "HSCAQ_ms", "Basic_ms"]:
        q[col] = pd.to_numeric(q[col], errors="coerce")
    print("  HSCI: min %.4f median %.4f max %.3f ms" % (q.HSCI_ms.min(), q.HSCI_ms.median(), q.HSCI_ms.max()))
    q["us_per_member"] = 1000 * q.HSCI_ms / q.avg_size
    print("  HSCI us per answer vertex: median %.3f max %.3f" % (q.us_per_member.median(), q.us_per_member.max()))
    for a, bcol in [("HSCCI_F_ms", "HSCI_ms"), ("HSCCI_M_ms", "HSCCI_F_ms"), ("HSCQ_ms", "HSCI_ms"),
                    ("HSCAQ_ms", "HSCQ_ms"), ("Basic_ms", "HSCQ_ms"), ("Basic_ms", "HSCI_ms")]:
        r = (q[a] / q[bcol]).replace([math.inf], math.nan).dropna()
        if len(r):
            print(f"  {a}/{bcol}: min {r.min():.2f} median {r.median():.1f} max {r.max():.0f} (n={len(r)})")
    print("  HSCQ: min %.2f median %.1f max %.0f ms; Basic: min %.0f median %.0f max %.0f ms" %
          (q.HSCQ_ms.min(), q.HSCQ_ms.median(), q.HSCQ_ms.max(), q.Basic_ms.min(), q.Basic_ms.median(),
           q.Basic_ms.max()))
    print("  mismatches: %d" % q.mismatch.sum())
    print("  HSCQ unfinished (no query in budget):", int(q.HSCQ_ms.isna().sum()), " Basic:", int(q.Basic_ms.isna().sum()))

e = read("effect")
if e is not None:
    hdr("effectiveness")
    h = e[e.model == "HSC"].set_index(["dataset", "metapath", "k"])
    c = e[e.model == "CSH-core"].set_index(["dataset", "metapath", "k"])
    j = h.join(c, lsuffix="_h", rsuffix="_c", how="inner")
    j["size_ratio"] = j.avg_size_c / j.avg_size_h
    print("  CSH/HSC size ratio: min %.1f median %.1f max %.0f" % (j.size_ratio.min(), j.size_ratio.median(),
                                                                 j.size_ratio.max()))
    print("  >median share HSC: min %.2f median %.2f; CSH: min %.2f median %.2f max %.2f" %
          (j.avg_frac_above_global_median_h.min(), j.avg_frac_above_global_median_h.median(),
           j.avg_frac_above_global_median_c.min(), j.avg_frac_above_global_median_c.median(),
           j.avg_frac_above_global_median_c.max()))
    print("  min significance HSC/CSH: median ratio %.2f" % ((j.avg_min_w_h / j.avg_min_w_c).median()))
    for r in (1, 10, 100):
        t = e[e.model == f"TopR-IC(r={r})-coverage"]
        if not t.empty:
            print(f"  top-{r} coverage: min {100 * t.avg_size.min():.0f}% median {100 * t.avg_size.median():.0f}% "
                  f"max {100 * t.avg_size.max():.0f}%")

m = read("maint")
if m is not None:
    hdr("maintenance")
    piv = m.pivot_table(index=["dataset", "metapath", "ops", "batch"], columns="mode", values="avg_batch_ms")
    for col in ["inc", "hscci", "rebuild", "rebuild_c", "comp"]:
        if col not in piv:
            piv[col] = math.nan
    piv["sp_i"] = piv.rebuild / piv.inc
    piv["sp_c"] = piv.rebuild_c / piv.hscci
    piv["sp_comp"] = piv.comp / piv.inc
    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", 500)
    print(piv[["inc", "rebuild", "sp_i", "hscci", "rebuild_c", "sp_c", "comp", "sp_comp"]].round(2).to_string())
    for B in (1, 10, 100, 1000):
        x = piv.xs(B, level="batch")
        print(f"  B={B}: HSCI speedup min {x.sp_i.min():.2f} median {x.sp_i.median():.1f} max {x.sp_i.max():.0f}; "
              f"HSCCI min {x.sp_c.min():.2f} median {x.sp_c.median():.1f} max {x.sp_c.max():.0f}")
    mix = piv.xs("mix", level="ops")
    print("  mix: worst slowdown HSCI %.2f HSCCI %.2f" % ((1 / mix.sp_i).max(), (1 / mix.sp_c).max()))

a = read("ablation")
if a is not None:
    hdr("ablation (ms per batch)")
    piv = a.pivot_table(index=["dataset", "metapath", "ops", "batch"], columns="mode", values="avg_batch_ms")
    for col in ["nocert", "inc_full", "tree"]:
        piv[col + "/inc"] = piv[col] / piv["inc"]
    print(piv.round(2).to_string())
    for col in ["nocert", "inc_full", "tree"]:
        r = piv[col + "/inc"]
        print(f"  {col}/inc: min {r.min():.2f} median {r.median():.2f} max {r.max():.1f}")

d = read("dist_effect")
if d is not None:
    hdr("significance distributions")
    for (ds, mp, k), g in d[d.k == 8].groupby(["dataset", "metapath", "k"]):
        h = g[g.model == "HSC"].iloc[0]
        c = g[g.model == "CSH-core"].iloc[0]
        print(f"  {ds:24s} {mp:10s} HSC size {h.avg_size:9.1f} CSH {c.avg_size:9.1f} "
              f">med {h.avg_frac_above_global_median:.2f}/{c.avg_frac_above_global_median:.2f}")
dm = read("dist_maint")
if dm is not None:
    piv = dm.pivot_table(index=["dataset", "metapath", "batch"], columns="mode", values="avg_batch_ms")
    piv["sp_i"] = piv.rebuild / piv.inc
    piv["sp_c"] = piv.rebuild_c / piv.hscci
    print(piv.round(2).to_string())

s = read("stability")
if s is not None:
    hdr("stability")
    for (ds, mp), g in s.groupby(["dataset", "metapath"]):
        for model in ["HSC", "CSH"]:
            gm = g[g.model == model]
            last = gm[gm.step == gm.step.max()].iloc[0]
            print(f"  {ds:13s} {mp:10s} {model}: jac_prev mean {gm.jac_prev.mean():.3f} min {gm.jac_prev.min():.3f} "
                  f"jac_init(last) {last.jac_init:.3f} changed {gm.frac_changed.mean():.2f} lost {gm.frac_lost.mean():.2f}")

ss, sb, sm = read("scale_stats"), read("scale_build"), read("scale_maint")
if ss is not None:
    hdr("scalability")
    print(ss[["dataset", "metapath", "vertices", "edges", "anchors", "E_P", "max_core"]].to_string())
if sb is not None:
    print(sb[["dataset", "metapath", "t_proj", "t_core", "t_sigma", "t_forest", "t_total", "hsci_MB", "hscci_MB",
              "EP_MB", "peak_MB"]].to_string())
if sm is not None:
    piv = sm.pivot_table(index=["dataset", "metapath", "batch"], columns="mode", values="avg_batch_ms")
    piv["sp_i"] = piv.rebuild / piv.inc
    piv["sp_c"] = piv.rebuild_c / piv.hscci
    print(piv.round(2).to_string())
