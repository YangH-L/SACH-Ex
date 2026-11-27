#!/usr/bin/env python3
"""Every experimental number quoted in the text of the paper, computed from a results
directory with the same conventions as plots.py (speedup = mean rebuild time / mean
maintenance time). Run on the l-version results to check that each formula reproduces
the l text, then on results_m for the m version.

usage: python3 -I scripts/numbers_m.py <results_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

R = sys.argv[1]


def rd(n):
    p = os.path.join(R, n + ".csv")
    if not os.path.exists(p):
        return None
    t = open(p).read().replace("CSH-(k,P)-core", "CSH-core")
    import io
    return pd.read_csv(io.StringIO(t))


def rng(s, f="{:.2f}"):
    s = pd.Series(s).dropna()
    return f"{f.format(s.min())}–{f.format(s.max())}" if len(s) else "--"


def arg(s, fn):
    s = pd.Series(s).dropna()
    return s.idxmax() if fn == "max" else s.idxmin()


P = print
REP = [("douban_movie", "A-M-D-M-A"), ("douban_book", "A-B-P-B-A"), ("yelp", "B-U-B"), ("lastfm", "A-U-A"),
       ("aminer", "A-P-A"), ("aminer", "A-P-A-P-A"), ("dblp", "A-P-A-P-A"), ("amazon", "I-V-I"),
       ("imdb", "A-M-D-M-A"), ("pubmed", "G-C-G"), ("dblp_full", "A-P-A"), ("foursquare", "U-R-V-R-U")]

# ------------------------------------------------------------------ effectiveness
e = rd("effect")
if e is not None:
    P("== EFFECT (k=8, representative meta-paths)")
    rows = []
    for d, mp in REP:
        g = e[(e.dataset == d) & (e.metapath == mp) & (e.k == 8)]
        if g.empty:
            continue
        h = g[g.model == "HSC"].iloc[0]; c = g[g.model == "CSH-core"].iloc[0]
        cov = {r: g[g.model == f"TopR-IC(r={r})-coverage"].avg_size for r in (10, 100)}
        rows.append(dict(d=d, mp=mp, hs=h.avg_size, cs=c.avg_size, hmin=h.avg_min_w, cmin=c.avg_min_w,
                         hmed=100 * h.avg_frac_above_global_median, cmed=100 * c.avg_frac_above_global_median,
                         c10=100 * float(cov[10].iloc[0]) if len(cov[10]) else np.nan,
                         c100=100 * float(cov[100].iloc[0]) if len(cov[100]) else np.nan))
    t = pd.DataFrame(rows).set_index(["d", "mp"])
    for k in [("douban_movie", "A-M-D-M-A"), ("douban_book", "A-B-P-B-A"), ("lastfm", "A-U-A")]:
        P(f"  min signif {k}: HSC {t.loc[k].hmin:.3f}  CSH {t.loc[k].cmin:.3f}")
    P(f"  >med: HSC>=CSH on all rows: {(t.hmed.round(0) >= t.cmed.round(0)).all()} ; median HSC {t.hmed.median():.1f} CSH {t.cmed.median():.1f}")
    P(f"  size HSC/CSH: median {(t.hs / t.cs).median():.2f} range {rng(t.hs / t.cs)} ; HSC >= 1000 on {(t.hs >= 1000).sum()}/{len(t)}")
    na = t.drop(index=("amazon", "I-V-I"), errors="ignore")
    P(f"  top-10 cov: max excl. Amazon {na.c10.max():.1f}% (at {na.c10.idxmax()}); Amazon {t.loc[('amazon','I-V-I')].c10:.1f}% ; top-100 range {t.c100.min():.0f}-{t.c100.max():.0f}%")

# ---------------------------------------------------------------------- queries
q = rd("query")
if q is not None:
    P("== QUERY")
    q = q.copy()
    q["ns_per"] = q.HSCI_ms * 1e6 / q.avg_size
    P(f"  HSCI per query: {q.HSCI_ms.min()*1e3:.3f} us – {q.HSCI_ms.max():.3f} ms ; ns/member median {q.ns_per.median():.2f}")
    big = q[(q.k == 8) & (q.set_index(['dataset','metapath']).index.isin([('aminer','A-P-A-P-A'),('dblp_full','A-P-A'),('dblp_full','A-P-A-P-A'),('foursquare','U-R-V-R-U')]))]
    P(f"  big answers k=8: sizes {rng(big.avg_size,'{:,.0f}')} ns/member {rng(big.ns_per)}")
    P("   " + "; ".join(f"{d} {mp}: {s:,.0f} members {n:.2f} ns" for d, mp, s, n in zip(big.dataset, big.metapath, big.avg_size, big.ns_per)))
    r = q.HSCCI_F_ms / q.HSCI_ms
    P(f"  HSCCI_F/HSCI median {r.median():.0f}x ; HSCCI_F max {q.HSCCI_F_ms.max()/1e3:.2f} s at {tuple(q.loc[q.HSCCI_F_ms.idxmax(),['dataset','metapath','k']])} size {q.loc[q.HSCCI_F_ms.idxmax(),'avg_size']:,.0f}")
    P(f"  HSCCI_F/HSCCI_M median {(q.HSCCI_F_ms/q.HSCCI_M_ms).median():.1f}x")
    P(f"  HSCQ/HSCAQ median {(q.HSCQ_ms/q.HSCAQ_ms).median():.1f}x ; Basic/HSCQ median {(q.Basic_ms/q.HSCQ_ms).median():.1f}x max {(q.Basic_ms/q.HSCQ_ms).max():.0f}x at {tuple(q.loc[(q.Basic_ms/q.HSCQ_ms).idxmax(),['dataset','metapath','k']])}")
    a = q[(q.dataset == 'aminer') & (q.metapath == 'A-P-A') & (q.k >= 16)]
    P(f"  AMiner A-P-A k>=16: HSCQ {rng(a.HSCQ_ms,'{:.0f}')} ms, HSCCI_F {rng(a.HSCCI_F_ms,'{:.3f}')} ms, HSCI max {a.HSCI_ms.max()*1e3:.3f} us")
    P(f"  query mismatches total: {q.mismatch.sum()}")

# ------------------------------------------------------------- construction/size
b = rd("build"); b64 = rd("build64")
if b is not None:
    P("== BUILD (full levels; peel budget 300 s)")
    f0 = b[b.kcap == -1].drop_duplicates(["dataset", "metapath"], keep="last")
    c0 = b[b.kcap == 64].drop_duplicates(["dataset", "metapath"], keep="last")
    c0 = c0[~c0.set_index(["dataset", "metapath"]).index.isin(f0.set_index(["dataset", "metapath"]).index)]
    full = pd.concat([f0, c0]).copy()
    fin = full[full.t_forest_peel > 0]; nf = full[~(full.t_forest_peel > 0)]
    sp = fin.t_forest_peel / fin.t_forest
    P(f"  meta-paths {len(full)}; peel finished {len(fin)} (UF faster on all: {(sp > 1).all()}); not finished {len(nf)}, UF {rng(nf.t_forest,'{:.1f}')} s")
    P(f"  UF speedup max {sp.max():.0f}x")
    for d in ["douban_movie", "aminer", "dblp"]:
        s = sp[fin.dataset == d]
        P(f"   {d}: " + ", ".join(f"{m}:{v:.1f}" for m, v in zip(fin[fin.dataset == d].metapath, s)))
if b64 is not None:
    c = b64[b64.kcap == 64].drop_duplicates(["dataset", "metapath"], keep="last").copy()
    med = c[~c.dataset.isin(["dblp_full", "foursquare"])]
    P(f"== BUILD K=64: max total medium HINs {med.t_total.max():.1f} s at {tuple(med.loc[med.t_total.idxmax(),['dataset','metapath']])}")
    for d, mp in [("dblp_full", "A-P-A-P-A")]:
        x = c[(c.dataset == d) & (c.metapath == mp)]
        if len(x):
            x = x.iloc[0]; P(f"  {d} {mp}: total {x.t_total:.1f} s, sigma share {100*x.t_sigma/x.t_total:.0f}%, forest share {100*x.t_forest/x.t_total:.0f}%")
    P(f"  sigma/forest shares over all: sigma {rng(100*c.t_sigma/c.t_total,'{:.0f}')}% forest {rng(100*c.t_forest/c.t_total,'{:.0f}')}%")
    P("== SIZE (K=64)")
    r = c.hsci_MB / c.hscci_MB
    P(f"  HSCI/HSCCI median {r.median():.2f} max {r.max():.1f} at {tuple(c.loc[r.idxmax(),['dataset','metapath']])}; HSCCI>HSCI on {(c.hscci_MB > c.hsci_MB).sum()}")
    r2 = c.hsci_MB / c.EP_MB
    P(f"  HSCI>EP on {(r2 > 1).sum()}/{len(c)}, max {r2.max():.1f} at {tuple(c.loc[r2.idxmax(),['dataset','metapath']])}; HSCI/EP median {r2.median():.2f}")
    x = c[(c.dataset == 'dblp') & (c.metapath == 'A-P-C-P-A')]
    if len(x): P(f"  DBLP-S A-P-C-P-A: HSCI {x.hsci_MB.iloc[0]:.1f} MB, EP {x.EP_MB.iloc[0]:.0f} MB")
    r3 = c.hscci_MB / c.EP_MB
    P(f"  HSCCI<EP on {(r3 < 1).sum()}, median ratio {r3.median():.2f}")
    if b is not None:
        f = b[b.kcap == -1].drop_duplicates(["dataset", "metapath"], keep="last").set_index(["dataset", "metapath"])
        j = c.set_index(["dataset", "metapath"]).join(f[["t_total", "levels"]], rsuffix="_full", how="inner")
        j = j[j.levels_full <= 64] if 'levels_full' in j else j[j.levels <= 64]
        rel = 100*((j.t_total-j.t_total_full).abs()/j[['t_total','t_total_full']].min(axis=1))
        P(f"  totals of the two runs where same config (full levels<=64): max rel diff {rel.max():.0f}% over {len(j)} ; per pair " + ", ".join(f"{a}/{b2}:{v:.0f}%" for (a,b2),v in rel.items()))

# ------------------------------------------------------------------ maintenance
m = rd("maint")
if m is not None:
    P("== MAINT")
    m = m.copy()
    piv = m.pivot_table(index=["dataset", "metapath", "ops", "batch"], columns="mode", values="avg_batch_ms", aggfunc="first")
    piv["sh"] = piv.rebuild / piv.inc; piv["sc"] = piv.rebuild_c / piv.hscci
    if "comp" in piv: piv["comp_inc"] = piv.comp / piv.inc
    inc = m[m["mode"] == "inc"].set_index(["dataset", "metapath", "ops", "batch"])
    for d, mp in [("aminer", "A-P-A"), ("douban_movie", "A-M-D-M-A")]:
        x = inc.loc[(d, mp)]
        b1 = x.xs(1, level="batch")
        amp = (b1.dE_ins + b1.dE_del) / b1.hin_changes_per_batch; sg = b1.sigma_changes / b1.hin_changes_per_batch
        P(f"  {d} {mp} B=1 per HIN update: proj.edges by op {dict(amp.round(1))} ; sigma by op {dict(sg.round(1))}")
        p1 = piv.loc[(d, mp)].xs(1, level="batch").drop(index="mix", errors="ignore")
        P(f"   single (5 types): HSCI {rng(p1.sh,'{:.1f}')}  HSCCI {rng(p1.sc,'{:.1f}')}")
        if "comp_inc" in piv:
            cc = piv.loc[(d, mp)].comp_inc.dropna(); P(f"   comp/inc {rng(cc,'{:.1f}')} over {len(cc)}")
        pa = piv.loc[(d, mp)]
        for B in (10, 100, 1000):
            pb = pa.xs(B, level="batch")
            P(f"   B={B}: HSCI faster on {(pb.sh >= 1).sum()}/{len(pb)}, HSCCI faster on {(pb.sc >= 1).sum()}/{len(pb)}")
        P(f"   worst slowdown any type: HSCI {1/pa.sh.min():.2f} HSCCI {1/pa.sc.min():.2f}")
    a = piv.loc[("aminer", "A-P-A", "del", 1)]
    P(f"  AMiner A-P-A del B=1: HSCI {a.inc:.2f} ms, HSCCI {a.hscci*1e3:.1f} us, rebuild HSCI {a.rebuild:.0f} ms")
    if "comp_inc" in piv:
        cc = piv.comp_inc.dropna(); P(f"  CompRe/HSCI over all comp configs: {rng(cc,'{:.1f}')} (n={len(cc)})")
    b64x = rd("build64").drop_duplicates(["dataset", "metapath"], keep="last").set_index(["dataset", "metapath"])
    x = inc.loc[("douban_movie", "A-M-D-M-A", "mix", 100)]
    P(f"  Douban AMDMA mix B=100 sigma changes {x.sigma_changes:,.0f} of {b64x.loc[('douban_movie','A-M-D-M-A')].sigma_entries:,.0f}")
    mx = piv.xs("mix", level="ops")
    g1 = inc.xs(("mix", 1), level=("ops", "batch"))
    amp = (g1.dE_ins + g1.dE_del) / g1.hin_changes_per_batch
    P(f"  amp (mix B=1) {rng(amp,'{:.1f}')}")
    m1 = mx.xs(1, level="batch")
    P(f"  single mixed: HSCI {rng(m1.sh,'{:.1f}')}  HSCCI {rng(m1.sc,'{:.1f}')}")
    o1 = piv.xs(1, level="batch")
    o5 = o1[o1.index.get_level_values("ops") != "mix"]
    P(f"  single, 5 types (Table single): HSCI {rng(o5.sh,'{:.2f}')} median {o5.sh.median():.1f} (n={o5.sh.notna().sum()}) argmin {arg(o5.sh,'min')} argmax {arg(o5.sh,'max')}")
    P(f"                                  HSCCI {rng(o5.sc,'{:.2f}')} median {o5.sc.median():.1f} argmin {arg(o5.sc,'min')} argmax {arg(o5.sc,'max')}")
    P(f"  single incl. mix: HSCI median {o1.sh.median():.1f}, HSCCI median {o1.sc.median():.1f} (n={o1.sh.notna().sum()})")
    pv = inc.loc[("pubmed", "G-C-G", "vdel", 1)]
    P(f"  PubMed vdel B=1 proj. edges per vertex deletion {(pv.dE_ins + pv.dE_del):.0f} (per HIN edge change {(pv.dE_ins + pv.dE_del)/pv.hin_changes_per_batch:.1f})")
    sh = []
    for (d, mp), g in inc.xs("mix", level="ops").groupby(level=[0, 1]):
        r1 = g.xs(1, level="batch").iloc[0] if False else g.loc[(d, mp, 1)]
        sh.append(100 * r1.t_forest_ms / r1.avg_batch_ms)
    P(f"  forest share B=1 mixed {rng(sh,'{:.0f}')}%")
    for B in (1, 1000):
        x = piv.loc[("foursquare", "U-R-V-R-U", "mix")]
    fq = piv.loc[("foursquare", "U-R-V-R-U", "mix")]
    P(f"  Foursquare mix: HSCI {rng(fq.inc/1e3,'{:.2f}')} s, HSCCI {rng(fq.hscci/1e3,'{:.2f}')} s ; rebuild {rng(fq.rebuild/1e3,'{:.1f}')} s, rebuild_c {rng(fq.rebuild_c/1e3,'{:.1f}')} s")
    # crossover
    rows = []
    for (d, mp, B), r in mx.iterrows():
        x = inc.loc[(d, mp, "mix", B)]
        ns = b64x.loc[(d, mp)].sigma_entries if (d, mp) in b64x.index else np.nan
        rows.append(dict(d=d, mp=mp, B=B, pct=100 * x.sigma_changes / ns, sh=r.sh, sc=r.sc))
    cr = pd.DataFrame(rows)
    lose = cr[cr.sh < 0.995]; win = cr[cr.sh >= 1.005]; tie = cr[(cr.sh >= 0.995) & (cr.sh < 1.005)]
    P(f"  crossover HSCI mix: rebuild wins when pct >= {lose.pct.min():.2f}% (min over losses) ; maint wins up to {win.pct.max():.2f}% (max over wins)")
    P(f"   losses with pct below max win: {len(lose[lose.pct < win.pct.max()])}; wins with pct above min loss: {len(win[win.pct > lose.pct.min()])}")
    P(f"   ties (0.995-1.005): {tie[['d','mp','B','pct','sh']].round(3).to_dict('records')}")
    P(f"   overlap region losses: {lose[lose.pct < win.pct.max()][['d','mp','B','pct','sh']].round(3).to_dict('records')}")
    P(f"   overlap region wins: {win[win.pct > lose.pct.min()][['d','mp','B','pct','sh']].round(3).to_dict('records')}")
    P(f"  worst mixed: HSCI {1/mx.sh.min():.2f} at {arg(mx.sh,'min')} ; HSCCI {1/mx.sc.min():.2f} at {arg(mx.sc,'min')}")
    P(f"  worst any type: HSCI {1/piv.sh.min():.2f} at {arg(piv.sh,'min')} ; HSCCI {1/piv.sc.min():.2f} at {arg(piv.sc,'min')}")

# ----------------------------------------------------------------------- ablation
ab = rd("ablation")
if ab is not None:
    P("== ABLATION")
    pv = ab.pivot_table(index=["dataset", "metapath", "ops", "batch"], columns="mode", values="avg_batch_ms", aggfunc="first")
    for c in ["nocert", "inc_full", "tree"]: pv[c + "_r"] = pv[c] / pv.inc
    b1 = pv.xs(1, level="batch")
    P(f"  B=1 del no-fast/full {rng(b1.xs('del', level='ops').nocert_r,'{:.1f}')}")
    x = b1[b1.index.get_level_values("dataset").isin(["lastfm", "imdb"]) & b1.index.get_level_values("ops").isin(["ins", "mix"])]
    P(f"  B=1 ins+mix LastFM/IMDB no-fast/full {rng(x.nocert_r,'{:.1f}')}")
    P(f"  B=1 anc/full {rng(b1.inc_full_r,'{:.1f}')} ; tree/full {rng(b1.tree_r,'{:.1f}')}")
    b10 = pv.xs(10, level="batch")
    oth = b10[~b10.index.get_level_values("ops").isin(["del"])]
    P(f"  B=10 no-fast,anc on non-del: max |r-1| {100*max((oth.nocert_r-1).abs().max(), (oth.inc_full_r-1).abs().max()):.0f}% ; del/tree max ratio {max(b10.xs('del',level='ops')[['nocert_r','inc_full_r','tree_r']].max().max(), b10.tree_r.max()):.1f}")
    P(f"  B=10 ratios: {b10[['nocert_r','inc_full_r','tree_r']].round(2).to_dict('index')}")

# ------------------------------------------------------------------ distributions
de, dm = rd("dist_effect"), rd("dist_maint")
if de is not None:
    P("== DIST")
    for key in de.dataset.unique():
        g = de[(de.dataset == key) & (de.k == 8)]
        h = g[g.model == "HSC"]; c = g[g.model == "CSH-core"]
        if len(h) and len(c):
            P(f"  {key}: >med HSC {100*h.avg_frac_above_global_median.iloc[0]:.0f} CSH {100*c.avg_frac_above_global_median.iloc[0]:.0f}")
if dm is not None:
    pv = dm.pivot_table(index=["dataset", "batch"], columns="mode", values="avg_batch_ms", aggfunc="first")
    b1 = pv.xs(1, level="batch")
    P(f"  B=1 HSCI rebuild/inc {rng(b1.rebuild/b1.inc,'{:.1f}')} ; HSCCI rebuild_c/hscci {rng(b1.rebuild_c/b1.hscci,'{:.1f}') if 'rebuild_c' in b1 else '--'}")
    P(f"  dist_maint runs: {dm[dm['mode']=='inc'].groupby(['dataset','batch']).ngroups} streams")
