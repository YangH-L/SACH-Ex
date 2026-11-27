#!/usr/bin/env python3
"""Tables of the m version that plots.py does not produce, and the numbers quoted
for them in the text. Reads results_m/ (see aggregate_m.py).

  tables/dyn.tex        external maintenance baselines (DynamicICS), B <= 100
  tables/icpbuild.tex   ICP-Index construction vs significance numbers + union-find
  tables/effect2.tex    structure, threshold baseline and label homogeneity, k = 8
  tables/replay.tex     real update order (timestamped HINs)
  tables/sens.tex       sensitivity of the maintenance parameters
  tables/corr.tex       Spearman correlation of significance and structure
  tables/latency.tex    latency distribution and memory of maintenance

usage: python3 -I scripts/plots_m_extra.py <results_m> <paper_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

R, PAPER = sys.argv[1], sys.argv[2]
TAB = os.path.join(PAPER, "tables")
NAMES = {"douban_movie": "Douban Movie", "douban_book": "Douban Book", "yelp": "Yelp", "lastfm": "LastFM",
         "aminer": "AMiner", "dblp": "DBLP-S", "amazon": "Amazon", "imdb": "IMDB", "pubmed": "PubMed",
         "dblp_full": "DBLP", "foursquare": "Foursquare", "amazon_ts": "Amazon", "movielens_ts": "MovieLens"}
SIG = {"douban_movie": "rating", "douban_book": "rating", "amazon": "rating", "yelp": "rating",
       "lastfm": "activity", "aminer": "activity", "dblp": "activity",
       "imdb": "degree", "pubmed": "degree", "dblp_full": "degree", "foursquare": "degree"}
P = print
ORDER = ["douban_movie", "douban_book", "yelp", "lastfm", "aminer", "dblp", "amazon", "imdb", "pubmed", "dblp_full", "foursquare"]


def sigtype(dd, mp):
    # users of Yelp carry the number of their ratings (tools/convert_public.py), an activity-based value
    return "activity" if (dd, mp) == ("yelp", "U-B-U") else SIG[dd]


def ordered(df):
    df = df.copy()
    df["_o"] = df.dataset.map({d: i for i, d in enumerate(ORDER)})
    df["_i"] = range(len(df))
    return df.sort_values(["_o", "_i"]).drop(columns=["_o", "_i"])


def rd(n):
    p = os.path.join(R, n + ".csv")
    return pd.read_csv(p) if os.path.exists(p) else None


def fms(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    if x >= 1000:
        return f"{x:,.0f}"
    if x >= 10:
        return f"{x:.0f}"
    if x >= 1:
        return f"{x:.1f}"
    return f"{x:.2g}"


def f2(x, d=2):
    return "--" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{d}f}"


def write(name, rows):
    with open(os.path.join(TAB, name + ".tex"), "w") as f:
        f.write("\n".join(rows) + "\n")


# ----------------------------------------------------------- external baselines
d = rd("dyn")
PAIRS = [("aminer", "A-P-A"), ("douban_movie", "A-M-D-M-A"), ("imdb", "A-M-D-M-A"), ("dblp_full", "A-P-A"),
         ("foursquare", "U-R-V-R-U")]
OPS = [("ins", "edge ins."), ("del", "edge del."), ("vins", "vertex ins."), ("vdel", "vertex del."), ("smix", "mixed")]
if d is not None:
    d = d[d.ops.isin([o for o, _ in OPS]) & (d.batch <= 100)].copy()
    d["num"] = pd.to_numeric(d.avg_batch_ms, errors="coerce")
    d["td"] = pd.to_numeric(d.t_delta_ms, errors="coerce").fillna(0.0)
    d["val"] = np.where(d["mode"].isin(["icd", "icp"]), d.num + d.td, d.num)

    def cell(dd, mp, op, B, mode):
        g = d[(d.dataset == dd) & (d.metapath == mp) & (d.ops == op) & (d.batch == B) & (d["mode"] == mode)]
        ok = g[g.num.notna()]
        bad = g[g.num.isna()].avg_batch_ms.astype(str)
        st = "ok" if len(bad) == 0 else ("none" if len(ok) == 0 else "part")
        v = ok.val.mean() if len(ok) else np.nan
        crash = bad.str.contains("crash").any()
        return v, st, crash, len(ok), len(g)

    rows, stats = [], []
    for dd, mp in PAIRS:
        first = True
        for op, lab in OPS:
            cells = [NAMES[dd] if first else "", mp if first else "", lab]
            first = False
            for B in (1, 10, 100):
                vals = {m: cell(dd, mp, op, B, m) for m in ("inc", "icp", "hscci", "icd")}
                for a, b in (("inc", "icp"), ("hscci", "icd")):
                    va, vb = vals[a][0], vals[b][0]
                    stats.append(dict(d=dd, mp=mp, op=op, B=B, ours=a, base=b, vo=va, vb=vb, stb=vals[b][1],
                                      crash=vals[b][2], nok=vals[b][3], n=vals[b][4]))
                    win_a = not np.isnan(va) and (np.isnan(vb) or va <= vb)
                    for m, win in ((a, win_a), (b, not win_a)):
                        v, st, crash, nok, n = vals[m]
                        if st == "none":
                            s = "fail" if crash else "t/o"
                        else:
                            s = fms(v) + ("$^\\ddagger$" if (st == "part" and crash) else "$^\\dagger$" if st == "part" else "")
                            if win:
                                s = "\\textbf{" + s + "}"
                        cells.append(s)
            rows.append(" & ".join(cells) + " \\\\")
        rows.append("\\midrule")
    rows.pop()
    write("dyn", rows)
    S = pd.DataFrame(stats)
    P("== DYN (B<=100, 3 seeds, baseline time incl. delta projection)")
    p = S[S.ours == "inc"]; pk = p[p.vb.notna()]
    P(f"  icp/HSCI over configs where icp finished a seed: {pk.vb.div(pk.vo).min():.1f}-{pk.vb.div(pk.vo).max():.0f}x (n={len(pk)}), icp never finished: {(p.vb.isna()).sum()}")
    g = d[(d["mode"].isin(["icp", "rebuild"])) & (d.batch >= 10)].pivot_table(index=["dataset", "metapath", "ops", "batch", "seed"], columns="mode", values="val")
    g = g.dropna()
    P(f"  B>=10 seed runs with both icp and HSCI rebuild: {len(g)}, icp slower than rebuild: {(g.icp > g.rebuild).sum()}")
    c = S[S.ours == "hscci"]
    fin = c[c.vb.notna()]
    icdw = fin[fin.vb < fin.vo]; ourw = fin[fin.vb >= fin.vo]
    P(f"  HSCCI vs icd: configs {len(c)}; icd faster {len(icdw)}; ours faster {len(ourw)} (of which icd partial {int((ourw.stb=='part').sum())}); icd never finished {int(c.vb.isna().sum())} (all-crash {int((c.vb.isna() & c.crash).sum())})")
    P(f"  icd faster by {icdw.vo.div(icdw.vb).min():.2f}-{icdw.vo.div(icdw.vb).max():.1f}x ; where: {sorted(set(zip(icdw.d, icdw.op)))}")
    dl = ourw[ourw.op.isin(['del', 'vdel'])]
    P(f"  deletions (del,vdel) where icd finished: ours faster on all {len(dl)} of {len(fin[fin.op.isin(['del','vdel'])])}, by {dl.vb.div(dl.vo).min():.0f}-{dl.vb.div(dl.vo).max():,.0f}x")
    P(f"  partial icd configs: {c[c.stb=='part'][['d','op','B','nok','n','crash']].to_dict('records')}")
    P(f"  all-fail icd: {c[c.vb.isna() & c.crash][['d','op','B']].to_dict('records')} (seed-7 row absent from dyn.csv; icd_crash_report.md: seed 7 crashes deterministically)")
    nf = c[c.vb.isna() & ~c.crash]
    P(f"  icd never finished without crash: {len(nf)} configs, datasets {sorted(set(nf.d))}: {nf[['op','B']].to_dict('records')}")
    raw_icd = d[(d["mode"] == "icd") & d.num.isna()].avg_batch_ms.value_counts().to_dict()
    raw_icp = d[(d["mode"] == "icp") & d.num.isna()].avg_batch_ms.value_counts().to_dict()
    P(f"  unfinished seed rows: icd {raw_icd}; icp {raw_icp}")
    pi = S[(S.ours == "inc") & (S.stb == "part")]
    P(f"  partial icp configs: {pi[['d','op','B','nok','n']].to_dict('records')}")

# ------------------------------------------------------------ ICP construction
b = rd("build_icp")
REP = [("douban_movie", "A-M-D-M-A"), ("douban_book", "A-B-P-B-A"), ("yelp", "B-U-B"), ("lastfm", "A-U-A"),
       ("aminer", "A-P-A"), ("aminer", "A-P-A-P-A"), ("dblp", "A-P-A-P-A"), ("amazon", "I-V-I"),
       ("imdb", "A-M-D-M-A"), ("pubmed", "G-C-G"), ("dblp_full", "A-P-A"), ("foursquare", "U-R-V-R-U")]
if b is not None:
    b = b.copy(); b["t"] = pd.to_numeric(b.t_sec, errors="coerce")
    m = b.groupby(["dataset", "metapath", "mode"]).agg(t=("t", "mean"), rss=("peak_rss_mb", "mean"), EP=("E_P", "first"),
                                                       kmax=("max_core", "first"), n=("t", "count")).reset_index()
    rows, rr = [], []
    for dd, mp in REP:
        x = m[(m.dataset == dd) & (m.metapath == mp)].set_index("mode")
        if "icp" not in x.index or "uf" not in x.index:
            continue
        ic, uf = x.loc["icp"], x.loc["uf"]
        r = ic.t / uf.t; rr.append(dict(d=dd, mp=mp, r=r))
        rows.append(" & ".join([NAMES[dd], mp, f"{ic.EP/1e6:.2f}M" if ic.EP >= 1e5 else f"{ic.EP/1e3:.1f}K", str(int(ic.kmax)),
                                fms(ic.t), fms(uf.t), f"{r:.2f}", fms(ic.rss), fms(uf.rss)]) + " \\\\")
    write("icpbuild", rows)
    R2 = pd.DataFrame(rr)
    P("== ICP BUILD (3 seeds)")
    P("  " + ", ".join(f"{a}/{c}:{v:.3f}" for a, c, v in zip(R2.d, R2.mp, R2.r)))
    P(f"  ours faster (ratio>1.005) on {(R2.r > 1.005).sum()}, range {R2[R2.r > 1.005].r.min():.2f}-{R2.r.max():.2f}; ties {((R2.r <= 1.005) & (R2.r >= 0.995)).sum()}; slower {(R2.r < 0.995).sum()} min {R2.r.min():.3f}")

# ------------------------------------------------------- effectiveness, extended
e = rd("effect2"); el = rd("effect2_labels")
if e is not None:
    e8 = e[e.k == 8]
    if el is not None:
        key = ["dataset", "metapath", "k", "mode"]
        lab = el[key + ["n_labeled_comms", "avg_labeled_frac", "label_entropy", "label_maj_frac"]]
        chk = el.merge(e, on=key, suffixes=("_l", "_i"))
        cols = [c for c in e.columns if c not in key + ["n_labeled_comms", "avg_labeled_frac", "label_entropy", "label_maj_frac"]]
        bad = sum(int((chk[c + "_l"].astype(str) != chk[c + "_i"].astype(str)).sum()) for c in cols if c + "_l" in chk)
        P(f"== EFFECT2 labels: rows {len(el)} matched {len(chk)}; non-label cells differing from i-round: {bad}")
        e8 = e8.drop(columns=["n_labeled_comms", "avg_labeled_frac", "label_entropy", "label_maj_frac"]).merge(lab[lab.k == 8], on=key, how="left")
    rows, st = [], []
    for (dd, mp), g in ordered(e8).groupby(["dataset", "metapath"], sort=False):
        g = g.set_index("mode")
        if "HSC" not in g.index:
            continue
        h, c, t = g.loc["HSC"], g.loc["CSH"], g.loc["TH"]
        labs = el is not None and not np.isnan(h.get("label_maj_frac", np.nan))
        st.append(dict(d=dd, mp=mp, hs=h.avg_size, cs=c.avg_size, hd=h.density, cd=c.density, hc=h.conductance, cc=c.conductance,
                       hdi=h.approx_diam, cdi=c.approx_diam, th=t.nonempty_frac, jac=h.jaccard_csh,
                       hm=h.get("label_maj_frac", np.nan) if labs else np.nan, cm=c.get("label_maj_frac", np.nan) if labs else np.nan,
                       he=h.get("label_entropy", np.nan) if labs else np.nan, ce=c.get("label_entropy", np.nan) if labs else np.nan))
        cells = [NAMES[dd], mp, fms(h.avg_size), fms(c.avg_size), f"{100*t.nonempty_frac:.0f}", f2(h.density, 3), f2(c.density, 3),
                 f2(h.conductance), f2(c.conductance), f2(h.approx_diam, 1), f2(c.approx_diam, 1), f2(h.jaccard_csh),
                 (f2(h.label_maj_frac) if labs else "--"), (f2(c.label_maj_frac) if labs else "--"),
                 (f2(h.label_entropy) if labs else "--"), (f2(c.label_entropy) if labs else "--")]
        rows.append(" & ".join(cells) + " \\\\")
    write("effect2", rows)
    T = pd.DataFrame(st)
    P(f"== EFFECT2 (k=8, {len(T)} meta-paths)")
    P(f"  size HSC/CSH median {(T.hs/T.cs).median():.2f} range {(T.hs/T.cs).min():.2f}-{(T.hs/T.cs).max():.2f}")
    P(f"  density higher {(T.hd > T.cd).sum()}, diameter smaller {(T.hdi < T.cdi).sum()} (equal {(T.hdi == T.cdi).sum()}), conductance higher(worse) {(T.hc > T.cc).sum()}")
    P(f"  TH nonempty {100*T.th.min():.0f}-{100*T.th.max():.0f}% ; Jaccard(HSC,CSH) {T.jac.min():.2f}-{T.jac.max():.2f}")
    L = T.dropna(subset=["hm"]); L = L[~((L.he == 0) & (L.ce == 0))]
    if len(L):
        dif = 100 * (L.hm - L.cm)
        P(f"  labels: valid {len(L)}; maj higher {(dif > 0).sum()} by {dif[dif>0].min():.1f}-{dif.max():.1f} pp; lower: {L[dif<=0][['d','mp','hm','cm']].round(4).to_dict('records')}; entropy lower {(L.he < L.ce).sum()}/{len(L)}")

# ------------------------------------------------------------------- replay
rp = rd("replay")
if rp is not None:
    rp = rp.copy(); rp["num"] = pd.to_numeric(rp.avg_batch_ms, errors="coerce")
    rows = []
    P("== REPLAY (seed 7; K=64 and all levels; baselines index all levels, reported for B <= 100)")
    if "kcap" not in rp.columns:
        rp["kcap"] = 64
    rp["lev"] = np.where(rp.kcap == 64, "k64", np.where(rp.kcap > 64, "all", "base"))
    for (dd, mp, B), g in rp.groupby(["dataset", "metapath", "batch"], sort=False):
        cells = [NAMES[dd], mp, f"{B:,}", f"{int(g[(g.lev == 'k64') & (g['mode'] == 'inc')].nb.iloc[0]):,}"]
        for lev in ("k64", "all"):
            h = g[g.lev == lev].set_index("mode").num
            inc, hs, rb = h.get("inc", np.nan), h.get("hscci", np.nan), h.get("rebuild", np.nan)
            sp = rb / inc if not (np.isnan(inc) or np.isnan(rb)) else np.nan
            # a run that timed out during its first mode (inc) never reached the other modes: "--"
            vals = ["t/o" if np.isnan(inc) else fms(inc)] + [("--" if np.isnan(inc) else "t/o") if np.isnan(x) else fms(x) for x in (hs, rb)]
            cells += vals + ["--" if np.isnan(sp) else f"{sp:.2f}" if sp < 1.1 else f"{sp:.1f}"]
            P(f"  {dd} B={B} {lev}: HSCI {inc:.0f} HSCCI {hs:.0f} rebuild {rb:.0f} ms, speedup {sp:.2f}")
        bl = g[g.lev == "base"].set_index("mode")
        cells += [("t/o" if np.isnan(bl.num.get(mm, np.nan)) else fms(bl.num.get(mm))) if B <= 100 else "--" for mm in ("icp", "icd")]
        rows.append(" & ".join(cells).replace(",", "{,}") + " \\\\")
    write("replay", rows)

# -------------------------------------------------------------- sensitivity
s = rd("sens")
DEF = {"rebuild_ratio": 0.3, "down_budget": 0.5, "bulk_ratio": 0.02, "large_min": 100, "fallback_ratio": 0.9, "adaptive_batch": 1}
LAB = {"rebuild_ratio": "share of loose vertices that triggers rebuilding the forest of a level", "down_budget": "budget of \\textsc{DownProp} and \\textsc{UpRegion} (passes over the level)",
       "bulk_ratio": "share of $\\sigma$ changes for bulk rebuild", "large_min": "minimum size of a large batch",
       "fallback_ratio": "share of fallback levels for bulk recomputation", "adaptive_batch": "prediction of expensive batches (1 = on)"}
if s is not None:
    rows = []
    P("== SENS (seed 7; ratio to default, over 3 meta-paths x B in {10,100,1000})")
    for pn in DEF:
        g = s[s.param_name == pn]
        base = g[np.isclose(g.param_val, DEF[pn])].set_index(["dataset", "metapath", "batch", "mode"]).avg_batch_ms
        first = True
        for v in sorted(g.param_val.unique()):
            x = g[np.isclose(g.param_val, v)].set_index(["dataset", "metapath", "batch", "mode"]).avg_batch_ms
            r = (x / base).dropna()
            ri, rh = r.xs("inc", level="mode"), r.xs("hscci", level="mode")
            vv = f"{v:g}" + ("$^\\ast$" if np.isclose(v, DEF[pn]) else "")
            rows.append(" & ".join([LAB[pn] if first else "", vv, f"{ri.median():.2f}", f"{ri.min():.2f}--{ri.max():.2f}",
                                    f"{rh.median():.2f}", f"{rh.min():.2f}--{rh.max():.2f}"]) + " \\\\")
            first = False
            if not np.isclose(v, DEF[pn]):
                P(f"  {pn}={v:g}: HSCI median {ri.median():.2f} [{ri.min():.2f},{ri.max():.2f}]  HSCCI median {rh.median():.2f} [{rh.min():.2f},{rh.max():.2f}]")
        rows.append("\\midrule")
    rows.pop()
    write("sens", rows)
    P(f"  predictor (all sensitivity runs, inc+hscci): batches switched {int(s.pred_triggers.fillna(0).sum())}, no slower than without prediction {int(s.pred_worthwhile.fillna(0).sum())}")
    sd = s[s.apply(lambda r: np.isclose(r.param_val, DEF[r.param_name]), axis=1) & (s.param_name == "rebuild_ratio")]
    P(f"  predictor at the default setting only (rebuild_ratio group): switched {int(sd.pred_triggers.fillna(0).sum())}, worthwhile {int(sd.pred_worthwhile.fillna(0).sum())}")
    P(f"  sens grid: {s.groupby(['dataset','metapath']).size().to_dict()} B {sorted(s.batch.unique())} seeds {sorted(s.seed.unique())}")
    nd = s[~s.apply(lambda r: np.isclose(r.param_val, DEF[r.param_name]), axis=1)]
    allr = []
    for pn in DEF:
        g = s[s.param_name == pn]
        base = g[np.isclose(g.param_val, DEF[pn])].set_index(["dataset", "metapath", "batch", "mode"]).avg_batch_ms
        for v in g.param_val.unique():
            if np.isclose(v, DEF[pn]):
                continue
            x = g[np.isclose(g.param_val, v)].set_index(["dataset", "metapath", "batch", "mode"]).avg_batch_ms
            r = (x / base).dropna(); r = r[r.index.get_level_values("mode").isin(["inc", "hscci"])]
            allr.append(r.median())
    P(f"  medians of all non-default settings: {min(allr):.2f}-{max(allr):.2f}")

# --------------------------------------------------------------- correlation
co = rd("corr")
if co is not None:
    rows = []
    co = ordered(co)
    for _, r in co.iterrows():
        rows.append(" & ".join([NAMES[r.dataset], sigtype(r.dataset, r.metapath), r.metapath, f2(r.spearman_w_core), f2(r.spearman_w_hindeg), f2(r.spearman_w_pdeg)]) + " \\\\")
    write("corr", rows)
    co = co.assign(t=[sigtype(a, b) for a, b in zip(co.dataset, co.metapath)])
    P("== CORR |rho(w, core)| by significance type")
    for t, g in co.groupby("t"):
        P(f"  {t}: |rho| {g.spearman_w_core.abs().min():.2f}-{g.spearman_w_core.abs().max():.2f} (n={len(g)}); rho {g.spearman_w_core.min():.2f}..{g.spearman_w_core.max():.2f}; hindeg {g.spearman_w_hindeg.min():.2f}..{g.spearman_w_hindeg.max():.2f}; pdeg {g.spearman_w_pdeg.min():.2f}..{g.spearman_w_pdeg.max():.2f}")
    nr = co[co.t != "rating"]
    P(f"  activity+degree: rho(w,core) {nr.spearman_w_core.min():.2f}-{nr.spearman_w_core.max():.2f} (n={len(nr)})")

# -------------------------------------------------------- latency and memory
m = rd("maint")
if m is not None:
    x = m[(m.ops == "mix") & (m["mode"] == "inc")]
    raw = rd("maint_raw")
    rows = []
    order = [("douban_movie", "A-M-D-M-A"), ("douban_movie", "M-A-M"), ("aminer", "A-P-A"), ("aminer", "A-P-A-P-A"),
             ("lastfm", "A-U-A"), ("imdb", "A-M-D-M-A"), ("pubmed", "G-C-G"), ("douban_book", "A-B-P-B-A"),
             ("yelp", "B-U-B"), ("dblp_full", "A-P-A"), ("foursquare", "U-R-V-R-U")]
    for dd, mp in order:
        g = x[(x.dataset == dd) & (x.metapath == mp)].set_index("batch")
        cells = [NAMES[dd], mp]
        for B in (10, 100):
            r = g.loc[B]
            cells += [fms(r.avg_batch_ms), fms(r.p50_ms), fms(r.p95_ms), fms(r.max_ms)]
        rw = raw[(raw.dataset == dd) & (raw.metapath == mp) & (raw.ops == "mix") & (raw["mode"] == "inc") & (raw.down_dec_avg > 0)]
        cells += [fms(g.peak_rss_mb.max()), f2(rw.down_dec_avg.mean()) if len(rw) else "--", f"{rw.down_dec_max.max():.0f}" if len(rw) else "--"]
        rows.append(" & ".join(cells) + " \\\\")
    write("latency", rows)
    rx = raw[(raw.ops == "mix") & (raw["mode"] == "inc")]
    rat = rx.p95_ms / rx.avg_batch_ms
    P("== LATENCY/MEMORY (HSCI maintenance; per-run statistics over all seeds)")
    P(f"  mixed streams: p95/mean median {rat.median():.2f} range {rat.min():.2f}-{rat.max():.2f}; max/mean max {(rx.max_ms/rx.avg_batch_ms).max():.1f} (runs {len(rx)})")
    ri = raw[raw["mode"] == "inc"]
    P(f"  peak memory of HSCI maintenance runs (inc is the first mode of each process): {ri.peak_rss_mb.min():.0f} MB - {ri.peak_rss_mb.max()/1024:.2f} GB at {tuple(ri.loc[ri.peak_rss_mb.idxmax(),['dataset','metapath','ops','batch']])}")
    rd_ = ri[ri.down_dec_avg > 0]
    P(f"  DownProp (runs that lowered at least one value: {len(rd_)}/{len(ri)}): decreases per lowered value avg {rd_.down_dec_avg.min():.2f}-{rd_.down_dec_avg.max():.2f}, max {ri.down_dec_max.max():.0f}")
