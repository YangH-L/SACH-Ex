#!/usr/bin/env python3
"""Figures (vector PDF) and LaTeX tables for the 14-page TKDE draft, from results_m/*.csv.

usage: python3 -I plots_14p.py <results_dir> <paper_dir> [--all]
"""
import io
import math
import os
import shutil
import sys

import matplotlib

USE_PGF = shutil.which("pdflatex") is not None
matplotlib.use("pgf" if USE_PGF else "pdf")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

RES, PAPER = sys.argv[1], sys.argv[2]
RUN_ALL = "--all" in sys.argv[3:]
FIG = os.path.join(PAPER, "figures")
TAB = os.path.join(PAPER, "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

# Palatino via pdflatex when available; native Type-42 Palatino vector PDF fallback otherwise
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Palatino Linotype", "URW Palladio L", "Palatino", "Book Antiqua", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 7, "axes.titlesize": 7.5,
    "axes.labelsize": 7, "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.5, "grid.linewidth": 0.35, "grid.color": "#d9d8d4",
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "lines.linewidth": 1.2,
    "lines.markersize": 3.6, "pdf.fonttype": 42, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False,
})
if USE_PGF:
    plt.rcParams.update({
        "pgf.texsystem": "pdflatex", "pgf.rcfonts": False,
        "pgf.preamble": r"\usepackage[T1]{fontenc}\usepackage{mathpazo}",
    })

# validated categorical palette (fixed order) + markers/dashes as secondary encoding
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
MARK = ["o", "s", "^", "D", "v", "P", "X", "*"]
DASH = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1)), "-", "--"]

# meta-paths of the query and effectiveness experiments (scripts/env.sh)
MP_QUERY = {"douban_movie": "A-M-D-M-A,M-A-M", "douban_book": "B-A-B,A-B-P-B-A", "yelp": "B-U-B",
            "lastfm": "A-U-A", "aminer": "A-P-A,A-P-A-P-A", "dblp": "A-P-A-P-A", "amazon": "I-V-I",
            "imdb": "A-M-D-M-A,A-M-W-M-A", "pubmed": "G-C-G,G-D-G", "dblp_full": "A-P-A,A-P-A-P-A",
            "foursquare": "U-R-V-R-U"}
# all 12 representative meta-paths (effectiveness table and supplementary query_full figure)
REP_PAIRS = [("douban_movie", "A-M-D-M-A"), ("douban_book", "A-B-P-B-A"), ("yelp", "B-U-B"),
             ("lastfm", "A-U-A"), ("aminer", "A-P-A"), ("aminer", "A-P-A-P-A"), ("dblp", "A-P-A-P-A"),
             ("amazon", "I-V-I"), ("imdb", "A-M-D-M-A"), ("pubmed", "G-C-G"), ("dblp_full", "A-P-A"),
             ("foursquare", "U-R-V-R-U")]
# 6 balanced representative pairs for the 1x6 main-paper query figure (2 rating + 2 activity + 2 degree/large)
QUERY_REP6 = [("douban_movie", "A-M-D-M-A"), ("yelp", "B-U-B"), ("lastfm", "A-U-A"),
              ("aminer", "A-P-A"), ("dblp_full", "A-P-A"), ("foursquare", "U-R-V-R-U")]

NAMES = {"douban_movie": "Douban Movie", "douban_book": "Douban Book", "yelp": "Yelp",
         "lastfm": "LastFM", "aminer": "AMiner", "dblp": "DBLP-S", "amazon": "Amazon",
         "movielens": "MovieLens", "imdb": "IMDB", "pubmed": "PubMed", "dblp_full": "DBLP",
         "foursquare": "Foursquare"}


def nm(d):
    base = d.split("[")[0]
    return NAMES.get(base, base) + (d[len(base):] if "[" in d else "")


def read(name):
    p = os.path.join(RES, name + ".csv")
    if not os.path.exists(p):
        print("missing", p)
        return None
    txt = open(p, encoding="utf-8").read().replace("CSH-(k,P)-core", "CSH-core")
    df = pd.read_csv(io.StringIO(txt))
    if name == "maint":
        key = {p: i for i, p in enumerate(PAIR_ORDER)}
        rank = [key.get((d, mp), len(key)) for d, mp in zip(df.dataset, df.metapath)]
        df = df.assign(_r=rank).sort_values("_r", kind="stable").drop(columns="_r").reset_index(drop=True)
    return df


PAIR_ORDER = [("douban_movie", "A-M-D-M-A"), ("douban_movie", "M-A-M"), ("aminer", "A-P-A"),
              ("aminer", "A-P-A-P-A"), ("lastfm", "A-U-A"), ("imdb", "A-M-D-M-A"), ("pubmed", "G-C-G"),
              ("douban_book", "A-B-P-B-A"), ("yelp", "B-U-B"), ("dblp_full", "A-P-A"),
              ("foursquare", "U-R-V-R-U")]


def fmt_num(x, digits=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "--"
    if x == 0:
        return "0"
    if abs(x) >= 1000:
        return f"{x:,.0f}"
    if abs(x) >= 100:
        return f"{x:.0f}"
    if abs(x) >= 10:
        return f"{x:.1f}"
    if abs(x) >= 1:
        return f"{x:.2f}"
    return f"{x:.{digits}g}"


def fmt_ms(x):
    """Compact time (ms) for wide tables: 3 significant digits, thousands with a comma."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "--"
    if x >= 1000:
        return f"{x:,.0f}"
    if x >= 10:
        return f"{x:.0f}"
    if x >= 1:
        return f"{x:.1f}"
    return f"{x:.2g}"


def fmt_sp(x):
    """Speedup factor (x): 2 significant digits below 10 (2 decimals near 1), integers above."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "--"
    if x >= 10:
        return f"{x:,.0f}"
    if 0.9 <= x < 1.1:
        return f"{x:.2f}"
    return f"{x:#.2g}"


def human(n):
    n = float(n)
    for unit, d in (("B", 1e9), ("M", 1e6), ("K", 1e3)):
        if n >= d:
            v = n / d
            return (f"{v:.1f}" if v < 100 else f"{v:.0f}") + unit
    return f"{n:.0f}"


# --------------------------------------------------------------- datasets table
def table_datasets():
    st, ce = read("stats"), read("census")
    if st is None:
        return
    order = ["douban_movie", "douban_book", "yelp", "lastfm", "aminer", "dblp", "amazon", "imdb",
             "pubmed", "dblp_full", "foursquare"]
    sig = {"douban_movie": "rating", "douban_book": "rating", "yelp": "stars", "lastfm": "plays",
           "aminer": "\\#papers", "dblp": "\\#papers", "amazon": "rating", "imdb": "degree",
           "pubmed": "degree", "dblp_full": "degree", "foursquare": "degree"}
    rows = []
    qmp = {d: set(m.split(",")) for d, m in MP_QUERY.items()}
    for idx, d in enumerate(order):
        s = st[(st.dataset == d) & st.metapath.isin(qmp.get(d, set()))]
        if s.empty:
            continue
        first = True
        nmp = len(s)
        cen = ce[ce.dataset == d] if ce is not None else None
        for _, r in s.iterrows():
            if first:
                c = ""
                if cen is not None and not cen.empty:
                    pw = cen.pair_work.astype(str).str.lstrip(">").astype(float)
                    c = f"{len(cen)} / {int((pw > 1e8).sum())}"
                cells = [f"\\multirow{{{nmp}}}{{*}}{{{nm(d)}}}", f"\\multirow{{{nmp}}}{{*}}{{{human(r.vertices)}}}",
                         f"\\multirow{{{nmp}}}{{*}}{{{human(r.edges)}}}", f"\\multirow{{{nmp}}}{{*}}{{{sig[d]}}}",
                         f"\\multirow{{{nmp}}}{{*}}{{{c}}}"]
            else:
                cells = ["", "", "", "", ""]
            cells += [r.metapath, human(r.anchors), human(r.E_P), str(int(r.max_core))]
            rows.append(" & ".join(cells) + " \\\\")
            first = False
        # Retain a single group separator between the 7 public benchmark HINs and 4 ICDE degree HINs
        if d == "amazon":
            rows.append("\\midrule")
        elif idx < len(order) - 1:
            rows.append("\\addlinespace[1.2pt]")
    with open(os.path.join(TAB, "datasets.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


# ------------------------------------------------------------------ build table
def table_build():
    b = read("build")
    if b is None:
        return
    full = b[b.kcap == -1]
    cap0 = b[b.kcap == 64]
    cap = cap0
    b64 = read("build64")
    if b64 is not None:
        cap = b64[b64.kcap == 64].drop_duplicates(["dataset", "metapath"], keep="last")
    rows = []
    for (d, mp), g in b.groupby(["dataset", "metapath"], sort=False):
        f = full[(full.dataset == d) & (full.metapath == mp)]
        c = cap[(cap.dataset == d) & (cap.metapath == mp)]
        c0 = cap0[(cap.dataset == d) & (cap.metapath == mp)] if cap0.empty else cap0[(cap0.dataset == d) & (cap0.metapath == mp)]
        r = f.iloc[0] if not f.empty else c0.iloc[0]
        peel = r.t_forest_peel
        uf = r.t_forest
        if peel > 0:
            ps = fmt_num(peel)
            sp = f"{peel / max(uf, 1e-9):.0f}$\\times$" if peel / max(uf, 1e-9) >= 10 else f"{peel / max(uf, 1e-9):.1f}$\\times$"
        else:
            budget = 300.0
            ps = f"$>${budget:.0f}"
            spv = budget / max(uf, 1e-9)
            sp = (f"$>${spv:.0f}$\\times$" if spv >= 10 else f"$>${spv:.1f}$\\times$") if budget > uf else "--"
        cc = c.iloc[0] if not c.empty else r
        kfull = "64$^*$" if f.empty else str(int(r.levels))
        rows.append(((d, mp), " & ".join([nm(d), mp, kfull, fmt_num(r.t_total), fmt_num(uf), ps, sp,
                                          fmt_num(cc.t_total), fmt_num(cc.hsci_MB), fmt_num(cc.hscci_MB),
                                          fmt_num(cc.EP_MB)]) + " \\\\"))
    with open(os.path.join(TAB, "build.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(r for _, r in rows) + "\n")
    byp = dict(rows)
    with open(os.path.join(TAB, "build_rep.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(byp[p] for p in REP_PAIRS if p in byp) + "\n")


# ----------------------------------------------------------------- query figure
def _render_query_fig(q, pair_list, out_pdf, fig_height, top_rect):
    have = set(zip(q.dataset, q.metapath))
    pairs = [p for p in pair_list if p in have]
    if not pairs:
        return
    n = len(pairs)
    cols = 6
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(7.16, fig_height), squeeze=False)
    methods = [("HSCI_ms", "HSCI"), ("HSCCI_F_ms", "HSCCI"), ("HSCCI_M_ms", "HSCCI (mat.)"),
               ("HSCQ_ms", "HSCQ"), ("HSCAQ_ms", "HSCAQ"), ("Basic_ms", "Basic")]
    for i, (d, mp) in enumerate(pairs):
        ax = axes[i // cols][i % cols]
        g = q[(q.dataset == d) & (q.metapath == mp) & (q.nq > 0)].sort_values("k")
        for j, (col, lab) in enumerate(methods):
            y = pd.to_numeric(g[col], errors="coerce")
            ok = y.notna() & (y > 0)
            if ok.any():
                ax.plot(g.k[ok], y[ok], color=PAL[j], marker=MARK[j], linestyle=DASH[j], label=lab,
                        markeredgecolor="white", markeredgewidth=0.4)
        ax.set_yscale("log")
        ax.set_xscale("log", base=2)
        ax.set_xticks([4, 8, 16, 32, 64])
        ax.set_xticklabels(["4", "8", "16", "32", "64"])
        ax.grid(True, axis="y")
        ax.set_title(f"{nm(d)}\n{mp}", fontsize=6.8, linespacing=1.0)
        if i % cols == 0:
            ax.set_ylabel("ms per query")
        if i // cols == rows - 1:
            ax.set_xlabel("$k$")
    for i in range(n, rows * cols):
        axes[i // cols][i % cols].axis("off")
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=6, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, top_rect), pad=0.25, w_pad=0.3, h_pad=0.45)
    fig.savefig(out_pdf)
    plt.close(fig)


def fig_query():
    q = read("query")
    if q is None:
        return
    # 1x6 representative figure for the 14p main paper
    _render_query_fig(q, QUERY_REP6, os.path.join(FIG, "query.pdf"), fig_height=1.52, top_rect=0.88)
    # 2x6 all-12-pairs figure for the supplementary material (keep existing pgf PDF if pdflatex absent)
    full_path = os.path.join(FIG, "query_full.pdf")
    if USE_PGF or not os.path.exists(full_path):
        _render_query_fig(q, REP_PAIRS, full_path, fig_height=3.00, top_rect=0.92)


# -------------------------------------------------------------- effect table
def table_effect():
    e = read("effect")
    if e is None:
        return
    rows = []
    groups = dict(list(e.groupby(["dataset", "metapath"], sort=False)))
    for (d, mp) in [p for p in REP_PAIRS if p in groups]:
        g = groups[(d, mp)]
        for k in (8,):
            gk = g[g.k == k]
            if gk.empty:
                continue
            h = gk[gk.model == "HSC"].iloc[0]
            c = gk[gk.model == "CSH-core"].iloc[0]
            cov = {}
            for r in (10, 100):
                t = gk[gk.model == f"TopR-IC(r={r})-coverage"]
                cov[r] = t.avg_size.iloc[0] if not t.empty else float("nan")
            # Constant k=8 column omitted (stated in Table 3 caption)
            rows.append(" & ".join([nm(d), mp, fmt_num(h.avg_size), fmt_num(c.avg_size),
                                    fmt_num(h.avg_min_w), fmt_num(c.avg_min_w),
                                    fmt_num(h.avg_median_w), fmt_num(c.avg_median_w),
                                    f"{100 * h.avg_frac_above_global_median:.0f}",
                                    f"{100 * c.avg_frac_above_global_median:.0f}",
                                    f"{100 * cov[10]:.0f}", f"{100 * cov[100]:.0f}"]) + " \\\\")
    with open(os.path.join(TAB, "effect.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


# ------------------------------------------------------------ maintenance figure
def fig_maint(pairs):
    m = read("maint")
    if m is None:
        return
    ops = ["ins", "del", "wgt", "vins", "vdel", "mix"]
    opn = {"ins": "edge insertion", "del": "edge deletion", "wgt": "significance change",
           "vins": "vertex insertion", "vdel": "vertex deletion", "mix": "mixed stream"}
    modes = [("inc", "HSCI (maint.)"), ("hscci", "HSCCI (maint.)"), ("comp", "CompRe"),
             ("rebuild", "HSCI (rebuild)"), ("rebuild_c", "HSCCI (rebuild)")]
    pairs = [p for p in pairs if not m[(m.dataset == p[0]) & (m.metapath == p[1])].empty]
    if not pairs:
        return
    height = 2.15 if len(pairs) == 2 else (1.05 * len(pairs) + 0.15)
    fig, axes = plt.subplots(len(pairs), len(ops), figsize=(7.16, height), sharex=True, squeeze=False)
    for i, (d, mp) in enumerate(pairs):
        for j, op in enumerate(ops):
            ax = axes[i][j]
            g = m[(m.dataset == d) & (m.metapath == mp) & (m.ops == op)]
            for t, (mode, lab) in enumerate(modes):
                gm = g[g["mode"] == mode].sort_values("batch")
                if gm.empty:
                    continue
                ax.plot(gm.batch, gm.avg_batch_ms, color=PAL[t], marker=MARK[t], linestyle=DASH[t],
                        label=lab, markeredgecolor="white", markeredgewidth=0.4)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xticks([1, 10, 100, 1000])
            ax.set_xticklabels(["1", "10", "100", "1K"])
            ax.tick_params(labelbottom=(i == len(pairs) - 1))
            ax.grid(True, axis="y")
            if i == 0:
                ax.set_title(opn[op], fontsize=7.2, pad=3)
            if j == 0:
                ylab = f"{nm(d)}\n{mp}\nms per batch" if len(nm(d) + mp) > 16 else f"{nm(d)} {mp}\nms per batch"
                ax.set_ylabel(ylab, fontsize=6.3, linespacing=0.95)
            if i == len(pairs) - 1:
                ax.set_xlabel("batch size")
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.91 if len(pairs) > 1 else 0.88), pad=0.25, w_pad=0.35, h_pad=0.22)
    fig.savefig(os.path.join(FIG, "maint.pdf"))
    plt.close(fig)


def table_maint():
    m = read("maint")
    if m is None:
        return
    rows = []
    for (d, mp), g in m.groupby(["dataset", "metapath"], sort=False):
        cells = [nm(d), mp]
        for B in (1, 10, 100, 1000):
            gb = g[(g.ops == "mix") & (g.batch == B)]
            def t(mode):
                x = gb[gb["mode"] == mode].avg_batch_ms
                return float(x.iloc[0]) if not x.empty else float("nan")
            inc, hs, rb, rc = t("inc"), t("hscci"), t("rebuild"), t("rebuild_c")
            cells += [fmt_ms(inc), fmt_sp(rb / inc if inc > 0 else float("nan")),
                      fmt_ms(hs), fmt_sp(rc / hs if hs > 0 else float("nan"))]
        g1 = g[(g.ops == "mix") & (g.batch == 1) & (g["mode"] == "inc")]
        amp = ((g1.dE_ins + g1.dE_del) / g1.batch).iloc[0] if not g1.empty else float("nan")
        cells.insert(2, fmt_sp(amp))
        rows.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "maint.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def table_ops():
    m = read("maint")
    if m is None:
        return
    rows = []
    for (d, mp), g in m.groupby(["dataset", "metapath"], sort=False):
        cells = [nm(d), mp]
        for op in ["ins", "del", "wgt", "vins", "vdel"]:
            gb = g[(g.ops == op) & (g.batch == 1)]
            def t(mode):
                x = gb[gb["mode"] == mode].avg_batch_ms
                return float(x.iloc[0]) if not x.empty else float("nan")
            inc, hs, rb, rc = t("inc"), t("hscci"), t("rebuild"), t("rebuild_c")
            cells += [fmt_num(rb / inc if inc > 0 else float("nan")),
                      fmt_num(rc / hs if hs > 0 else float("nan"))]
        if all(c == "--" for c in cells[2:]):
            continue
        rows.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ops.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def table_cross():
    m, b = read("maint"), read("build64")
    if m is None or b is None:
        return
    b = b.drop_duplicates(["dataset", "metapath"], keep="last").set_index(["dataset", "metapath"])
    rows = []
    for (d, mp), g in m.groupby(["dataset", "metapath"], sort=False):
        nsig = float(b.loc[(d, mp)].sigma_entries) if (d, mp) in b.index else float("nan")
        cells = [nm(d), mp, human(nsig)]
        gi = g[(g.ops == "mix") & (g["mode"] == "inc")]
        for B in (1, 10, 100, 1000):
            x = gi[gi.batch == B]
            cells.append(fmt_num(100.0 * float(x.sigma_changes.iloc[0]) / nsig) if not x.empty else "--")
        for B in (1, 100):
            x = gi[gi.batch == B]
            if x.empty:
                cells += ["--"] * 4
                continue
            r = x.iloc[0]
            tot = float(r.avg_batch_ms)
            for c in ("t_delta_ms", "t_core_ms", "t_sigma_ms", "t_forest_ms"):
                cells.append(f"{100.0 * float(r[c]) / tot:.0f}")
        rows.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "cross.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def table_ablation():
    a = read("ablation")
    if a is None:
        return
    rows = []
    for (d, mp), g in a.groupby(["dataset", "metapath"], sort=False):
        for B in (1, 10):
            cells = [nm(d), mp, str(B)]
            for op in ["ins", "del", "wgt", "mix"]:
                gb = g[(g.ops == op) & (g.batch == B)]
                for mode in ["inc", "nocert", "inc_full", "tree"]:
                    x = gb[gb["mode"] == mode].avg_batch_ms
                    cells.append(fmt_num(float(x.iloc[0])) if not x.empty else "--")
            rows.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ablation.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def table_dist():
    e, mt = read("dist_effect"), read("dist_maint")
    if e is None:
        return
    rows = []
    for d in e.dataset.str.split("[").str[0].unique():
        for w in ["real", "ind", "corr", "anti"]:
            key = d if w == "real" else f"{d}[{w}]"
            g = e[(e.dataset == key) & (e.k == 8)]
            if g.empty:
                continue
            h = g[g.model == "HSC"].iloc[0]
            c = g[g.model == "CSH-core"].iloc[0]
            cells = [nm(d) if w == "real" else "", g.metapath.iloc[0] if w == "real" else "", w,
                     fmt_num(h.avg_size), fmt_num(c.avg_size),
                     f"{100 * h.avg_frac_above_global_median:.0f}",
                     f"{100 * c.avg_frac_above_global_median:.0f}"]
            if mt is not None:
                for B in (1, 100):
                    gm = mt[(mt.dataset == key) & (mt.batch == B)]
                    def t(mode):
                        x = gm[gm["mode"] == mode].avg_batch_ms
                        return float(x.iloc[0]) if not x.empty else float("nan")
                    cells += [fmt_num(t("inc")), fmt_num(t("hscci")), fmt_num(t("rebuild"))]
            rows.append(" & ".join(cells) + " \\\\")
        rows.append("\\midrule")
    if rows and rows[-1] == "\\midrule":
        rows.pop()
    with open(os.path.join(TAB, "dist.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def table_stability():
    s = read("stability")
    if s is None:
        return
    rows = []
    for (d, mp), g in s.groupby(["dataset", "metapath"], sort=False):
        last = g.step.max()
        cells = [nm(d), mp]
        for model in ["HSC", "CSH"]:
            gm = g[g.model == model]
            l = gm[gm.step == last].iloc[0]
            cells += [fmt_num(l.avg_size), f"{gm.jac_prev.mean():.3f}", f"{l.jac_init:.3f}",
                      f"{100 * gm.frac_changed.mean():.0f}"]
        rows.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "stability.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


def fig_scale():
    sb, sm, sq = read("scale_build"), read("scale_maint"), read("scale_stats")
    if sb is None or sq is None:
        return
    mp = "A-P-A"
    fig, axes = plt.subplots(1, 3, figsize=(7.16, 1.6))
    st = sq.set_index(["dataset", "metapath"])
    g = sb[sb.metapath == mp].drop_duplicates(["dataset"], keep="last").copy()
    g["E"] = [st.loc[(d, mp)].edges if (d, mp) in st.index else float("nan") for d in g.dataset]
    g["EP"] = [st.loc[(d, mp)].E_P if (d, mp) in st.index else float("nan") for d in g.dataset]
    g = g.sort_values("E")
    axes[0].plot(g.E, g.t_total, color=PAL[0], marker=MARK[0], linestyle=DASH[0], label="HSCI")
    axes[0].plot(g.E, g.t_total - g.t_forest, color=PAL[1], marker=MARK[1], linestyle=DASH[1], label="HSCCI")
    axes[1].plot(g.E, g.EP, color=PAL[0], marker=MARK[0], linestyle=DASH[0], label="projected edges")
    if sm is not None:
        for t, (mode, lab) in enumerate([("inc", "HSCI (maint.)"), ("hscci", "HSCCI (maint.)"),
                                         ("rebuild", "HSCI (rebuild)"), ("rebuild_c", "HSCCI (rebuild)")]):
            gm = sm[(sm.metapath == mp) & (sm["mode"] == mode) & (sm.batch == 10)].copy()
            gm = gm.drop_duplicates(["dataset"], keep="last")
            if gm.empty:
                continue
            gm["E"] = [st.loc[(d, mp)].edges if (d, mp) in st.index else float("nan") for d in gm.dataset]
            gm = gm.sort_values("E")
            axes[2].plot(gm.E, gm.avg_batch_ms, color=PAL[t], marker=MARK[t], linestyle=DASH[t], label=lab,
                         markeredgecolor="white", markeredgewidth=0.4)
    axes[0].set_ylabel("construction (s)")
    axes[1].set_ylabel("projected edges")
    axes[2].set_ylabel("ms per batch ($B=10$)")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("HIN edges")
        ax.grid(True, axis="y")
        ax.legend(loc="upper left", fontsize=5.5)
    fig.tight_layout(pad=0.3, w_pad=0.8)
    fig.savefig(os.path.join(FIG, "scale.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    table_datasets()
    fig_query()
    table_effect()
    fig_maint([("aminer", "A-P-A"), ("douban_movie", "A-M-D-M-A")])
    if RUN_ALL:
        table_build()
        table_maint()
        table_ops()
        table_cross()
        table_ablation()
        table_dist()
        table_stability()
        fig_scale()
    print(f"done (backend={'pgf' if USE_PGF else 'pdf'})")
