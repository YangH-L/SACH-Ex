#!/usr/bin/env python3
"""Build the result CSVs used by the m version of the paper (results_m/).

Each output has the same columns as the single-run CSVs read by plots.py, with one
row per configuration: numeric columns are the mean over the available seeds,
`seed` lists the seeds used and `n_seeds` their number.

Sources (relative to TKDE-2026/):
  maint     i3/maint_merged.csv          seeds 7,8,9; only the planned grid of
                                         scripts/run_maint.sh (FULL=0): the rows
                                         listed in i3/out_of_plan_configs.csv are dropped
  query     query_merged.csv             seeds 7,8,9 (i + i2)
  build64   build64_merged.csv           seeds 7,8,9 (i + i2)
  build     i-round build.csv            seed 7, partly 8
  ablation, census, dist_effect, dist_maint, effect, stability, stats
            i-round CSVs                 single run (seed 7; stability uses its own seed 5)
  scale_*   l-version code/results       unchanged
  copied unchanged (all seeds, raw rows; plots_m_extra.py computes the means):
  dyn       dyn_baselines_merged.csv     external baselines (DynamicICS), seeds 7,8,9 for B<=100
  build_icp build_icp_merged.csv         ICP-Index vs union-find construction, seeds 7,8,9
  effect2, replay, sens, corr
            i-round CSVs                 single run (seed 7)
  effect2_labels  i4/effect2_labels.csv  if present (label columns of effect2)
  i5        i5/dyn_full_merged.csv, i5/replay_full.csv: our side with all levels (see below)
  maint_raw same rows as maint before averaging (per-run statistics: latency ratios, DownProp counts)

usage: python3 -I scripts/aggregate_m.py <TKDE-2026 dir> <i-round results dir> <l results dir> <out dir>
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT, IRES, LRES, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)

KEYS = {
    "maint": ["dataset", "metapath", "ops", "batch", "nb", "mode"],
    "query": ["dataset", "metapath", "k"],
    "build64": ["dataset", "metapath", "kcap"],
    "build": ["dataset", "metapath", "kcap"],
}


def mean_by(df, key):
    cols = list(df.columns)
    num = {}
    for c in cols:
        if c in key or c == "seed":
            continue
        v = pd.to_numeric(df[c], errors="coerce")
        # numeric column: every non-empty value parses
        if v.notna().sum() == df[c].notna().sum() and df[c].notna().any():
            num[c] = v
    d = df.copy()
    for c, v in num.items():
        d[c] = v
    g = d.groupby(key, sort=False, dropna=False)
    out = g.first().reset_index()
    for c in num:
        out[c] = g[c].mean().values
    seeds = g["seed"].apply(lambda s: ",".join(str(int(x)) for x in sorted(set(s.dropna()))))
    out["seed"] = seeds.values
    out["n_seeds"] = g["seed"].apply(lambda s: s.dropna().nunique()).values
    return out[cols + ["n_seeds"]]


def save(name, df):
    p = os.path.join(OUT, name + ".csv")
    df.to_csv(p, index=False)
    print(f"{name:12s} rows={len(df):5d}  n_seeds={df.n_seeds.value_counts().to_dict() if 'n_seeds' in df else '-'}")


# main maintenance table: planned grid only
m = pd.read_csv(os.path.join(ROOT, "i3", "maint_merged.csv"))
oop = pd.read_csv(os.path.join(ROOT, "i3", "out_of_plan_configs.csv"))
k4 = ["dataset", "metapath", "ops", "batch"]
m = m.merge(oop[k4].drop_duplicates().assign(_oop=1), on=k4, how="left")
m = m[m._oop.isna()].drop(columns="_oop")
save("maint", mean_by(m, KEYS["maint"]))
m.to_csv(os.path.join(OUT, "maint_raw.csv"), index=False)  # per-run rows of the planned grid (all seeds)
print(f"maint_raw    rows={len(m):5d}")

save("query", mean_by(pd.read_csv(os.path.join(ROOT, "query_merged.csv")), KEYS["query"]))
save("build64", mean_by(pd.read_csv(os.path.join(ROOT, "build64_merged.csv")), KEYS["build64"]))
save("build", mean_by(pd.read_csv(os.path.join(IRES, "build.csv")), KEYS["build"]))

for name in ["ablation", "census", "dist_effect", "dist_maint", "effect", "stability", "stats"]:
    d = pd.read_csv(os.path.join(IRES, name + ".csv"))
    d["n_seeds"] = 1
    save(name, d)

for name in ["scale_build", "scale_maint", "scale_stats"]:
    d = pd.read_csv(os.path.join(LRES, name + ".csv"))
    save(name, d)

import shutil
for src, name in [(os.path.join(ROOT, "dyn_baselines_merged.csv"), "dyn"),
                  (os.path.join(ROOT, "build_icp_merged.csv"), "build_icp"),
                  (os.path.join(IRES, "effect2.csv"), "effect2"),
                  (os.path.join(IRES, "replay.csv"), "replay"),
                  (os.path.join(IRES, "sens.csv"), "sens"),
                  (os.path.join(IRES, "corr.csv"), "corr"),
                  (os.path.join(ROOT, "i4", "effect2_labels.csv"), "effect2_labels")]:
    if os.path.exists(src):
        shutil.copyfile(src, os.path.join(OUT, name + ".csv"))
        print(f"{name:12s} copied from {src}")

# i5: our side of the baseline comparison and of the replay rerun with all levels (--kcap 2147483647)
# on the same update streams. In dyn.csv the K=64 rows of our modes on the four pairs with k_max > 64
# are replaced by the all-level rows (kept apart in dyn_k64.csv); AMiner A-P-A (k_max = 47 < 64) keeps
# its K=64 rows, which index all levels. replay.csv gets the all-level rows next to the K=64 rows.
I5 = os.path.join(ROOT, "i5")
if os.path.exists(os.path.join(I5, "dyn_full_merged.csv")):
    dyn = pd.read_csv(os.path.join(OUT, "dyn.csv"))
    full = pd.read_csv(os.path.join(I5, "dyn_full_merged.csv"))
    ours = ["inc", "hscci", "rebuild", "rebuild_c"]
    rep = dyn.dataset.isin(full.dataset.unique()) & dyn["mode"].isin(ours)
    dyn[rep].to_csv(os.path.join(OUT, "dyn_k64.csv"), index=False)
    dyn = dyn[~rep].copy()
    dyn["kcap"] = np.where(dyn["mode"].isin(ours), 64, np.nan)
    dyn = pd.concat([dyn, full], ignore_index=True)
    dyn.to_csv(os.path.join(OUT, "dyn.csv"), index=False)
    print(f"dyn          our rows of {sorted(full.dataset.unique())} replaced by i5 all-level rows ({len(full)}); K=64 rows in dyn_k64.csv ({int(rep.sum())})")
    rp = pd.read_csv(os.path.join(OUT, "replay.csv"))
    rf = pd.read_csv(os.path.join(I5, "replay_full.csv"))
    rp["kcap"] = np.where(rp["mode"].isin(["inc", "hscci", "rebuild"]), 64, np.nan)
    rp = pd.concat([rp, rf], ignore_index=True)
    rp.to_csv(os.path.join(OUT, "replay.csv"), index=False)
    print(f"replay       + i5 all-level rows ({len(rf)})")
