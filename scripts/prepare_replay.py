#!/usr/bin/env python3
"""Audits RAW (/root/hin_public) and HINData (/root/HINData) for edge/entity
timestamps (P2) and builds 80%/20% chronological HIN replay splits.

Usage:
  python3 -I scripts/prepare_replay.py <raw_root> <hindata_root> <out_dir>
"""
from collections import Counter, defaultdict
import json
import os
import re
import sys

SPLIT = re.compile(r"[\s,]+")


def inspect_cols(path, max_lines=20):
    sample = []
    ncols = Counter()
    total = 0
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            ps = [p for p in SPLIT.split(line.strip()) if p]
            if not ps:
                continue
            total += 1
            ncols[len(ps)] += 1
            if len(sample) < max_lines:
                sample.append(ps)
    return total, dict(ncols), sample


def build_rating_replay(name, src_dir, rel_file, tu, ti, types, other_rels, out_dir):
    """Builds 80% initial HIN + 20% chronological edge stream for timestamped rating interactions."""
    present = {t: set() for t in types}
    ts_rows = []
    with open(os.path.join(src_dir, rel_file), encoding="utf-8", errors="replace") as f:
        for line in f:
            ps = [p for p in SPLIT.split(line.strip()) if p]
            if len(ps) < 4:
                continue
            u, it, rating, ts = int(ps[0]), int(ps[1]), float(ps[2]), int(float(ps[3]))
            present[tu].add(u)
            present[ti].add(it)
            ts_rows.append((ts, u, it, rating))

    static_edges_raw = []
    for fn, t1, t2 in other_rels:
        p = os.path.join(src_dir, fn)
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8", errors="replace") as f:
            for line in f:
                ps = [x for x in SPLIT.split(line.strip()) if x]
                if len(ps) < 2:
                    continue
                try:
                    a, b = int(ps[0]), int(ps[1])
                except ValueError:
                    continue
                present[t1].add(a)
                present[t2].add(b)
                static_edges_raw.append((t1, a, t2, b))

    nid, idmap, nxt = {}, [], 0
    for t in types:
        for raw in sorted(present[t]):
            nid[(t, raw)] = nxt
            idmap.append((nxt, t, raw))
            nxt += 1
    n = nxt

    # Deduplicate (u, item) edges keeping earliest timestamp
    earliest = {}
    for ts, u, it, rating in ts_rows:
        u_id, i_id = nid[(tu, u)], nid[(ti, it)]
        e = (min(u_id, i_id), max(u_id, i_id))
        if e not in earliest or ts < earliest[e][0]:
            earliest[e] = (ts, u, it, rating)

    ordered = sorted((ts, e[0], e[1], u, it, rating) for e, (ts, u, it, rating) in earliest.items())
    split_idx = int(0.8 * len(ordered))
    init_part = ordered[:split_idx]
    stream_part = ordered[split_idx:]

    # Weights from earliest 80% ratings (fallback to overall mean if item unseen in first 80%)
    s80, c80, cu80 = defaultdict(float), defaultdict(int), defaultdict(int)
    for _, _, _, u, it, rating in init_part:
        s80[it] += rating
        c80[it] += 1
        cu80[u] += 1
    overall_mean = (sum(s80.values()) / sum(c80.values())) if c80 else 0.0

    w = [0.0] * n
    for it in present[ti]:
        w[nid[(ti, it)]] = (s80[it] / c80[it]) if c80[it] > 0 else overall_mean
    for u in present[tu]:
        w[nid[(tu, u)]] = float(cu80.get(u, 0))

    init_edges = set((u_id, v_id) for _, u_id, v_id, _, _, _ in init_part)
    for t1, a, t2, b in static_edges_raw:
        ua, vb = nid[(t1, a)], nid[(t2, b)]
        if ua != vb:
            init_edges.add((min(ua, vb), max(ua, vb)))

    ds_out = os.path.join(out_dir, name)
    os.makedirs(ds_out, exist_ok=True)
    tix = {t: idx for idx, t in enumerate(types)}
    with open(os.path.join(ds_out, "types.txt"), "w") as f:
        for idx, t in enumerate(types):
            f.write(f"{idx} {t}\n")
    with open(os.path.join(ds_out, "nodes.txt"), "w") as f:
        for v, t, _ in idmap:
            f.write(f"{v} {tix[t]}\n")
    with open(os.path.join(ds_out, "weights.txt"), "w") as f:
        for v in range(n):
            f.write(f"{v} {w[v]:.6g}\n")
    with open(os.path.join(ds_out, "edges.txt"), "w") as f:
        for u_id, v_id in sorted(init_edges):
            f.write(f"{u_id} {v_id}\n")
    with open(os.path.join(ds_out, "stream.txt"), "w") as f:
        for _, u_id, v_id, _, _, _ in stream_part:
            f.write(f"{u_id} {v_id}\n")

    return {
        "dataset": name,
        "vertices": n,
        "total_timestamped_unique_edges": len(ordered),
        "init_80pct_ts_edges": len(init_part),
        "init_total_hin_edges": len(init_edges),
        "replay_20pct_edges": len(stream_part),
        "ts_min": ordered[0][0] if ordered else None,
        "ts_split": ordered[split_idx][0] if split_idx < len(ordered) else None,
        "ts_max": ordered[-1][0] if ordered else None,
    }


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    raw_root, hindata_root, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)

    audit = {"checked_sources": {}, "built_replays": []}

    # Audit every directory in raw_root
    for sub in sorted(os.listdir(raw_root)):
        sp = os.path.join(raw_root, sub)
        if not os.path.isdir(sp) or sub.startswith("."):
            continue
        files_info = {}
        for fn in sorted(os.listdir(sp)):
            fp = os.path.join(sp, fn)
            if os.path.isfile(fp) and not fn.startswith("README"):
                tot, ncols, samp = inspect_cols(fp, 3)
                files_info[fn] = {"lines": tot, "col_counts": ncols, "sample": samp}
        audit["checked_sources"][f"hin_public/{sub}"] = files_info

    if os.path.isdir(hindata_root):
        for sub in sorted(os.listdir(hindata_root)):
            sp = os.path.join(hindata_root, sub)
            if os.path.isdir(sp):
                audit["checked_sources"][f"HINData/{sub}"] = {
                    "files": sorted(os.listdir(sp)),
                    "has_timestamp": False,
                    "note": "vertex.txt (id, type) and graph.txt (adjacency list with sequential edge IDs, no timestamps)."
                }

    # Check Aminer paper_year.txt and Douban Book book_year.dat distributions
    py_path = os.path.join(raw_root, "Aminer", "paper_year.txt")
    if os.path.exists(py_path):
        ys = []
        with open(py_path) as f:
            for ln in f:
                ps = ln.split()
                if len(ps) >= 2:
                    ys.append(int(ps[1]))
        audit["aminer_paper_year_summary"] = {
            "count": len(ys),
            "distinct_values": len(set(ys)),
            "min": min(ys) if ys else None,
            "max": max(ys) if ys else None,
            "top5": Counter(ys).most_common(5),
            "note": "year IDs are re-indexed category integers 0..N-1 without year2id mapping (cannot verify monotonic chronological order of IDs)."
        }

    by_path = os.path.join(raw_root, "Douban Book", "book_year.dat")
    if os.path.exists(by_path):
        ys = []
        with open(by_path) as f:
            for ln in f:
                ps = ln.split()
                if len(ps) >= 2:
                    ys.append(int(ps[1]))
        audit["douban_book_year_summary"] = {
            "count": len(ys),
            "distinct_values": len(set(ys)),
            "min": min(ys) if ys else None,
            "max": max(ys) if ys else None,
            "top5": Counter(ys).most_common(5),
            "note": "year IDs are re-indexed category integers without raw year mapping."
        }

    # Build genuine Unix-timestamp replays:
    # 1. Amazon (user_item.dat has exact Unix second timestamps; meta-path I-U-I)
    az_dir = os.path.join(raw_root, "Amazon")
    if os.path.isdir(az_dir):
        info = build_rating_replay(
            "amazon_ts", az_dir, "user_item.dat", "U", "I",
            ["U", "I", "V", "C", "R"],
            [("item_view.dat", "I", "V"), ("item_category.dat", "I", "C"), ("item_brand.dat", "I", "R")],
            out_dir,
        )
        info["metapath"] = "I-U-I"
        audit["built_replays"].append(info)

    # 2. MovieLens (user_movie.dat has exact Unix second timestamps; meta-path M-U-M)
    ml_dir = os.path.join(raw_root, "Movielens")
    if os.path.isdir(ml_dir):
        info = build_rating_replay(
            "movielens_ts", ml_dir, "user_movie.dat", "U", "M",
            ["U", "A", "O", "M", "T"],
            [("user_age.dat", "U", "A"), ("user_occupation.dat", "U", "O"), ("movie_genre.dat", "M", "T")],
            out_dir,
        )
        info["metapath"] = "M-U-M"
        audit["built_replays"].append(info)

    with open(os.path.join(out_dir, "timestamp_audit.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2, ensure_ascii=False)
    print(json.dumps({"built_replays": audit["built_replays"],
                      "aminer_year": audit.get("aminer_paper_year_summary"),
                      "douban_book_year": audit.get("douban_book_year_summary")},
                     indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
