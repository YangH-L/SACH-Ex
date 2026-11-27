#!/usr/bin/env python3
"""Converts the public HIN benchmark datasets (librahu/HIN-Datasets-for-
Recommendation-and-Network-Embedding layout) into the generic format read by
sach_exp: types.txt, nodes.txt, edges.txt, weights.txt, idmap.txt, meta.json.

usage: python3 -I convert_public.py <raw_root> <out_root> [dataset ...]

Vertex ids are grouped by type in the listed order (raw ids ascending inside a
type). A vertex exists if it occurs in a kept relation. The significance of a
vertex is derived from the interaction data (see SPECS) and is 0 for types
that are never used as anchors.
"""
import json
import os
import re
import sys
from collections import defaultdict

# relation: (file, type of column 0, type of column 1, value column or None)
SPECS = {
    "douban_movie": dict(
        dir="Douban Movie", types="U M G A D T".split(),
        rels=[("user_movie.dat", "U", "M", 2), ("user_group.dat", "U", "G", None),
              ("user_user.dat", "U", "U", None), ("movie_actor.dat", "M", "A", None),
              ("movie_director.dat", "M", "D", None), ("movie_type.dat", "M", "T", None)],
        rating=("user_movie.dat", "U", "M"), propagate={"A": "movie_actor.dat",
                                                        "D": "movie_director.dat"}),
    "douban_book": dict(
        dir="Douban Book", types="U B G L A P Y".split(),
        rels=[("user_book.dat", "U", "B", 2), ("user_group.dat", "U", "G", None),
              ("user_user.dat", "U", "U", None), ("user_location.dat", "U", "L", None),
              ("book_author.dat", "B", "A", None), ("book_publisher.dat", "B", "P", None),
              ("book_year.dat", "B", "Y", None)],
        rating=("user_book.dat", "U", "B"), propagate={"A": "book_author.dat",
                                                       "P": "book_publisher.dat"}),
    "yelp": dict(
        dir="Yelp", types="U B O C L".split(),
        rels=[("user_business.dat", "U", "B", 2), ("user_compliment.dat", "U", "O", None),
              ("user_user.dat", "U", "U", None), ("business_category.dat", "B", "C", None),
              ("business_city.dat", "B", "L", None)],
        rating=("user_business.dat", "U", "B"), propagate={}),
    "lastfm": dict(
        dir="LastFM", types="U A T".split(),
        rels=[("user_artist.dat", "U", "A", 2), ("user_user(original).dat", "U", "U", None),
              ("artist_tag.dat", "A", "T", None)],
        plays=("user_artist.dat", "U", "A")),
    "aminer": dict(
        dir="Aminer", types="A P C R Y".split(),
        rels=[("paper_author.txt", "P", "A", None), ("paper_conference.txt", "P", "C", None),
              ("paper_type.txt", "P", "R", None), ("paper_year.txt", "P", "Y", None)],
        counts={"A": "paper_author.txt", "C": "paper_conference.txt"}),
    "dblp": dict(
        dir="DBLP", types="A P C T".split(),
        rels=[("paper_author.dat", "P", "A", None), ("paper_conference.dat", "P", "C", None),
              ("paper_type.dat", "P", "T", None)],
        counts={"A": "paper_author.dat", "C": "paper_conference.dat"}),
    "amazon": dict(
        dir="Amazon", types="U I V C R".split(),
        rels=[("user_item.dat", "U", "I", 2), ("item_view.dat", "I", "V", None),
              ("item_category.dat", "I", "C", None), ("item_brand.dat", "I", "R", None)],
        rating=("user_item.dat", "U", "I"), propagate={}),
    "movielens": dict(
        dir="Movielens", types="U A O M T".split(),
        rels=[("user_movie.dat", "U", "M", 2), ("user_age.dat", "U", "A", None),
              ("user_occupation.dat", "U", "O", None), ("movie_genre.dat", "M", "T", None)],
        rating=("user_movie.dat", "U", "M"), propagate={}),
}

SPLIT = re.compile(r"[\s,]+")


def read_rel(path, vcol):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p for p in SPLIT.split(line.strip()) if p]
            if len(parts) < 2:
                continue
            try:
                a, b = int(parts[0]), int(parts[1])
                v = float(parts[vcol]) if vcol is not None and len(parts) > vcol else None
            except ValueError:
                continue
            rows.append((a, b, v))
    return rows


def convert(name, raw_root, out_root):
    sp = SPECS[name]
    src = os.path.join(raw_root, sp["dir"])
    types = sp["types"]
    rel_rows = {}
    present = {t: set() for t in types}
    for fn, t1, t2, vcol in sp["rels"]:
        rows = read_rel(os.path.join(src, fn), vcol)
        rel_rows[fn] = (t1, t2, rows)
        for a, b, _ in rows:
            present[t1].add(a)
            present[t2].add(b)
    nid, idmap, nxt = {}, [], 0
    for ti, t in enumerate(types):
        for raw in sorted(present[t]):
            nid[(t, raw)] = nxt
            idmap.append((nxt, t, raw))
            nxt += 1
    n = nxt
    edges = set()
    for fn, (t1, t2, rows) in rel_rows.items():
        for a, b, _ in rows:
            u, v = nid[(t1, a)], nid[(t2, b)]
            if u != v:
                edges.add((min(u, v), max(u, v)))
    w = [0.0] * n
    if "rating" in sp:
        fn, tu, ti = sp["rating"]
        _, _, rows = rel_rows[fn]
        s, c, cu = defaultdict(float), defaultdict(int), defaultdict(int)
        for a, b, v in rows:
            if v is None:
                continue
            s[b] += v
            c[b] += 1
            cu[a] += 1
        mean = {b: s[b] / c[b] for b in c}
        for b, m in mean.items():
            w[nid[(ti, b)]] = m
        for a, k in cu.items():
            w[nid[(tu, a)]] = float(k)
        for t, pf in sp["propagate"].items():  # mean of the items' mean ratings
            t1, t2, prow = rel_rows[pf]
            acc, cnt = defaultdict(float), defaultdict(int)
            for a, b, _ in prow:
                item, other = (a, b) if t1 == ti else (b, a)
                if item in mean:
                    acc[other] += mean[item]
                    cnt[other] += 1
            for o in cnt:
                w[nid[(t, o)]] = acc[o] / cnt[o]
    if "plays" in sp:
        fn, tu, ta = sp["plays"]
        _, _, rows = rel_rows[fn]
        pu, pa = defaultdict(float), defaultdict(float)
        for a, b, v in rows:
            pu[a] += v or 0.0
            pa[b] += v or 0.0
        for a, x in pu.items():
            w[nid[(tu, a)]] = x
        for b, x in pa.items():
            w[nid[(ta, b)]] = x
    if "counts" in sp:
        for t, fn in sp["counts"].items():
            t1, t2, rows = rel_rows[fn]
            cnt = defaultdict(int)
            for a, b, _ in rows:
                cnt[b if t2 == t else a] += 1
            for o, k in cnt.items():
                w[nid[(t, o)]] = float(k)
    out = os.path.join(out_root, name)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "types.txt"), "w") as f:
        for i, t in enumerate(types):
            f.write(f"{i} {t}\n")
    tix = {t: i for i, t in enumerate(types)}
    with open(os.path.join(out, "nodes.txt"), "w") as f:
        for v, t, raw in idmap:
            f.write(f"{v} {tix[t]}\n")
    with open(os.path.join(out, "idmap.txt"), "w") as f:
        for v, t, raw in idmap:
            f.write(f"{v} {t} {raw}\n")
    with open(os.path.join(out, "edges.txt"), "w") as f:
        for u, v in sorted(edges):
            f.write(f"{u} {v}\n")
    with open(os.path.join(out, "weights.txt"), "w") as f:
        for v in range(n):
            f.write(f"{v} {w[v]:.6g}\n")
    counts = {t: len(present[t]) for t in types}
    meta = dict(name=name, n=n, m=len(edges), types=counts,
                relations=[r[0] for r in sp["rels"]])
    with open(os.path.join(out, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(f"{name}: n={n} m={len(edges)} " + " ".join(f"{t}={counts[t]}" for t in types))


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    raw_root, out_root = sys.argv[1], sys.argv[2]
    names = sys.argv[3:] or list(SPECS)
    for nm in names:
        convert(nm, raw_root, out_root)


if __name__ == "__main__":
    main()
