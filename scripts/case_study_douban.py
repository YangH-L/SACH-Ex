#!/usr/bin/env python3
"""P0-C.5 Case study on douban_movie A-M-D-M-A:
Selects 3 query actors with HSC community size in [5, 30] and outputs the full
community member lists (with raw actor IDs, HIN IDs, movie counts, majority genre,
and significance) alongside CSH and TH comparisons.

Usage:
  python3 -I scripts/case_study_douban.py <sach_exp> <douban_movie_dir> <raw_douban_movie_dir> <out_prefix>
"""
from collections import Counter, defaultdict
import os
import subprocess
import sys


def main():
    if len(sys.argv) < 5:
        print(__doc__)
        sys.exit(1)
    exe, data_dir, raw_dir, out_prefix = sys.argv[1:5]

    # Check if any name mapping exists in raw_dir
    raw_files = sorted(os.listdir(raw_dir)) if os.path.isdir(raw_dir) else []
    name_map = {}
    for fn in raw_files:
        if "name" in fn.lower() or "actor2id" in fn.lower() or "id2name" in fn.lower():
            with open(os.path.join(raw_dir, fn), encoding="utf-8", errors="replace") as f:
                for line in f:
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) >= 2:
                        try:
                            name_map[int(ps[0])] = ps[1]
                        except ValueError:
                            try:
                                name_map[int(ps[1])] = ps[0]
                            except ValueError:
                                pass

    vid2raw = {}
    actors = []
    with open(os.path.join(data_dir, "idmap.txt"), encoding="utf-8") as f:
        for line in f:
            v, t, r = line.split()
            v, r = int(v), int(r)
            if t == "A":
                vid2raw[v] = r
                actors.append(v)

    weights = {}
    with open(os.path.join(data_dir, "weights.txt"), encoding="utf-8") as f:
        for line in f:
            v, w = line.split()
            weights[int(v)] = float(w)

    # Movie count and majority genre per raw actor id
    m_types = defaultdict(list)
    mt_path = os.path.join(raw_dir, "movie_type.dat")
    if os.path.exists(mt_path):
        with open(mt_path, encoding="utf-8") as f:
            for line in f:
                ps = line.split()
                if len(ps) >= 2:
                    m_types[int(ps[0])].append(int(ps[1]))
    a_movies = defaultdict(int)
    a_genres = defaultdict(Counter)
    ma_path = os.path.join(raw_dir, "movie_actor.dat")
    if os.path.exists(ma_path):
        with open(ma_path, encoding="utf-8") as f:
            for line in f:
                ps = line.split()
                if len(ps) >= 2:
                    m, a = int(ps[0]), int(ps[1])
                    a_movies[a] += 1
                    for t in m_types.get(m, []):
                        a_genres[a][t] += 1

    def fmt_actor(v):
        r = vid2raw.get(v, -1)
        nm = name_map.get(r, f"Actor#{r}")
        mc = a_movies.get(r, 0)
        mg = min(a_genres[r].items(), key=lambda kv: (-kv[1], kv[0]))[0] if a_genres.get(r) else -1
        gstr = f"Type#{mg}" if mg >= 0 else "N/A"
        return nm, r, mc, gstr

    # Probe candidate actors across k in [8, 12, 16, 20, 24, 32] to find 3 diverse queries with 5 <= |HSC| <= 30
    # Prefer actors with >= 5 movies and distinct community sizes/thresholds
    cand_actors = sorted(actors, key=lambda v: (-a_movies.get(vid2raw[v], 0), -weights.get(v, 0.0), v))
    chosen = []
    seen_sets = []

    for q in cand_actors[:400]:
        if len(chosen) >= 3:
            break
        out = subprocess.run(
            [exe, data_dir, "community", "--mp", "A-M-D-M-A", "--q", str(q), "--ks", "8,12,16,20,24,32"],
            capture_output=True, text=True, check=True
        ).stdout.splitlines()
        head = out[0]
        by_km = defaultdict(list)
        for ln in out[1:]:
            ps = ln.split()
            if len(ps) == 5 and ps[1] != "NBR":
                k_val, m_name, vid, w_val, s_val = int(ps[0]), ps[1], int(ps[2]), float(ps[3]), float(ps[4])
                by_km[(k_val, m_name)].append((vid, w_val, s_val))
        for k_val in [8, 12, 16, 20, 24, 32]:
            hsc = by_km.get((k_val, "HSC"), [])
            if 8 <= len(hsc) <= 28:
                mset = frozenset(v for v, _, _ in hsc)
                # Ensure low overlap with already chosen case studies
                if all(len(mset & s) / max(1, len(mset | s)) < 0.25 for s in seen_sets):
                    seen_sets.append(mset)
                    chosen.append((q, k_val, head, by_km))
                    break

    txt_lines = [
        "# Case Study: Douban Movie (Meta-path: A-M-D-M-A)\n",
        f"# Raw files checked in {raw_dir}: {', '.join(raw_files)}\n",
        f"# Actor name mapping file present: {'Yes' if name_map else 'No (using raw Actor#<id> from idmap.txt)'}\n\n",
    ]
    csv_lines = [
        "dataset,metapath,ops,batch,nb,mode,seed,case_id,query_vid,query_raw_actor_id,k,comm_size,"
        "csh_size,th_size,member_rank,member_vid,member_raw_actor_id,member_label,movies_count,"
        "majority_genre,significance,sigma_k"
    ]

    for idx_c, (q, k_val, head, by_km) in enumerate(chosen, 1):
        hsc = sorted(by_km[(k_val, "HSC")], key=lambda t: (-t[1], t[0]))
        csh = by_km.get((k_val, "CSH"), [])
        th = by_km.get((k_val, "TH"), [])
        q_nm, q_raw, q_mc, q_g = fmt_actor(q)
        min_w = min(w for _, w, _ in hsc)
        txt_lines.append(
            f"## Case {idx_c}: Query {q_nm} (HIN vid={q}, movies={q_mc}, maj_genre={q_g}, "
            f"w={weights[q]:.4f}; {head[2:]})\n"
        )
        txt_lines.append(
            f"- k = {k_val}: |HSC| = {len(hsc)} (min significance = {min_w:.4f}), "
            f"|CSH| = {len(csh)}, |TH| = {len(th)}\n"
        )
        txt_lines.append("- HSC Members (sorted by significance desc):\n")
        for rnk, (mv, mw, ms) in enumerate(hsc, 1):
            m_nm, m_raw, m_mc, m_g = fmt_actor(mv)
            mark = " [QUERY]" if mv == q else ""
            txt_lines.append(
                f"  {rnk:2d}. {m_nm} (vid={mv}, movies={m_mc}, maj_genre={m_g}): "
                f"w={mw:.4f}, sigma_{k_val}={ms:.4f}{mark}\n"
            )
            csv_lines.append(
                f"douban_movie,A-M-D-M-A,case_study,0,0,HSC,7,{idx_c},{q},{q_raw},{k_val},"
                f"{len(hsc)},{len(csh)},{len(th)},{rnk},{mv},{m_raw},{m_nm},{m_mc},{m_g},"
                f"{mw:.6f},{ms:.6f}"
            )
        txt_lines.append("\n")

    with open(out_prefix + ".txt", "w", encoding="utf-8") as f:
        f.writelines(txt_lines)
    with open(out_prefix + ".csv", "w", encoding="utf-8") as f:
        f.write("\n".join(csv_lines) + "\n")
    print("".join(txt_lines))


if __name__ == "__main__":
    main()
