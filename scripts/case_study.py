#!/usr/bin/env python3
"""AMiner case study: HSC vs. (k,P)-core community of a named author.

usage: python3 -I case_study.py <sach_exp> <aminer_dir> <raw_aminer_dir> <out.txt>
       [--mp A-P-A] [--ks 4,8] [--names "Jiawei Han;Christos Faloutsos"]
"""
import subprocess
import sys
from collections import defaultdict


def main():
    if len(sys.argv) < 5:
        print(__doc__)
        sys.exit(1)
    exe, data, raw, out = sys.argv[1:5]
    opts = dict(zip(sys.argv[5::2], sys.argv[6::2]))
    mp = opts.get("--mp", "A-P-A")
    ks = opts.get("--ks", "4,8")
    names = opts.get("--names", "Jiawei Han;Christos Faloutsos;Philip S. Yu").split(";")
    raw2new, new2raw = {}, {}
    with open(f"{data}/idmap.txt") as f:
        for line in f:
            v, t, r = line.split()
            if t == "A":
                raw2new[int(r)] = int(v)
                new2raw[int(v)] = int(r)
    name_of, id_of = {}, {}
    with open(f"{raw}/author2id.txt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if "\t" not in line:
                continue
            nm, r = line.rstrip("\n").rsplit("\t", 1)
            try:
                r = int(r)
            except ValueError:
                continue
            name_of[r] = nm.strip()
            id_of.setdefault(nm.strip(), r)
    lines = []
    for nm in names:
        if nm not in id_of or id_of[nm] not in raw2new:
            lines.append(f"## {nm}: not found\n")
            continue
        q = raw2new[id_of[nm]]
        res = subprocess.run([exe, data, "community", "--mp", mp, "--q", str(q), "--ks", ks],
                             capture_output=True, text=True, check=True).stdout
        head = res.splitlines()[0]
        comm = defaultdict(list)
        nbrs = []
        for ln in res.splitlines()[1:]:
            k, model, v, w, s = ln.split()
            if model == "NBR":
                nbrs.append((float(w), int(v), int(s)))
                continue
            comm[(int(k), model)].append((float(w), int(v), float(s)))
        lines.append(f"## {nm} (vertex {q}; {head[2:]}) meta-path {mp}\n")
        lines.append(f"P-neighbours ({len(nbrs)}): " + "; ".join(
            f"{name_of.get(new2raw[v], v)} ({w:g} papers, core {c})" for w, v, c in sorted(nbrs, reverse=True)) + "\n")
        for k in sorted({k for k, _ in comm}):
            hs = {v for _, v, _ in comm[(k, "HSC")]}
            inn = [name_of.get(new2raw[v], v) for w, v, c in sorted(nbrs, reverse=True) if v in hs]
            dropped = [f"{name_of.get(new2raw[v], v)} ({w:g})" for w, v, c in sorted(nbrs, reverse=True) if v not in hs]
            lines.append(f"k={k}: co-authors kept in HSC: {len(inn)}: {'; '.join(inn)} | not kept: {len(dropped)}: {'; '.join(dropped)}\n")
            hsc = sorted(comm[(k, "HSC")], reverse=True)
            csh = comm[(k, "CSH")]
            if hsc:
                f = min(w for w, _, _ in hsc)
                lines.append(f"k={k}: HSC |C|={len(hsc)} f(C)={f:g} members (#papers): " +
                             "; ".join(f"{name_of.get(new2raw[v], v)} ({w:g})" for w, v, _ in hsc[:40]) +
                             (" ..." if len(hsc) > 40 else "") + "\n")
            if csh:
                ws = sorted(w for w, _, _ in csh)
                lines.append(f"k={k}: (k,P)-core community |C|={len(csh)} min={ws[0]:g} "
                             f"median={ws[len(ws)//2]:g} share with <=2 papers="
                             f"{sum(1 for w in ws if w <= 2)/len(ws):.3f}\n")
        lines.append("\n")
    with open(out, "w", encoding="utf-8") as f:
        f.writelines(lines)
    sys.stdout.writelines(lines)


if __name__ == "__main__":
    main()
