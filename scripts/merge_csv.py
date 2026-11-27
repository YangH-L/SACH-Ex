#!/usr/bin/env python3
"""Concatenates CSV shards with identical headers into one CSV.

usage: python3 -I scripts/merge_csv.py <out.csv> <shard.csv> [<shard.csv> ...]
"""
import sys

out, shards = sys.argv[1], sys.argv[2:]
header, rows = None, []
for p in shards:
    with open(p) as f:
        lines = f.read().splitlines()
    if not lines:
        continue
    if header is None:
        header = lines[0]
    elif lines[0] != header:
        sys.exit(f"header mismatch in {p}")
    rows += [l for l in lines[1:] if l and l != header]
with open(out, "w") as f:
    f.write(header + "\n" + "\n".join(rows) + "\n")
print(f"{out}: {len(rows)} rows from {len(shards)} shards")
