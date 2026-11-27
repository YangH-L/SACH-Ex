#!/usr/bin/env bash
# Community drift over update streams (stability) and the AMiner case study.
# Runs whose results already exist are skipped.
. "$(dirname "$0")/env.sh"
for pair in "douban_movie A-M-D-M-A" "aminer A-P-A" "imdb A-M-D-M-A" "lastfm A-U-A" "dblp_full A-P-A"; do
  set -- $pair; d=$1; mp=$2
  if [ -f "$OUT/stability.csv" ] && grep -q "^$d,$mp," "$OUT/stability.csv"; then continue; fi
  run stability "$d" stability --mp "$mp" --ops mix --batch 100 --nb 10 --ks 8 --nq 100 --kcap 64 --seed 5
done
RAW=${RAW:-$ROOT/data_raw/hinds}
if [ -d "$DATA/aminer" ] && [ -f "$RAW/Aminer/author2id.txt" ] && [ ! -s "$OUT/case_study.txt" ]; then
  log "case study (AMiner)"
  python3 -I "$ROOT/scripts/case_study.py" "$EXP" "$DATA/aminer" "$RAW/Aminer" "$OUT/case_study.txt" \
    --mp A-P-A --ks 4,6 --names "Jiawei Han;Christos Faloutsos;Philip S. Yu;Jian Pei"
fi
