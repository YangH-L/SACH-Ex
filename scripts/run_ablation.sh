#!/usr/bin/env bash
# Ablation of the forest repair: full method (inc), without connectivity
# certificates and path merges (nocert), ancestor-closed marking (inc_full) and
# whole-tree repair (tree). Runs already recorded in ablation.csv are skipped.
. "$(dirname "$0")/env.sh"
SEED=${SEED:-7}
for pair in "douban_movie A-M-D-M-A" "aminer A-P-A" "imdb A-M-D-M-A" "lastfm A-U-A"; do
  set -- $pair; d=$1; mp=$2
  for op in wgt del ins mix; do
    for B in 1 10; do
      if [ -f "$OUT/ablation.csv" ] && grep -q "^$d,$mp,$op,$B,[0-9]*,tree,$SEED," "$OUT/ablation.csv"; then continue; fi
      run ablation "$d" maint --mp "$mp" --ops "$op" --batch "$B" --nb 8 --rebuild_every 8 \
          --modes inc,nocert,inc_full,tree --kcap 64 --verify --seed "$SEED"
    done
  done
done
