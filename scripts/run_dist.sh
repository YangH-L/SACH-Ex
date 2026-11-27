#!/usr/bin/env bash
# Sensitivity to the significance distribution: real values vs. synthetic
# independent / correlated / anti-correlated values (Borzsonyi et al.).
. "$(dirname "$0")/env.sh"
SEED=${SEED:-7}
# Runs already recorded are skipped.
has() {  # <csv> <pattern>
  [ -f "$OUT/$1.csv" ] && grep -q "$2" "$OUT/$1.csv"
}
for w in real ind corr anti; do
  for pair in "douban_movie A-M-D-M-A" "aminer A-P-A" "imdb A-M-D-M-A"; do
    set -- $pair; d=$1; mp=$2
    lab=$d; [ "$w" = real ] || lab="$d\\[$w\\]"
    has dist_effect "^$lab,$mp,.*,$SEED\$" || run dist_effect "$d" effect --mp "$mp" --ks 4,8,16,32 --nq 200 --r 1,10,100 --kcap 64 --weights "$w" --seed "$SEED"
    if [ "${QUERY:-0}" = 1 ]; then
      run dist_query "$d" query --mp "$mp" --ks 8,32 --nq 100 --nq_online 5 --budget 10 --kcap 64 --weights "$w" --seed "$SEED"
    fi
    for B in 1 100; do
      case $B in 1) NB=20;; *) NB=5;; esac
      has dist_maint "^$lab,$mp,mix,$B,[0-9]*,rebuild_c,$SEED," && continue
      run dist_maint "$d" maint --mp "$mp" --ops mix --batch "$B" --nb "$NB" --rebuild_every 5 \
          --modes inc,hscci,rebuild,rebuild_c --kcap 64 --verify --seed "$SEED" --weights "$w"
    done
  done
done
