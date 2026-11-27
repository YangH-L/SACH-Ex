#!/usr/bin/env bash
# Index maintenance: incremental HSCI (inc) and HSCCI (hscci) vs. rebuilding
# (rebuild = HSCI, rebuild_c = HSCCI) and, for the pairs of the maintenance
# figure, per-component recomputation (comp).
#   * FULL_PAIRS (default: the two pairs of the maintenance figure): every
#     update type at every batch size, with CompRe at B = 1 and 100;
#   * the other pairs of MAINT_PAIRS: every update type at B = 1 and mixed
#     streams at every batch size (FULL=1 runs the full grid for every pair);
#   * large datasets (BIG): mixed streams only, with fewer batches.
# Runs whose rows are already in $OUT/maint.csv are skipped, so an interrupted
# run can simply be restarted.
# Sharding: ONLY="d1 d2" restricts the run to these datasets and MAINT_CSV
# names the output (default maint); merge shards with scripts/merge_csv.py.
. "$(dirname "$0")/env.sh"
FULL=${FULL:-0}
FULL_PAIRS=${FULL_PAIRS:-"douban_movie:A-M-D-M-A aminer:A-P-A"}
BATCHES=${BATCHES:-"1 10 100 1000"}
CSV=${MAINT_CSV:-maint}
ONLY=${ONLY:-}
SEED=${SEED:-7}
EXTRA_MODES=${EXTRA_MODES:-",rebuild_idx"}
selected() { [ -z "$ONLY" ] || [[ " $ONLY " == *" $1 "* ]]; }
has_rows() {  # <dataset> <meta-path> <op> <B> <modes>: all modes recorded for $SEED?
  local f="$OUT/$CSV.csv" m
  [ -f "$f" ] || return 1
  for m in ${5//,/ }; do
    grep -q "^$1,$2,$3,$4,[0-9]*,$m,$SEED," "$f" || return 1
  done
}
one() {  # <dataset> <meta-path> <op> <B> <with CompRe: 0/1> <large: 0/1>
  local d=$1 mp=$2 op=$3 B=$4 NB RE MODES="inc,hscci,rebuild,rebuild_c${EXTRA_MODES}"
  if [ "$6" = 1 ]; then
    case $B in 1) NB=10;; 10) NB=5;; 100) NB=3;; *) NB=2;; esac
    RE=$NB
  else
    case $B in 1) NB=20;; 10) NB=10;; 100) NB=5;; *) NB=3;; esac
    RE=$(( NB / 3 > 0 ? NB / 3 : 1 ))
  fi
  if [ "$5" = 1 ] && { [ "$B" = 1 ] || [ "$B" = 100 ]; }; then MODES="$MODES,comp"; fi
  has_rows "$d" "$mp" "$op" "$B" "$MODES" && return 0
  run "$CSV" "$d" maint --mp "$mp" --ops "$op" --batch "$B" --nb "$NB" \
      --rebuild_every "$RE" --modes "$MODES" --kcap 64 --verify --seed "$SEED"
}
for pair in "${MAINT_PAIRS[@]}"; do
  set -- $pair; d=$1; mp=$2
  selected "$d" || continue
  is_big "$d" && continue
  if [ "$FULL" = 1 ] || [[ " $FULL_PAIRS " == *" $d:$mp "* ]]; then
    for op in ins del wgt vins vdel mix; do
      for B in $BATCHES; do one "$d" "$mp" "$op" "$B" 1 0; done
    done
  else
    for op in ins del wgt vins vdel; do one "$d" "$mp" "$op" 1 0 0; done
    for B in $BATCHES; do one "$d" "$mp" mix "$B" 0 0; done
  fi
done
for pair in "${MAINT_PAIRS[@]}"; do
  set -- $pair
  selected "$1" || continue
  if is_big "$1"; then
    for B in $BATCHES; do one "$1" "$2" mix "$B" 0 1; done
  fi
done
