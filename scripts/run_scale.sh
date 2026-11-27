#!/usr/bin/env bash
# Scalability on synthetic bibliographic HINs (A-P-V/T schema) with the
# meta-path A-P-A, up to ~88M HIN edges (12M papers; the largest size needs
# about 10 GB of memory). A-P-A-P-A is only built on the smallest HIN
# (APAPA_MAX papers): with preferential attachment its projection grows
# quadratically with the collaboration neighbourhoods (72M projected edges
# for 250K papers). QUERY=1 also measures query times; BATCHES sets the batch
# sizes of the mixed update streams (default 10). Runs already recorded are
# skipped.
. "$(dirname "$0")/env.sh"
SIZES=${SIZES:-"250000 1000000 4000000 12000000"}
BATCHES=${BATCHES:-"10"}
SEED=${SEED:-7}
has() {  # <csv> <pattern>
  [ -f "$OUT/$1.csv" ] && grep -q "$2" "$OUT/$1.csv"
}
for np in $SIZES; do
  d=synth_$np
  [ -d "$DATA/$d" ] || { log "generate $d"; "$GEN" "$DATA/$d" "$np" 7 2>>"$OUT/scale.log"; }
  MPS="A-P-A"
  if [ "$np" -le "${APAPA_MAX:-250000}" ]; then MPS="A-P-A,A-P-A-P-A"; fi
  VFLAG=()
  if [ "$np" -le 1000000 ]; then VFLAG=(--verify); fi
  for mp in ${MPS//,/ }; do
    has scale_stats "^$d,$mp," || run scale_stats "$d" stats --mp "$mp" --seed "$SEED"
    has scale_build "^$d,$mp,.*,$SEED\$" || run scale_build "$d" build --mp "$mp" --kcap 64 --seed "$SEED"
    if [ "${QUERY:-0}" = 1 ]; then
      run scale_query "$d" query --mp "$mp" --ks 8,32 --nq 100 --nq_online 5 --budget 10 --kcap 64 --seed "$SEED"
    fi
    for B in $BATCHES; do
      case $B in 1|10) NB=5;; *) NB=2;; esac
      has scale_maint "^$d,$mp,mix,$B,[0-9]*,rebuild_c,$SEED," && continue
      run scale_maint "$d" maint --mp "$mp" --ops mix --batch "$B" --nb "$NB" --rebuild_every "$NB" \
          --modes inc,hscci,rebuild,rebuild_c --kcap 64 "${VFLAG[@]}" --seed "$SEED"
    done
  done
done
