#!/usr/bin/env bash
# Query efficiency (HSCI, HSCCI, HSCQ, HSCAQ, Basic) and effectiveness.
# On the large datasets (BIG), fewer queries are timed: their answers have up
# to hundreds of thousands of members, and the HSCCI search has no time budget.
. "$(dirname "$0")/env.sh"
NQ_ONLINE=${NQ_ONLINE:-10}; BUDGET=${BUDGET:-10}; SEED=${SEED:-7}
for d in $DATASETS; do
  NQ=100; NQE=200; KS=4,8,16,32,64
  if is_big "$d"; then NQ=${NQ_BIG:-10}; NQE=${NQE_BIG:-50}; KS=${KS_BIG:-8,32}; fi
  run query  "$d" query  --mp "${MP_QUERY[$d]}" --ks "$KS" --nq "$NQ" \
      --nq_online "$NQ_ONLINE" --nq_basic 1 --budget "$BUDGET" --kcap 64 --seed "$SEED"
  if [ "${SKIP_EFFECT:-0}" != 1 ]; then
    run effect "$d" effect --mp "${MP_QUERY[$d]}" --ks 4,8,16,32 --nq "$NQE" --r 1,10,100 --kcap 64 --seed "$SEED"
  fi
done
