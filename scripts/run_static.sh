#!/usr/bin/env bash
# Dataset statistics, index construction (with the conference-style
# recursive-peeling baseline) and index sizes.
. "$(dirname "$0")/env.sh"
PEEL=${PEEL_BUDGET:-300}; SEED=${SEED:-7}
for d in $DATASETS; do
  if [ "${SKIP_STATS:-0}" != 1 ]; then
    run stats "$d" stats --mp "${MP_STATIC[$d]}" --seed "$SEED"
  fi
  if is_big "$d"; then
    run build "$d" build --mp "${MP_STATIC[$d]}" --kcap 64 --peel --peel_budget "$PEEL" --seed "$SEED"
  else
    run build "$d" build --mp "${MP_STATIC[$d]}" --peel --peel_budget "$PEEL" --seed "$SEED"
    run build "$d" build --mp "${MP_STATIC[$d]}" --kcap 64 --seed "$SEED"
  fi
done
