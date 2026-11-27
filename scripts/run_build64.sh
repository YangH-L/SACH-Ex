#!/usr/bin/env bash
# Index construction with K = 64 (the setting of every query and maintenance
# experiment), without the recursive-peeling baseline: sizes and times of
# HSCI and HSCCI for Table 5. plots.py prefers build64.csv over the K = 64
# rows of build.csv when both exist.
. "$(dirname "$0")/env.sh"
SEED=${SEED:-7}
for d in $DATASETS; do
  run build64 "$d" build --mp "${MP_STATIC[$d]}" --kcap 64 --seed "$SEED"
done
