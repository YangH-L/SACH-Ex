#!/usr/bin/env bash
# Runs every experiment of the paper. Results: $OUT/*.csv, progress: $OUT/run.log.
DIR="$(dirname "$0")"
bash "$DIR/run_census.sh"
bash "$DIR/run_static.sh"
bash "$DIR/run_build64.sh"
bash "$DIR/run_query.sh"
bash "$DIR/run_maint.sh"
bash "$DIR/run_ablation.sh"
bash "$DIR/run_dist.sh"
bash "$DIR/run_scale.sh"
bash "$DIR/run_extra.sh"
