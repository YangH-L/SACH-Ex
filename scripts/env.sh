#!/usr/bin/env bash
# Shared settings for the experiment scripts. Override with environment
# variables, e.g.  DATA=/data/hin OUT=/tmp/res bash scripts/run_all.sh
ROOT=${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
DATA=${DATA:-$ROOT/data}
OUT=${OUT:-$ROOT/results}
EXP=${EXP:-$ROOT/bin/sach_exp}
GEN=${GEN:-$ROOT/bin/gen_synth}
mkdir -p "$OUT"
log() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$OUT/run.log" >&2; }
# run <csv-name> <dataset> <command> [args...]: appends rows to $OUT/<csv>.csv
run() {
  local csv=$1 ds=$2 cmd=$3; shift 3
  while [ -f "$OUT/HOLD" ]; do sleep 10; done   # touch $OUT/HOLD to pause between runs
  if [ ! -d "$DATA/$ds" ]; then log "skip $ds (no data)"; return 0; fi
  log "$cmd $ds $*"
  "$EXP" "$DATA/$ds" "$cmd" "$@" --out "$OUT/$csv.csv" 2>>"$OUT/$csv.log" || log "FAILED: $cmd $ds $*"
}

# Meta-paths per dataset (static statistics and index construction).
declare -A MP_STATIC=(
  [douban_movie]="A-M-A,A-M-D-M-A,M-A-M,M-D-M"
  [douban_book]="B-A-B,A-B-P-B-A,B-P-B"
  [yelp]="B-U-B,U-B-U"
  [lastfm]="A-U-A,A-T-A"
  [aminer]="A-P-A,A-P-A-P-A,A-P-R-P-A"
  [dblp]="A-P-A,A-P-A-P-A,A-P-C-P-A"
  [amazon]="I-V-I,I-V-I-V-I,I-U-I"
  [imdb]="A-M-A,A-M-D-M-A,A-M-W-M-A"
  [pubmed]="G-C-G,G-S-G,G-D-G"
  [dblp_full]="A-P-A,A-P-A-P-A,V-P-A-P-V"
  [foursquare]="U-R-V-R-U,V-R-U-R-V"
)
# Meta-paths for the query / effectiveness experiments.
declare -A MP_QUERY=(
  [douban_movie]="A-M-D-M-A,M-A-M"
  [douban_book]="B-A-B,A-B-P-B-A"
  [yelp]="B-U-B"
  [lastfm]="A-U-A"
  [aminer]="A-P-A,A-P-A-P-A"
  [dblp]="A-P-A-P-A"
  [amazon]="I-V-I"
  [imdb]="A-M-D-M-A,A-M-W-M-A"
  [pubmed]="G-C-G,G-D-G"
  [dblp_full]="A-P-A,A-P-A-P-A"
  [foursquare]="U-R-V-R-U"
)
# (dataset meta-path) pairs for the maintenance experiments.
MAINT_PAIRS=(
  "douban_movie A-M-D-M-A" "douban_movie M-A-M" "aminer A-P-A" "aminer A-P-A-P-A"
  "lastfm A-U-A" "imdb A-M-D-M-A" "pubmed G-C-G" "douban_book A-B-P-B-A" "yelp B-U-B"
  "dblp_full A-P-A" "foursquare U-R-V-R-U"
)
DATASETS="douban_movie douban_book yelp lastfm aminer dblp amazon imdb pubmed dblp_full foursquare"
# Large datasets: indexes are built for k <= 64 only (the full sigma profile
# of every k up to the degeneracy is not needed by any query of the paper).
BIG="dblp_full foursquare"
is_big() { case " $BIG " in *" $1 "*) return 0;; esac; return 1; }
