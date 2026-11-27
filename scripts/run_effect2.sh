#!/usr/bin/env bash
# Runs effect2 with automatic --labels parameter
. "$(dirname "$0")/env.sh"
OUT=${OUT:-results}
SEED=${SEED:-7}

declare -A LABEL_TYPES=(
  ["douban_movie:M-A-M"]="M"
  ["douban_movie:A-M-D-M-A"]="A"
  ["douban_book:B-A-B"]="B"
  ["amazon:I-V-I"]="I"
  ["aminer:A-P-A"]="A"
  ["aminer:A-P-A-P-A"]="A"
  ["dblp:A-P-A-P-A"]="A"
  ["lastfm:A-U-A"]="A"
  ["yelp:B-U-B"]="B"
  ["dblp_full:A-P-A"]="A"
)

run_one_effect2() {
  local d=$1 mp=$2
  local key="$d:$mp"
  local ltype="${LABEL_TYPES[$key]}"
  local label_flag=()
  if [ -n "$ltype" ]; then
    local lfile="$OUT/labels/${d}__${ltype}.labels"
    if [ ! -f "$lfile" ] && [ -f "/root/sach_results_i/labels/${d}__${ltype}.labels" ]; then
      lfile="/root/sach_results_i/labels/${d}__${ltype}.labels"
    fi
    if [ -f "$lfile" ]; then
      label_flag=(--labels "$lfile")
    fi
  fi
  local nq=200
  if is_big "$d"; then nq=50; fi
  run effect2 "$d" effect --effect2 --mp "$mp" --ks 4,8,16,32,64 --nq "$nq" \
      --r 1,10,100 --kcap 64 --seed "$SEED" "${label_flag[@]}"
}

if [ $# -ge 2 ]; then
  run_one_effect2 "$1" "$2"
else
  for key in "${!LABEL_TYPES[@]}"; do
    IFS=":" read -r d mp <<< "$key"
    run_one_effect2 "$d" "$mp"
  done
fi
