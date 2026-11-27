#!/usr/bin/env bash
# Meta-path census: every symmetric meta-path with a half path of <= 2 hops.
. "$(dirname "$0")/env.sh"
for d in $DATASETS; do run census "$d" census --hmax 2; done
