#!/bin/bash
# Campaign 12: run the ids of a file (one per line) with 3 workers until the deadline (seconds from now) passes.
# usage: scripts/joint12_queue.sh <seconds> <idsfile>      (from warp-fem/)
dl=$(( $(date +%s) + $1 ))
unset VIRTUAL_ENV
xargs -P 3 -I{} scripts/joint12_one.sh "$dl" {} < "$2"
