#!/bin/bash
# Campaign 11B amendment A1 post-hash queue (run from warp-fem/ after results/11B/amendment-A1.sha256 is written). Serial, 4 threads.
# Selected spacings 100 and 250 mm (protocol B, results/11B/runs/select3d.json). Logged by floor_runlog.sh into results/11B/queue.log.
set -u -o pipefail
unset VIRTUAL_ENV
export FLOOR_QUEUE_LOG=results/11B/queue.log
R=results/11B/runs/bend
run() { id=$1; shift; scripts/floor_runlog.sh "$id" 4 results/11B/runs -- "$@" || { echo "FAILED $id"; exit 1; }; }
mkdir -p $R
args=""
for p in 100 250; do
  files=""
  for hp in 6 4 2.6667; do
    run bend-drop-$p-$hp scripts/kfloor_bend_run.py case $p $hp 1 drop $R/bend-$p-drop-$hp.json || exit 1
    files="$files,$R/bend-$p-drop-$hp.json"
  done
  run bend-uni-$p scripts/kfloor_bend_run.py case $p 2.6667 1 uniform $R/bend-$p-uniform-2.6667.json || exit 1
  run straight-uni-$p scripts/kfloor_bend_run.py case $p 2.6667 0 uniform $R/straight-$p-uniform-2.6667.json || exit 1
  run straight-drop-$p scripts/kfloor_bend_run.py case $p 2.6667 0 drop $R/straight-$p-drop-2.6667.json || exit 1
  args="$args $p:${files#,}"
done
run bend-judge scripts/kfloor_bend_run.py judge $R/judge-bend.json $args
