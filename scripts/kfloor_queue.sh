#!/bin/bash
# Campaign 11B post-hash queue (run from warp-fem/ after results/11B/protocol.sha256 is written). Serial, one worker, 4 threads.
# usage: scripts/kfloor_queue.sh [stage]    stage: 2d (default; primary, oat, alt, joint, select) | 3d (3-D solves and judge)
# Every start and done is logged by floor_runlog.sh into results/11B/queue.log.
set -u -o pipefail
unset VIRTUAL_ENV
export FLOOR_QUEUE_LOG=results/11B/queue.log
R=results/11B/runs
stage=${1:-2d}
run() { id=$1; shift; scripts/floor_runlog.sh "$id" 4 "$R" -- "$@" || { echo "FAILED $id"; exit 1; }; }
if [ "$stage" = 2d ]; then
  run rank-primary scripts/kfloor_rank.py primary $R/rank-primary.json &&
  run rank-oat scripts/kfloor_rank.py oat $R/rank-oat.json &&
  run rank-alt scripts/kfloor_rank.py alt $R/rank-alt.json &&
  run rank-joint scripts/kfloor_rank.py joint $R/rank-joint.json &&
  run select3d scripts/kfloor_run3d.py select $R/rank-primary.json $R/select3d.json
fi
if [ "$stage" = 3d ]; then
  sel=$(python3 -c "import json;print(' '.join(json.load(open('$R/select3d.json'))['selected']))")
  args=""
  for k in $sel; do
    files=""
    for h in 7.5 5 3.3333; do
      run solve3d-$k-$h scripts/kfloor_run3d.py solve $k $h $R/solve3d-$k-$h.json || exit 1
      files="$files,$R/solve3d-$k-$h.json"
    done
    args="$args $k:${files#,}"
  done
  run judge3d scripts/kfloor_run3d.py judge $R/judge3d.json $args &&
  for k in 100 150 200 250; do
    case " $sel " in *" $k "*) ;; *) run extra3d-$k scripts/kfloor_run3d.py solve $k 3.3333 $R/extra3d-$k.json ;; esac
  done
fi
