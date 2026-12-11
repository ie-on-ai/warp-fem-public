#!/bin/bash
# Campaign 12: start one run unless its result exists or the batch deadline (epoch seconds) has passed.
# usage: scripts/joint12_one.sh <deadline_epoch> <id>      (from warp-fem/; 4 threads, logs under results/12/runs/)
dl=$1; id=$2
[ "$(date +%s)" -ge "$dl" ] && exit 0
[ -f "results/12/runs/pred-$id.json" ] && exit 0
exec scripts/joint12_runlog.sh "run-$id" 4 results/12/runs/logs -- scripts/joint12_run.py run "$id"
