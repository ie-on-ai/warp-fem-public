#!/bin/bash
# usage: scripts/twin13_run.sh ID EST_GB COMMAND...  (from warp-fem). Waits for >=45 % free, logs to results/13/runs/queue.log
cd "$(dirname "$0")/.." || exit 99
unset VIRTUAL_ENV
ID="$1"; EST="$2"; shift 2
Q=results/13/runs/queue.log
free() { memory_pressure | tail -1 | grep -o '[0-9]*%' | tr -d '%'; }
while [ "$(free)" -lt 45 ]; do sleep 30; done
echo "$(date +%T) start $ID free=$(free)% :: est=${EST}GB $*" >> "$Q"
/usr/bin/time -l "$@" > "results/13/runs/$ID.log" 2> "results/13/runs/$ID.time"
RC=$?
RSS=$(grep 'maximum resident' "results/13/runs/$ID.time" | awk '{printf "%.2f", $1/1073741824}')
RES=$(grep -v '^\s*$' "results/13/runs/$ID.log" | tail -1 | cut -c1-170)
echo "$(date +%T) done $ID rc=$RC rss=$RSS :: $RES" >> "$Q"
exit $RC
