#!/bin/bash
# Campaign 11 run wrapper: logs start/done in results/11/queue.log, measures with /usr/bin/time -l.
# usage: scripts/floor_runlog.sh <id> <threads> <outdir> -- <script and args...>   (run from warp-fem/)
# The script is started as `.venv/bin/python scripts/floor_<name>.py ...` so the memory guard pattern matches it.
set -u
QLOG=${FLOOR_QUEUE_LOG:-results/11/queue.log}   # FLOOR_QUEUE_LOG: rehearsal only
id=$1; thr=$2; outdir=$3; shift 4
mkdir -p "$outdir"
unset VIRTUAL_ENV
export OMP_NUM_THREADS=$thr OPENBLAS_NUM_THREADS=$thr VECLIB_MAXIMUM_THREADS=$thr
while true; do
  free=$(memory_pressure | tail -1 | grep -o '[0-9]*%' | tr -d '%')
  [ "${free:-0}" -ge 45 ] && break
  sleep 30
done
echo "$(date +%H:%M:%S) start $id free=${free}% :: $*" >> "$QLOG"
/usr/bin/time -l -o "$outdir/$id.time" .venv/bin/python "$@" > "$outdir/$id.log" 2>&1
rc=$?
rss=$(grep "maximum resident set size" "$outdir/$id.time" | awk '{print $1}')
pf=$(grep "peak memory footprint" "$outdir/$id.time" | awk '{print $1}')
big=$(python3 -c "print(round(max($rss,$pf)/1e9,2))")
res=$(tail -1 "$outdir/$id.log" | cut -c1-200)
echo "$(date +%H:%M:%S) done $id rc=$rc rss=${big}GB :: rss=$(python3 -c "print(round($rss/1e9,2))") footprint=$(python3 -c "print(round($pf/1e9,2))") $res" >> "$QLOG"
exit $rc
