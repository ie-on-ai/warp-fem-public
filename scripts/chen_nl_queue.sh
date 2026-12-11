#!/bin/zsh
# Serial queue for the 07 nonlinear runs (one solve at a time; >= 45 % free memory before each start;
# 6 threads; /usr/bin/time -l per run). Usage: scripts/chen_nl_queue.sh QUEUEFILE (lines: TAG key=value ...)
cd "$(dirname "$0")/.." || exit 1
unset VIRTUAL_ENV
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 VECLIB_MAXIMUM_THREADS=6
LOG=results/07/runs/queue.log
mkdir -p results/07/runs
while read -r line; do
  [[ -z "$line" || "$line" == \#* ]] && continue
  tag=${line%% *}; args=${line#* }; [[ "$tag" == "$line" ]] && args=""
  if [[ -f results/07/runs/$tag.json ]]; then echo "$(date +%T) skip $tag" >> $LOG; continue; fi
  while true; do
    free=$(memory_pressure | tail -1 | grep -oE '[0-9]+%' | tr -d '%')
    [[ -n "$free" && $free -ge 45 ]] && break
    echo "$(date +%T) wait free=$free% before $tag" >> $LOG; sleep 30
  done
  echo "$(date +%T) start $tag free=$free% :: $args" >> $LOG
  /usr/bin/time -l .venv/bin/python scripts/chen_nl_run.py $tag ${=args} < /dev/null > results/07/runs/$tag.log 2> results/07/runs/$tag.time
  rc=$?
  rss=$(grep "maximum resident" results/07/runs/$tag.time | awk '{printf "%.2f", $1/1e9}')
  echo "$(date +%T) done $tag rc=$rc rss=${rss}GB :: $(tail -1 results/07/runs/$tag.log)" >> $LOG
done < "$1"
echo "$(date +%T) queue $1 finished" >> $LOG
