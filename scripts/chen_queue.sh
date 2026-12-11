#!/bin/zsh
# Sequential queue for the Chen et al. 2022 runs (one solve at a time; memory rules of the brief):
# before each run, wait until system-wide free memory is >= 45 % (poll every 30 s); every run under
# /usr/bin/time -l (peak RSS in results/05/runs/<tag>.time). Usage: scripts/chen_queue.sh QUEUEFILE
# QUEUEFILE lines: TAG key=value ...   ('#' comments). Runs whose results/05/runs/TAG.json exists are skipped.
cd "$(dirname "$0")/.." || exit 1
unset VIRTUAL_ENV
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 VECLIB_MAXIMUM_THREADS=6
LOG=results/05/runs/queue.log
mkdir -p results/05/runs
while read -r line; do
  [[ -z "$line" || "$line" == \#* ]] && continue
  tag=${line%% *}
  args=${line#* }
  [[ "$tag" == "$line" ]] && args=""
  if [[ -f results/05/runs/$tag.json ]]; then echo "$(date +%T) skip $tag" >> $LOG; continue; fi
  while true; do
    free=$(memory_pressure | tail -1 | grep -oE '[0-9]+%' | tr -d '%')
    [[ -n "$free" && $free -ge 45 ]] && break
    echo "$(date +%T) wait free=$free% before $tag" >> $LOG
    sleep 30
  done
  echo "$(date +%T) start $tag free=$free% :: $args" >> $LOG
  /usr/bin/time -l .venv/bin/python scripts/chen_run.py $tag ${=args} < /dev/null > results/05/runs/$tag.log 2> results/05/runs/$tag.time
  rc=$?
  rss=$(grep "maximum resident" results/05/runs/$tag.time | awk '{printf "%.2f", $1/1e9}')
  echo "$(date +%T) done $tag rc=$rc rss=${rss}GB :: $(tail -1 results/05/runs/$tag.log)" >> $LOG
done < "$1"
echo "$(date +%T) queue $1 finished" >> $LOG
