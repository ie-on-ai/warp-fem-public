#!/bin/bash
# One solve at a time: each job waits for >= 45 % free memory, runs under /usr/bin/time -l, writes
# results/06/<name>.{json,log,time}. Usage: scripts/hu_nl_queue.sh "name|args" ...
cd "$(dirname "$0")/.." || exit 1
unset VIRTUAL_ENV
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 VECLIB_MAXIMUM_THREADS=6
Q=results/06/queue.log
for job in "$@"; do
  name=${job%%|*}; args=${job#*|}
  # one solve at a time: also wait for any plate run started outside this queue
  while [ "$(pgrep -f "^\.venv/bin/python scripts/hu_nl_" | wc -l)" -ge 1 ]; do sleep 10; done
  while true; do
    free=$(memory_pressure | tail -1 | grep -o '[0-9]*%' | tr -d '%')
    [ "${free:-0}" -ge 45 ] && break
    echo "$(date '+%F %T') $name waiting, free ${free}%" >> $Q; sleep 30
  done
  echo "$(date '+%F %T') start $name ($args) free ${free}%" >> $Q
  /usr/bin/time -l .venv/bin/python scripts/hu_nl_run.py path results/06/$name.json $args > results/06/$name.log 2> results/06/$name.time
  rc=$?
  echo "$(date '+%F %T') end $name rc=$rc $(grep -E 'real' results/06/$name.time | xargs) peakRSS=$(grep 'maximum resident' results/06/$name.time | awk '{printf "%.2f GB", $1/1e9}')" >> $Q
done
echo "$(date '+%F %T') queue done" >> $Q
