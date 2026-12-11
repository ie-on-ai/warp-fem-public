#!/bin/zsh
# Parallel scheduler for the Chen et al. 2022 runs (rules from the main session, replacing
# "one solve at a time" for this queue): up to 3 workers; before each start (a) memory_pressure free >= 45 %,
# (b) sum of the estimated peaks of the running runs plus the new one <= 24 GB, (c) a run estimated above
# 8 GB runs alone (no other worker of ours active, and nothing starts while it runs). 4 threads per worker.
# Every run under /usr/bin/time -l (results/05/runs/<tag>.time); start/done lines with free memory and rss
# in results/05/runs/queue.log.
# Usage: scripts/chen_sched.sh LISTFILE ; lines: TAG EST_GB run key=value ...   |   TAG EST_GB patch H [ve]
cd "$(dirname "$0")/.." || exit 1
unset VIRTUAL_ENV
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
LOG=results/05/runs/queue.log
MAXW=3; BUDGET=24; ALONE=8
typeset -A EST
pids=()
reap() {
  local keep=() p
  for p in $pids; do
    if kill -0 $p 2>/dev/null; then keep+=($p); fi
  done
  pids=($keep)
}
used() { local s=0 p; for p in $pids; do s=$(( s + ${EST[$p]} )); done; echo $s; }
alone_running() { local p; for p in $pids; do (( ${EST[$p]} > ALONE )) && return 0; done; return 1; }
launch() {   # tag est kind args...
  local tag=$1 est=$2 kind=$3; shift 3
  (
    if [[ $kind == run ]]; then
      /usr/bin/time -l .venv/bin/python scripts/chen_run.py $tag "$@" < /dev/null > results/05/runs/$tag.log 2> results/05/runs/$tag.time
    else
      /usr/bin/time -l .venv/bin/python scripts/chen_patch_check.py results/05/$tag.json "$@" < /dev/null > results/05/$tag.log 2> results/05/runs/$tag.time
    fi
    rc=$?
    rss=$(grep "maximum resident" results/05/runs/$tag.time | awk '{printf "%.2f", $1/1e9}')
    last=$( [[ $kind == run ]] && tail -1 results/05/runs/$tag.log || tail -1 results/05/$tag.log | cut -c1-200 )
    echo "$(date +%T) done $tag rc=$rc rss=${rss}GB est=${est}GB :: $last" >> $LOG
  ) &
  local p=$!
  pids+=($p); EST[$p]=$est
}
while read -r tag est kind rest; do
  [[ -z "$tag" || "$tag" == \#* ]] && continue
  if [[ $kind == run && -f results/05/runs/$tag.json ]] || [[ $kind == patch && -f results/05/$tag.json ]]; then
    echo "$(date +%T) skip $tag (exists)" >> $LOG; continue
  fi
  while true; do
    reap
    free=$(memory_pressure | tail -1 | grep -oE '[0-9]+%' | tr -d '%')
    n=${#pids}; u=$(used)
    ok=0
    if [[ -n "$free" && $free -ge 45 ]]; then
      if (( est > ALONE )); then
        (( n == 0 )) && ok=1
      else
        (( n < MAXW && u + est <= BUDGET )) && ! alone_running && ok=1
      fi
    fi
    (( ok )) && break
    sleep 15
  done
  echo "$(date +%T) start $tag free=${free}% workers=$((n + 1)) est_sum=$((u + est))GB :: $kind $rest" >> $LOG
  launch $tag $est $kind ${=rest}
  sleep 2
done < "$1"
while (( ${#pids} > 0 )); do reap; sleep 10; done
echo "$(date +%T) sched $1 finished" >> $LOG
