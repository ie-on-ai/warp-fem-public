#!/bin/bash
# usage: scripts/twin_sched.sh LISTFILE   lines: ID EST_GB COMMAND...  (comment lines start with #)
# Keeps at most 3 twin_run.sh workers alive and the sum of their estimated peaks <= 24 GB (estimates read from the running command lines).
cd "$(dirname "$0")/.." || exit 99
unset VIRTUAL_ENV
running() { pgrep -f 'scripts/twin_run.sh' | wc -l | tr -d ' '; }
est_sum() { ps -axo command | grep 'scripts/twin_run.sh' | grep -v grep | awk '{s+=$4} END {print s+0}'; }
while IFS= read -r line; do
  case "$line" in \#*|"") continue;; esac
  id=$(echo "$line" | awk '{print $1}'); est=$(echo "$line" | awk '{print $2}'); cmd=$(echo "$line" | cut -d' ' -f3-)
  while [ "$(running)" -ge 3 ] || [ "$(echo "$(est_sum) + $est > 24" | bc)" -eq 1 ]; do sleep 10; done
  nohup scripts/twin_run.sh "$id" "$est" $cmd > /dev/null 2>&1 &
  sleep 3
done < "$1"
wait
