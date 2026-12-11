#!/bin/bash
# Usage: scripts/chen_nls_exec.sh SCRIPT TAG args...   (run from the repository root)
# Logs "HH:MM:SS start <id> free=<n>% :: <args>" and "HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>" in results/08/runs/queue.log
unset VIRTUAL_ENV
cd "$(dirname "$0")/.." || exit 1
SCRIPT=$1; TAG=$2; shift 2
D=results/08/runs
mkdir -p $D
FREE=$(memory_pressure | tail -1 | grep -o '[0-9]*%' | tr -d '%')
echo "$(date +%T) start $TAG free=${FREE}% :: $SCRIPT $*" >> $D/queue.log
/usr/bin/time -l .venv/bin/python scripts/$SCRIPT $TAG "$@" > $D/$TAG.log 2> $D/$TAG.time
RC=$?
RSS=$(grep "maximum resident" $D/$TAG.time | awk '{printf "%.2f", $1/1e9}')
RES=$(tail -1 $D/$TAG.log | cut -c1-300)
echo "$(date +%T) done $TAG rc=$RC rss=${RSS} :: $RES" >> $D/queue.log
