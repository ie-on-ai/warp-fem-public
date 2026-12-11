#!/bin/bash
# Campaign 15 part C, phase 2 driver (after the main session's "go"): ends, random vertices, scenarios, corner jobs (hashed text and amendment A2), analysis.
# Every step is chained with && so that a failed step stops the chain. 2 workers x 1 thread (uq15c_pool.py).
set -e
cd "$(dirname "$0")/.."
unset VIRTUAL_ENV
P=.venv/bin/python; LOG=results/15C/run.log; R=results/15C/private/runs
mkdir -p $R
echo "$(date +%H:%M:%S) note phase 2 started (go received)" >> $LOG
$P scripts/uq15c_pool.py results/15C/jobs/ends.jsonl $R/ends $LOG --est-gb 0.4 && \
$P scripts/uq15c_pool.py results/15C/jobs/rv.jsonl $R/rv $LOG --est-gb 0.4 && \
$P scripts/uq15c_pool.py results/15C/jobs/scen.jsonl $R/scen $LOG --est-gb 0.4 && \
$P scripts/uq15c_analyze.py corners && $P scripts/uq15c_a2.py corners && \
$P scripts/uq15c_pool.py results/15C/jobs/corners.jsonl $R/corners $LOG --est-gb 0.4 && \
{ [ ! -s results/15C/jobs/corners-a2.jsonl ] || $P scripts/uq15c_pool.py results/15C/jobs/corners-a2.jsonl $R/corners-a2 $LOG --est-gb 0.4; } && \
$P scripts/uq15c_analyze.py report && $P scripts/uq15c_a2.py report
echo "$(date +%H:%M:%S) note phase 2 finished: report and A2 report written" >> $LOG
