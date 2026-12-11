#!/bin/zsh
# Campaign 15A, phase 2 (after the main session's "go"): every propagation run, one pool at a time (15A share: 3 workers x 4 threads,
# 16 GB in flight, 8 GB per solve). Estimates: 3-D VE-P n = 12 2.5 to 3.1 GB (ladder peaks; 05 measured 2.1 GB), 07's plate
# about 3.5 GB; three workers = 9.9 GB / 13.5 GB. Stage 1 ends + nominal, 2 random vertices, 3 corners, 4 nonlinear plate at the
# extreme corners of steps 2 and 3, 5 analysis. A failed job stops the chain (the pool exits non-zero).
cd "$(dirname "$0")/.." && unset VIRTUAL_ENV || exit 1
R=results/15A
L=$R/run.log
PY=.venv/bin/python
mkdir -p $R/runs $R/jobs
$PY scripts/uq15a_plan.py ends && $PY scripts/uq15a_plan.py rv \
&& $PY scripts/uq15a_pool.py $R/jobs/ends.jsonl $R/runs/ends $L --est-gb 3.3 \
&& $PY scripts/uq15a_pool.py $R/jobs/rv.jsonl $R/runs/rv $L --est-gb 3.3 \
&& $PY scripts/uq15a_analyze.py corners \
&& $PY scripts/uq15a_pool.py $R/jobs/corners.jsonl $R/runs/corners $L --est-gb 3.3 \
&& $PY scripts/uq15a_analyze.py nlcorners \
&& $PY scripts/uq15a_pool.py $R/jobs/nl.jsonl $R/runs/nl $L --est-gb 4.5 \
&& $PY scripts/uq15a_analyze.py report \
&& echo "$(date +%H:%M:%S) phase2 complete" >> $L
