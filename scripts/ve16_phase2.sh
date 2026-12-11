#!/bin/zsh
# Campaign 16, phase 2 (after the main session's "go"): every VE run, one pool at a time (3 workers x 4 threads; 24 GB in flight; 8 GB per solve).
# Measured in the ladder: elastic-limit run of the three vehicles at N = 12 peaked at 3.98 GB; the viscoelastic state arrays add about 0.1 to 0.3 GB: estimate 5.5 GB
# per worker (three workers 16.5 GB). Stages: 1 main (11 settings x 3 vehicles, N = 12), 2 studies (time step, N = 8), 3 N = 16 only if its extrapolated peak
# is <= 8 GB, 4 analysis. A failed job stops the chain (the pool exits non-zero).
cd "$(dirname "$0")/.." && unset VIRTUAL_ENV || exit 1
R=results/16
L=$R/run.log
PY=.venv/bin/python
mkdir -p $R/runs $R/jobs
$PY scripts/ve16_plan.py main && $PY scripts/ve16_plan.py studies \
&& $PY scripts/ve16_pool.py $R/jobs/main.jsonl $R/runs/main $L --est-gb 5.5 \
&& $PY scripts/ve16_pool.py $R/jobs/studies.jsonl $R/runs/studies $L --est-gb 5.5 \
&& $PY scripts/ve16_plan.py mesh16 \
&& $PY scripts/ve16_pool.py $R/jobs/mesh16.jsonl $R/runs/mesh16 $L --est-gb 8.0 --workers 1 \
&& $PY scripts/ve16_analyze.py report \
&& echo "$(date +%H:%M:%S) phase2 complete" >> $L
