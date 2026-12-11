#!/bin/zsh
# Campaign 14, phase 2 (after the main session's "go"): every propagation run, serially by stage, one pool at a time.
# Stage 1 03 ends + random vertices, 2 03 corners, 3 04 ends + adjoints, 4 04 corners, 5 analysis.
# Per-run peak: 03 measured 3.85 GB (forward + adjoint, three vehicles) -> estimate 4.5 GB, 3 workers = 13.5 GB (<= 24 GB);
# 04 at h = 50 mm measured 2.28 GB (adjoint) -> estimate 2.5 GB, 3 workers = 7.5 GB. All below the 8 GB per-solve budget.
cd "$(dirname "$0")/.." && unset VIRTUAL_ENV || exit 1
R=results/14
L=$R/run.log
PY=.venv/bin/python
mkdir -p $R/runs $R/jobs
$PY scripts/uq14_plan.py ends03 && $PY scripts/uq14_plan.py ends04 \
&& $PY scripts/uq14_pool.py 03 $R/jobs/03-ends.jsonl $R/runs/03-ends $L --est-gb 4.5 \
&& $PY scripts/uq14_pool.py 03 $R/jobs/03-rv.jsonl $R/runs/03-rv $L --est-gb 4.5 \
&& $PY scripts/uq14_analyze.py corners03 \
&& $PY scripts/uq14_pool.py 03 $R/jobs/03-corners.jsonl $R/runs/03-corners $L --est-gb 4.5 \
&& $PY scripts/uq14_pool.py 04 $R/jobs/04-ends.jsonl $R/runs/04-ends $L --est-gb 2.5 \
&& $PY scripts/uq14_analyze.py corners04 \
&& $PY scripts/uq14_pool.py 04 $R/jobs/04-corners.jsonl $R/runs/04-corners $L --est-gb 2.5 \
&& UQ14_VARIANT=A1 $PY scripts/uq14_plan.py ends04A1 \
&& $PY scripts/uq14_pool.py 04 $R/jobs/04-A2-ends.jsonl $R/runs/04-A2-ends $L --est-gb 2.5 \
&& UQ14_VARIANT=A1 $PY scripts/uq14_analyze.py corners04 \
&& $PY scripts/uq14_pool.py 04 $R/jobs/04-A2-corners.jsonl $R/runs/04-A2-corners $L --est-gb 2.5 \
&& $PY scripts/uq14_analyze.py report03 && $PY scripts/uq14_analyze.py report04 && UQ14_VARIANT=A1 $PY scripts/uq14_analyze.py report04 \
&& echo "$(date +%H:%M:%S) phase2 complete" >> $L
