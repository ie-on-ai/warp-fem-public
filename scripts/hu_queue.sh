#!/bin/bash
# One solve at a time (the author, after three crashes from parallel runs). Each line runs only if its
# JSON is missing; peak memory from /usr/bin/time -l goes next to each log. Runs detached from the Claude session.
cd "$(dirname "$0")/.."
unset VIRTUAL_ENV
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 VECLIB_MAXIMUM_THREADS=8
R=results/04/runs
one() {  # one <name> <args...>
  local name=$1 scn=$2 h=$3; shift 3
  if [ -s $R/$name.json ]; then echo "$(date +%T) skip $name (done)"; return; fi
  echo "$(date +%T) start $name"
  /usr/bin/time -l .venv/bin/python scripts/hu_run.py forward $scn $h $R/$name.json "$@" > $R/$name.log 2> $R/$name.time
  echo "$(date +%T) end $name rc=$? $(grep 'maximum resident' $R/$name.time)"
}
one P-h12.5 P 12.5 save=viz/hu-field-P-h12.5.npz
one paper-actual-h12.5 paper-actual 12.5
one paper-eqref-h12.5 paper-eqref 12.5
one paper-avgref-h12.5 paper-avgref 12.5
one P-h12.5-dielcte0 P 12.5 diel_cte=0
echo "$(date +%T) queue done"
