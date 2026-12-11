#!/bin/bash
# Campaign 11 post-hash queue (serial). Run from warp-fem/ after results/11/protocol.sha256 exists.
# For primary and every assumed-input variant: predict on the comparison period, evaluate; then calibrate, then verdict.
set -u
cd "$(dirname "$0")/.."
W=scripts/floor_runlog.sh; O=${FLOOR_RUNS_DIR:-results/11/runs}
variants=$(.venv/bin/python -c "
import sys; sys.path.insert(0,'scripts')
import floor_compare as c; print(' '.join(c.VARIANTS))")
$W cmp-primary 4 $O -- scripts/floor_compare.py predict cmp-primary --period comp
$W ev-primary 4 $O -- scripts/floor_compare.py evaluate cmp-primary --period comp
for v in $variants; do
  $W cmp-$v 4 $O -- scripts/floor_compare.py predict cmp-$v --period comp --variant $v
  $W ev-$v 4 $O -- scripts/floor_compare.py evaluate cmp-$v --period comp
done
for v in diag-do21 diag-shift; do
  $W cmp-$v 4 $O -- scripts/floor_compare.py predict cmp-$v --period comp --variant $v
  $W ev-$v 4 $O -- scripts/floor_compare.py evaluate cmp-$v --period comp
done
$W bl 4 $O -- scripts/floor_compare.py baseline
$W cal 4 $O -- scripts/floor_calib.py
R=$(.venv/bin/python -c "import json;print(json.load(open('$O/calibration.json'))['fitted_Rtop'])")
$W cmp-cal 4 $O -- scripts/floor_compare.py predict cmp-cal --period comp --set Rtop=$R
$W ev-cal 4 $O -- scripts/floor_compare.py evaluate cmp-cal --period comp
$W verdict 4 $O -- scripts/floor_compare.py verdict
