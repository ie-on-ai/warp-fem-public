#!/bin/bash
# Second queue, strictly after the first (one process at a time): gradients, solver diagnostic, Blender.
cd "$(dirname "$0")/.."
unset VIRTUAL_ENV
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 VECLIB_MAXIMUM_THREADS=8
until grep -q "queue done" results/04/runs/queue.log; do sleep 10; done
R=results/04
if [ ! -s $R/gradients-P-h25.done ]; then
  echo "$(date +%T) start gradients"
  /usr/bin/time -l .venv/bin/python scripts/hu_gradients.py $R/gradients-P-h25.json 25 > $R/gradients-P-h25.log 2> $R/gradients-P-h25.time
  echo "$(date +%T) end gradients rc=$? $(grep 'maximum resident' $R/gradients-P-h25.time)"; date > $R/gradients-P-h25.done
fi
if [ ! -s $R/solver-diag.done ]; then
  echo "$(date +%T) start solver-diag"
  /usr/bin/time -l .venv/bin/python scripts/hu_solver_diag.py $R/solver-diag.json > $R/solver-diag.log 2> $R/solver-diag.time
  echo "$(date +%T) end solver-diag rc=$? $(grep 'maximum resident' $R/solver-diag.time)"; date > $R/solver-diag.done
fi
echo "$(date +%T) start blender still"
/opt/homebrew/bin/blender -b -P scripts/render_blender_hu.py -- still viz/hu-still.png step5 > $R/blender-still.log 2>&1
echo "$(date +%T) end blender still rc=$?"
rm -rf viz/hu-frames; echo "$(date +%T) start blender frames"
/opt/homebrew/bin/blender -b -P scripts/render_blender_hu.py -- frames viz/hu-frames 12 24 > $R/blender-frames.log 2>&1
echo "$(date +%T) end blender frames rc=$? $(ls viz/hu-frames | wc -l) frames"
/opt/local/bin/ffmpeg -y -loglevel error -framerate 24 -i viz/hu-frames/f%04d.png -c:v libx264 -pix_fmt yuv420p -crf 20 viz/hu-process.mp4
echo "$(date +%T) end ffmpeg rc=$? $(ls -la viz/hu-process.mp4)"
echo "$(date +%T) queue2 done"
