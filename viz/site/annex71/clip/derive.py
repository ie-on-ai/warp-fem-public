"""Derive the data the floor-day clip reads, from the simulation session's git-ignored export (no data in this file).

Inputs (git-ignored, adapted from IEA EBC Annex 71 data, CC BY-SA 4.0):
  results/11/private/site-fig/floor-day.npz   mesh, layers, the model's slab temperature per node at each 10-min interval
                                              end (manifold section 0, turning section 31), water per cell, scalars
  results/11/private/site-fig/floor-day.json  geometry, stamps, field descriptions
Output: one JSON for scene.js, written only to a git-ignored path (the script checks with git check-ignore).

What goes in (nothing is smoothed or resampled; the scene interpolates linearly inside each triangle, as P1 elements do):
  nodes (m, rounded to 1e-6), tris, layer per triangle; geometry from floor-day.json;
  field_manifold / field_turning: T_manifold / T_turning in centi-degrees C (integers, rounded to 0.01 K);
  pipes: manifold = Tw_C1[:, 0] (pipe a, supply entering) and Tw_C1[:, 63] (pipe b, return leaving);
         turning = Tw_C1[:, 31] and Tw_C1[:, 32]; degrees C rounded to 0.001;
  per stamp, as stored: supply_measured_C, C1_flow_lph, setpoint_living_C, C1_return_model_C (rounded to 0.001),
         C1_return_measured_C; clock label hh:mm of the interval end (00:10 .. 24:00);
  colour limits: floor and ceil of the min and max over both fields and the four drawn pipe cells (the return
         markers must fall inside; checked).

Usage: unset VIRTUAL_ENV; .venv/bin/python -I viz/site/annex71/clip/derive.py NPZ EXPORT_JSON OUT_JSON
"""
import hashlib
import json
import math
import os
import subprocess
import sys

import numpy as np

NPZ, EXP, OUT = sys.argv[1], sys.argv[2], sys.argv[3]

# Refuse to write anywhere git tracks or could track: the output holds measured inputs (CC BY-SA 4.0).
repo = subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(OUT)), "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
if repo:
    ign = subprocess.run(["git", "-C", repo, "check-ignore", "-q", os.path.abspath(OUT)])
    if ign.returncode != 0:
        sys.exit(f"refusing to write {OUT}: not git-ignored")

sha = {p: hashlib.sha256(open(p, "rb").read()).hexdigest() for p in (NPZ, EXP)}
d = np.load(NPZ)
e = json.load(open(EXP))
g = e["geometry"]

nodes, tris, layer = d["nodes"], d["tris"], d["layer"]
Tm, Tt, Tw = d["T_manifold"], d["T_turning"], d["Tw_C1"]
stamps = d["stamps"]
n_st = len(stamps)
assert n_st == 144 and Tm.shape == (144, len(nodes)) and Tt.shape == Tm.shape and Tw.shape == (144, 64)
assert len(e["interval_end"]) == n_st and e["interval_end"][0].endswith("00:10")

day0 = int(stamps[0]) - 10                         # minutes after the export's epoch at 00:00 of the day
mins = [int(s) - day0 for s in stamps]             # 10 .. 1440
assert mins[0] == 10 and mins[-1] == 1440 and all(b - a == 10 for a, b in zip(mins, mins[1:]))
clock = [f"{m // 60:02d}:{m % 60:02d}" for m in mins]   # 24:00 at the last interval end

pipe_cells = {"manifold": [0, 63], "turning": [31, 32]}
drawn = np.concatenate([Tm.ravel(), Tt.ravel(), Tw[:, [0, 63, 31, 32]].ravel()])
lo, hi = math.floor(drawn.min()), math.ceil(drawn.max())
sc = {k: d[k] for k in ("supply_measured_C", "C1_flow_lph", "setpoint_living_C", "C1_return_model_C", "C1_return_measured_C")}
for k in ("C1_return_model_C", "C1_return_measured_C"):
    assert lo <= sc[k].min() and sc[k].max() <= hi, k

out = dict(
    licence="adapted from IEA EBC Annex 71 data (Kersken and Strachan 2020, doi:10.24406/fordatis/76.2), CC BY-SA 4.0",
    day=e["day"], note=e["note"], check=e["check"],
    sources={os.path.basename(p): h for p, h in sha.items()},
    geometry=dict(pitch=g["pitch_p"], pipe_d=g["pipe_outer_diameter"], pipe_z=g["pipe_axis_z"],
                  pipe_centres=g["pipe_centres"], layer_tops=g["layer_tops_z"], layer_names=g["layer_names"]),
    colour_limits=[lo, hi],
    data_range=dict(fields=[float(min(Tm.min(), Tt.min())), float(max(Tm.max(), Tt.max()))],
                    pipes=[float(Tw[:, [0, 63, 31, 32]].min()), float(Tw[:, [0, 63, 31, 32]].max())]),
    clock=clock,
    nodes=[round(float(v), 6) for v in nodes.ravel()],
    tris=[int(v) for v in tris.ravel()],
    layer=[int(v) for v in layer],
    field_manifold=np.rint(Tm * 100).astype(int).tolist(),
    field_turning=np.rint(Tt * 100).astype(int).tolist(),
    pipes={k: [[round(float(Tw[i, c]), 3) for c in cells] for i in range(n_st)] for k, cells in pipe_cells.items()},
    supply_measured_C=[float(v) for v in sc["supply_measured_C"]],
    C1_flow_lph=[float(v) for v in sc["C1_flow_lph"]],
    setpoint_living_C=[float(v) for v in sc["setpoint_living_C"]],
    C1_return_model_C=[round(float(v), 3) for v in sc["C1_return_model_C"]],
    C1_return_measured_C=[float(v) for v in sc["C1_return_measured_C"]],
)
json.dump(out, open(OUT, "w"), separators=(",", ":"))
print(f"wrote {OUT} ({os.path.getsize(OUT)} bytes); colour limits {lo}..{hi}; fields {out['data_range']['fields']}, "
      f"pipes {out['data_range']['pipes']}; setpoint switches at "
      f"{[clock[i] for i in range(1, n_st) if sc['setpoint_living_C'][i] != sc['setpoint_living_C'][i - 1]]}")
