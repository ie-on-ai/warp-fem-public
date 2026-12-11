"""Export model P (h = 12.5 mm run, viz/hu-field-P-h12.5.npz) for the Blender renderer: the quarter's
vertex grid mirrored to the full 600 x 700 mm panel, the displacement of the glass bottom and top at
every solved stage, the Cu-region mask of the cells, and per-stage labels and values.
Output: viz/hu-render.npz
Usage: python scripts/hu_export_render.py [FIELD.npz] [RUN.json]
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu

FIELD = sys.argv[1] if len(sys.argv) > 1 else str(_REPO / "viz/hu-field-P-h12.5.npz")
RUN = sys.argv[2] if len(sys.argv) > 2 else str(_REPO / "results/04/runs/P-h12.5.json")
OUT = str(_REPO / "viz/hu-render.npz")

d = np.load(FIELD)
run = json.load(open(RUN))
xs, ys, nodes = d["xs"], d["ys"], d["nodes"]
names = [str(s) for s in d["stage_names"]]
key = lambda x, y, z: (int(round(x * 1e6)), int(round(y * 1e6)), int(round(z * 1e7)))
idx = {key(*p): i for i, p in enumerate(nodes)}
zt = hu.SLABS[0][1]
X = np.concatenate([-xs[::-1], xs[1:]])
Y = np.concatenate([-ys[::-1], ys[1:]])


def grid(u, z):
    q = np.array([[u[idx[key(x, y, z)]] for y in ys] for x in xs])        # [nx+1, ny+1, 3], quarter
    full = np.zeros((len(X), len(Y), 3))
    nxq, nyq = len(xs), len(ys)
    for sx in (-1, 1):
        for sy in (-1, 1):
            a = q[::-1] if sx < 0 else q
            a = a[:, ::-1] if sy < 0 else a
            a = a * np.array([sx, sy, 1.0])
            xi = slice(0, nxq) if sx < 0 else slice(nxq - 1, None)
            yi = slice(0, nyq) if sy < 0 else slice(nyq - 1, None)
            full[xi, yi] = a
    return full


bot = np.stack([grid(d[f"u_{n}"], 0.0) for n in names])
top = np.stack([grid(d[f"u_{n}"], zt) for n in names])
cx, cy = 0.5 * (X[1:] + X[:-1]), 0.5 * (Y[1:] + Y[:-1])
cu = np.zeros((len(cx), len(cy)), bool)
for (x0, x1), (y0, y1) in hu.REGIONS:
    for sx in (-1, 1):
        for sy in (-1, 1):
            a0, a1 = sorted((sx * x0, sx * x1)); b0, b1 = sorted((sy * y0, sy * y1))
            cu |= ((cx > a0) & (cx < a1))[:, None] & ((cy > b0) & (cy < b1))[None, :]
T = {None: 25.0, "T_wal": 360.0, "T_rel": 230.0, "T_diel": 230.0}
sc = hu.scenario_process("P")
stages = []
for i, st in enumerate(sc.stages):
    step = next((k for k, v in sc.steps.items() if v == st["name"]), None)
    r = run["stages"][st["name"]]
    stages.append(dict(name=st["name"], T=T[st["T"]], step=step, D=r["D"], L=r["L"], S=r["S"], maxabs=r["maxabs"],
                       w_over_h=r["maxabs"] / 1e3 / hu.T_TOTAL,
                       measured_D=hu.MEAS["D"][step - 1] if step else None,
                       paper_avg_D=hu.PAPER_SIM["avgref"]["D"][step - 1] if step else None))
np.savez(OUT, X=X, Y=Y, bot=bot, top=top, cu=cu, stages=json.dumps(stages), t_glass=zt)
print(OUT, bot.shape, json.dumps([(s["name"], round(s["D"], 1)) for s in stages]))
