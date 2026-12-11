"""Export the nonlinear wafer run (results/07/runs/TAG.npz, chen_nl_run.py save=1) for Blender, with the
drawing geometry of scripts/chen_export_render.py (same dies, layers and cut-away). Every vertex takes
w(x, y) of the plate (the outer face of carrier 1) from its Hermite field, minus w at the centre.
Output: viz/chen-nl-field.npz. Usage: python scripts/chen_nl_export_render.py TAG
"""
import json
import math
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_export_render as ex
import chen_nl_plate as nl

RUNS = _REPO / "results/07/runs"
OUT = _REPO / "viz/chen-nl-field.npz"
STAGES = ["s0", "pi_hot", "step1", "mould_hot", "step2", "step3"]


def main():
    tag = sys.argv[1]
    run = json.load(open(RUNS / f"{tag}.json"))
    F = np.load(RUNS / f"{tag}.npz")
    w = nl.Wafer(h=float(F["h"]), ngauss=int(F["ngauss"]))
    zf = 0.775 + 0.019
    verts, quads, region, zg_after, zc, z_m, z_g = ex.geometry(zf)
    e_idx, N = w.point_basis(np.clip(verts[:, :2], -w.R, w.R))
    c_idx, Nc = w.point_basis(np.zeros((1, 2)))
    disp = {"s0": np.zeros(len(verts))}
    for s in STAGES[1:]:
        q = F[f"q_{s}"]
        disp[s] = w.w_at(q, e_idx, N) - w.w_at(q, c_idx, Nc)[0]
    rec = run["records"]
    st = [dict(name="s0", T=25.0, W=0.0)] + [dict(name=s, T=rec[s]["T"], W=rec[s]["W"], K_ratio=rec[s]["K_ratio"]) for s in STAGES[1:]]
    np.savez(OUT, pos=verts, zg=zg_after, quads=quads, region=region, stages=json.dumps(st),
             z_c=zc, z_f=zf, z_m=z_m, z_g=z_g, **{f"w_{s}": v for s, v in disp.items()})
    print(OUT, verts.shape, json.dumps(st))


if __name__ == "__main__":
    main()
