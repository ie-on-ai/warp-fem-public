"""Export a wafer run of the Chen et al. 2022 model for Blender (scripts/render_blender_chen.py).

Reads results/05/runs/<tag>-fields.npz (chen_run.py keep=1) and builds the full wafer geometry for drawing:
carrier 1, the film layer (SiO2 / RDL / PI), the bump-underfill layer and the die of every die position
(Fig. 1b, Table 1, Fig. 7 map: 98 packages per quarter), and the mould, with a cut-away: the mould is left
out over one quadrant (x > 0, y < 0) so the dies and the film layer show. The deflection of every vertex is
w(x, y) of the outer face of carrier 1 in the solved quarter model (mirrored by symmetry), linearly
interpolated; in-plane displacements are not drawn. The dies are homogenised in the solved model; here they
are drawn at their layout positions on that solution (a drawing aid).
Output: viz/chen-field.npz
Usage: python scripts/chen_export_render.py TAG
"""
import json
import math
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy.interpolate import LinearNDInterpolator

import chen_fowlp as cf

RUNS = _REPO / "results/05/runs"
OUT = _REPO / "viz/chen-field.npz"
STAGES = ["s0", "pi_hot", "step1", "mould_hot", "step2", "step3"]


def geometry(zf):
    """Full-wafer drawing geometry (carrier, films, dies with bump/underfill, mould with the front quadrant
    left out); zf = top of the films (mm)."""
    zc = cf.T_C1
    p = cf.Params()
    hb, td = cf.die_layers(p)
    z_m, z_g = zf + p.mould_h, zf + p.grind_h

    verts, quads, region = [], [], []
    zg_after = []                     # z after grinding (vertices of the mould top and the die tops move)

    def add_box(x0, x1, y0, y1, z0, z1, reg, grind=False):
        # ground die tops are drawn 10 um proud of the ground mould face (avoids z-fighting; a drawing aid)
        b = len(verts)
        for z in (z0, z1):
            for (x, y) in ((x0, y0), (x1, y0), (x1, y1), (x0, y1)):
                verts.append((x, y, z)); zg_after.append((min(z, z_g) + (0.010 if z > z_g else 0.0)) if grind else z)
        f = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
        for q in f:
            quads.append(tuple(b + i for i in q)); region.append(reg)

    # ---- polar slabs (carrier, films, mould), full wafer minus the cut-away quadrant for the mould
    nr, nt = 36, 192

    def add_slab(z0, z1, reg, th0, th1, grind=False, hole_quadrant=False):
        ths = np.linspace(th0, th1, int(round(nt * (th1 - th0) / (2 * math.pi))) + 1)
        rs = np.linspace(0, cf.R_WAFER, nr + 1)
        b = len(verts)
        idx = {}
        for k, z in enumerate((z0, z1)):
            for i, r in enumerate(rs):
                for j, t in enumerate(ths):
                    idx[(k, i, j)] = len(verts)
                    verts.append((r * math.cos(t), r * math.sin(t), z)); zg_after.append(min(z, z_g) if grind else z)
        ni, nj = len(rs) - 1, len(ths) - 1
        for i in range(ni):
            for j in range(nj):
                quads.append((idx[(1, i, j)], idx[(1, i + 1, j)], idx[(1, i + 1, j + 1)], idx[(1, i, j + 1)])); region.append(reg)
                quads.append((idx[(0, i, j)], idx[(0, i, j + 1)], idx[(0, i + 1, j + 1)], idx[(0, i + 1, j)])); region.append(reg)
        for j in range(nj):   # rim
            quads.append((idx[(0, ni, j)], idx[(0, ni, j + 1)], idx[(1, ni, j + 1)], idx[(1, ni, j)])); region.append(reg)
        for jj in (0, nj):    # cut faces
            for i in range(ni):
                q = (idx[(0, i, jj)], idx[(0, i + 1, jj)], idx[(1, i + 1, jj)], idx[(1, i, jj)])
                quads.append(q if jj == 0 else q[::-1]); region.append(reg)
    full0, full1 = -math.pi / 2, 3 * math.pi / 2
    add_slab(0.0, zc, 0, full0, full1)                         # carrier 1
    add_slab(zc, zf, 1, full0, full1)                          # films
    add_slab(zf, z_m, 4, 0.0, 3 * math.pi / 2, grind=True)     # mould, quadrant x > 0, y < 0 left out
    # ---- dies and bump-underfill per package (all four quadrants)
    pk = cf.package_list()
    for (i, j) in pk:
        for sx in (1, -1):
            for sy in (1, -1):
                ox, oy = i * cf.PKG, j * cf.PKG
                for d, (x0, y0), h, t in zip(cf.DIES, cf.DIE_POS, hb, td):
                    # package (i, j) of the quarter, mirrored into the other quadrants
                    X0, X1 = ox + x0, ox + x0 + d["sx"]
                    Y0, Y1 = oy + y0, oy + y0 + d["sy"]
                    if sx < 0:
                        X0, X1 = -X1, -X0
                    if sy < 0:
                        Y0, Y1 = -Y1, -Y0
                    add_box(X0, X1, Y0, Y1, zf, zf + h, 2)
                    add_box(X0, X1, Y0, Y1, zf + h, zf + h + t, 3, grind=True)
    verts = np.array(verts); quads = np.array(quads); region = np.array(region); zg_after = np.array(zg_after)
    return verts, quads, region, zg_after, zc, z_m, z_g


def main():
    tag = sys.argv[1]
    run = json.load(open(RUNS / f"{tag}.json"))
    F = np.load(RUNS / f"{tag}-fields.npz")
    nodes = F["nodes"]
    bot = np.flatnonzero(np.abs(nodes[:, 2]) < 1e-9)
    xy = nodes[bot, :2]
    cen = int(bot[np.argmin(np.hypot(xy[:, 0], xy[:, 1]))])
    W = {"s0": np.zeros(len(bot))}
    for s in STAGES[1:]:
        uz = F[f"x_{s}"][2::3]
        W[s] = uz[bot] - uz[cen]
    interp = {s: LinearNDInterpolator(xy, W[s], fill_value=np.nan) for s in STAGES}

    zf = run["zb"][1] + (run["zb"][2] - run["zb"][1])     # top of the films
    verts, quads, region, zg_after, zc, z_m, z_g = geometry(zf)
    ax, ay = np.abs(verts[:, 0]), np.abs(verts[:, 1])
    disp = {}
    for s in STAGES:
        w = interp[s](np.stack([np.minimum(ax, xy[:, 0].max()), np.minimum(ay, xy[:, 1].max())], 1))
        bad = np.isnan(w)
        if bad.any():   # outside the O-grid polygon by the chord sag: nearest node
            from scipy.interpolate import NearestNDInterpolator
            w[bad] = NearestNDInterpolator(xy, W[s])(np.stack([ax[bad], ay[bad]], 1))
        disp[s] = w
    rec = run["records"]
    st = [dict(name="s0", T=25.0, W=0.0)] + [dict(name=s, T=rec[s]["T"], W=math.copysign(rec[s]["ptp"], rec[s]["W"]), W_edge=rec[s]["W"]) for s in STAGES[1:]]
    np.savez(OUT, pos=verts, zg=zg_after, quads=quads, region=region, stages=json.dumps(st),
             z_c=zc, z_f=zf, z_m=z_m, z_g=z_g, **{f"w_{s}": v for s, v in disp.items()})
    print(OUT, verts.shape, quads.shape, json.dumps(st))


if __name__ == "__main__":
    main()
