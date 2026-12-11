"""Export the staged warp model (TV1, baseline inputs, 'aligned' N=12) for rendering: the half package
y >= 0 (the quarter mirrored about x = 0), surface quads per part, vertex displacements of every stage.
The cut face y = 0 is kept, so the layers show in section. Output: viz/cheng-field.npz
Usage: python scripts/cheng_export_render.py [THETA_JSON]
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_warp as cw

OUT = str(_REPO / "viz/cheng-field.npz")
cw.init_warp()
th = cw.THETA0.copy()
m = cw.build_package(cw.TV["TV1"], n=12, mode="aligned")
st = cw.Staged(m)
r = st.run(th)
xs, ys, zs = m.xs, m.ys, m.zs
nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
# region of each cell: 0 substrate, 1 bump layer under the die, 2 die, 3 mould compound
slab = m.cell_slab.reshape(nx, ny, nz)
die = np.broadcast_to(m.in_die_xy[:, :, None], (nx, ny, nz))
reg = np.full((nx, ny, nz), 3)
reg[slab <= 6] = 0
reg[(slab == 7) & die] = 1
reg[((slab == 8) | (slab == 9)) & die] = 2
# vertex displacements per stage, from the Q2 node values at the grid vertices
key = lambda a: tuple(np.round(a / 1e-7).astype(np.int64))
node_of = {key(p): i for i, p in enumerate(st.nodes)}
V = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), -1)            # [nx+1, ny+1, nz+1, 3]
vid = np.array([node_of[key(p)] for p in V.reshape(-1, 3)]).reshape(V.shape[:3])
disp = {s: r["u"][s][vid] for s in r["u"]}                          # [nx+1, ny+1, nz+1, 3]
# surface quads of each region (faces to outside or to another region); skip the symmetry plane x = 0
verts, vindex = [], {}


def vtx(i, j, k, side):
    kk = (i, j, k, side)
    if kk not in vindex:
        vindex[kk] = len(verts)
        verts.append((i, j, k, side))
    return vindex[kk]


quads, qreg = [], []
dirs = [((1, 0, 0), [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)]), ((-1, 0, 0), [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)]),
        ((0, 1, 0), [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)]), ((0, -1, 0), [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)]),
        ((0, 0, 1), [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]), ((0, 0, -1), [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)])]
for i in range(nx):
    for j in range(ny):
        for k in range(nz):
            g = reg[i, j, k]
            for (di, dj, dk), corners in dirs:
                a, b, c = i + di, j + dj, k + dk
                inside = 0 <= a < nx and 0 <= b < ny and 0 <= c < nz
                if inside and reg[a, b, c] == g:
                    continue
                if di == -1 and i == 0:
                    continue                      # symmetry plane x = 0: interior of the half package
                for side in (1, -1):              # the quarter and its mirror about x = 0
                    q = [vtx(i + ci, j + cj, k + ck, side) for ci, cj, ck in corners]
                    quads.append(q[::-1] if side == -1 else q); qreg.append(g)
verts = np.array(verts)
I, J, K, S = verts.T
pos = np.stack([S * xs[I], ys[J], zs[K]], 1)
D = {s: np.stack([S * d[I, J, K, 0], d[I, J, K, 1], d[I, J, K, 2]], 1) for s, d in disp.items()}
stages = [dict(name=n_, T=(cw.T_ROOM, th[6], cw.T_EMC)[tc], W=r["stages"][n_]["ptp"]) for n_, tc, _, _ in cw.STAGES]
np.savez(OUT, pos=pos, quads=np.array(quads), region=np.array(qreg), **{f"d_{s}": v for s, v in D.items()},
         stages=json.dumps(stages), t_total=float(zs[-1]))
print(OUT, pos.shape, len(quads), json.dumps(stages))
