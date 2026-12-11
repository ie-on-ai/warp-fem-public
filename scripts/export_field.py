"""Re-solve the level-2 strip of bilayer_timoshenko.py and save the field for rendering.

Level 2 = 2 + 2 rows x 50 columns of Q2 cells (1,818 unknowns), plane stress, dT = -100 K.
Output viz/field.npz: nodes (N,2) mm, quads (M,4) sub-quads (each Q2 cell split into 2x2
corner-to-corner quads through its 9 nodes, counter-clockwise), disp (N,2) mm, layer (M,)
0 = Si / 1 = EMC, plus kappa_fem and kappa_timoshenko (1/mm). Synthetic data only.
Run: unset VIRTUAL_ENV; .venv/bin/python scripts/export_field.py
"""
import sys
from pathlib import Path

import numpy as np
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

sys.path.insert(0, str(Path(__file__).parent))
import bilayer_timoshenko as bt

K_LAYER, NX = 2, 50  # level 2 of the script: nx_per_k = 25
wp.init()
bottom, top, dT, L = bt.SI, bt.EMC, bt.DT, bt.LENGTH
r = bt.solve_strip(bottom, top, dT, L, NX, K_LAYER, degree=2, model="plane_stress", run_cg=False)

# re-assemble to get the displacement vector (solve_strip returns only scalars)
geo = bt.build_geometry(NX, K_LAYER, K_LAYER, bottom.t, top.t, L)
space = fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2d)
domain = fem.Cells(geometry=geo)
u_t, v_t = fem.make_trial(space=space, domain=domain), fem.make_test(space=space, domain=domain)
vals = dict(y_int=wp.float64(bottom.t), p_lo=wp.vec3d(bottom.E, bottom.nu, bottom.alpha),
            p_hi=wp.vec3d(top.E, top.nu, top.alpha), model=0)
Km = fem.integrate(bt.stiffness_form, fields={"u": u_t, "v": v_t}, values=vals)
f = fem.integrate(bt.thermal_form, fields={"v": v_t}, values={**vals, "dT": wp.float64(dT)},
                  output_dtype=wp.vec2d)
nodes = space.node_positions().numpy()
a = int(np.argmin(np.abs(nodes[:, 0]) + np.abs(nodes[:, 1])))
b = int(np.argmin(np.abs(nodes[:, 0] - L) + np.abs(nodes[:, 1])))
ndof = 2 * len(nodes)
Ks, fs = bt.bsr_to_scipy(Km), f.numpy().reshape(-1)
free = np.setdiff1d(np.arange(ndof), [2 * a, 2 * a + 1, 2 * b + 1])
u = np.zeros(ndof)
u[free] = spla.spsolve(Ks[free][:, free].tocsc(), fs[free])
disp = u.reshape(-1, 2)

# structured grid of Q2 nodes -> sub-quads
xs, ys = np.unique(np.round(nodes[:, 0], 9)), np.unique(np.round(nodes[:, 1], 9))
assert len(xs) * len(ys) == len(nodes)
ix = np.searchsorted(xs, np.round(nodes[:, 0], 9)); iy = np.searchsorted(ys, np.round(nodes[:, 1], 9))
grid = -np.ones((len(xs), len(ys)), int); grid[ix, iy] = np.arange(len(nodes))
quads, layer = [], []
for i in range(len(xs) - 1):
    for j in range(len(ys) - 1):
        quads.append([grid[i, j], grid[i + 1, j], grid[i + 1, j + 1], grid[i, j + 1]])
        layer.append(0 if 0.5 * (ys[j] + ys[j + 1]) < bottom.t else 1)
out = Path(__file__).parent.parent / "viz" / "field.npz"
np.savez(out, nodes=nodes, quads=np.array(quads), disp=disp, layer=np.array(layer),
         kappa_fem=r["kappa_bottom"], kappa_timoshenko=r["kappa_ref"], dT=dT, length=L,
         t_si=bottom.t, t_emc=top.t)
print(f"saved {out}: {len(nodes)} nodes, {len(quads)} sub-quads")
print(f"kappa FEM {r['kappa_bottom']:+.6e}, Timoshenko {r['kappa_ref']:+.6e}, rel err {r['rel_err_bottom']:.2e}")
print(f"max |uy| {np.abs(disp[:,1]).max():.5f} mm, max |ux| {np.abs(disp[:,0]).max():.5f} mm")
