"""Cross-code check (c), scikit-fem side: an independent implementation of the staged solve of model P
(element birth on the deformed shape, two parts per cell, plane-stress thin layers with a transverse
modulus), on the same mesh and with the same per-cell material data exported by
scripts/hu_crosscheck_export.py. Assembly, quadrature, birth strains, boundary conditions and the
linear solve are scikit-fem's / written here; only the per-cell data are shared.

Run with the physicsnemo venv (scikit-fem 12.0.2), without writing bytecode anywhere:
  PYTHONDONTWRITEBYTECODE=1 ../physicsnemo/.venv/bin/python scripts/hu_skfem_reference.py IN.npz OUT.json
"""
import json
import sys
import time

import numpy as np
import scipy.sparse.linalg as spla
from skfem import Basis, BilinearForm, ElementHex2, ElementVector, LinearForm, MeshHex, asm
from skfem.helpers import ddot, sym_grad

d = np.load(sys.argv[1])
xs, ys, zs = d["xs"], d["ys"], d["zs"]
nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
mesh = MeshHex.init_tensor(xs, ys, zs)
basis = Basis(mesh, ElementVector(ElementHex2()), intorder=5)
nel = mesh.t.shape[1]
nqp = basis.X.shape[1]
cent = mesh.p[:, mesh.t].mean(axis=1)
ix = np.searchsorted(xs, cent[0]) - 1
iy = np.searchsorted(ys, cent[1]) - 1
iz = np.searchsorted(zs, cent[2]) - 1
cell = (ix * ny + iy) * nz + iz            # warp cell order: iz fastest
assert np.unique(cell).size == nel == nx * ny * nz


def qp(a):                                   # per-cell value -> (nel, nqp)
    return np.repeat(a[cell][:, None], nqp, axis=1)


def hooke_any(E, nu, Et, e):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    tr = e[0, 0] + e[1, 1] + e[2, 2]
    iso = 2 * mu * e + lam * tr * np.eye(3)[:, :, None, None]
    c = E / (1 - nu * nu)
    ps = np.zeros_like(e)
    ps[0, 0] = c * (e[0, 0] + nu * e[1, 1])
    ps[1, 1] = c * (e[1, 1] + nu * e[0, 0])
    ps[0, 1] = ps[1, 0] = c * (1 - nu) * e[0, 1]
    ps[2, 2] = Et * e[2, 2]
    ps[0, 2] = ps[2, 0] = Et * e[0, 2]
    ps[1, 2] = ps[2, 1] = Et * e[1, 2]
    return np.where(Et > 0, ps, iso)


@BilinearForm
def kform(u, v, w):
    eu = sym_grad(u)
    s = hooke_any(np.asarray(w.E0), np.asarray(w.nu0), np.asarray(w.Et0), eu) + \
        hooke_any(np.asarray(w.E1), np.asarray(w.nu1), np.asarray(w.Et1), eu)
    return ddot(s, sym_grad(v))


@LinearForm
def rform(v, w):
    s = hooke_any(np.asarray(w.Ef0), np.asarray(w.nu0), np.asarray(w.Etf0), np.asarray(w.eig0)) + \
        hooke_any(np.asarray(w.Ef1), np.asarray(w.nu1), np.asarray(w.Etf1), np.asarray(w.eig1))
    return ddot(s, sym_grad(v))


# boundary conditions: u_x = 0 on x = 0, u_y = 0 on y = 0, u_z = 0 at the bottom centre
D1 = basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all("u^1")
D2 = basis.get_dofs(lambda x: np.isclose(x[1], 0.0)).all("u^2")
P = mesh.p
vid = lambda x, y: int(np.flatnonzero(np.isclose(P[0], x) & np.isclose(P[1], y) & np.isclose(P[2], 0.0))[0])
c0, vL, vS, vD = vid(0, 0), vid(xs[-1], 0), vid(0, ys[-1]), vid(xs[-1], ys[-1])
D3 = np.array([basis.nodal_dofs[2, c0]])
Dall = np.unique(np.concatenate([D1, D2, D3]))
free = np.setdiff1d(np.arange(basis.N), Dall)

cnu = d["cnu"]
names = list(d["stage_names"])
slots = list(d["birth_slots"])
u_of, strain_of, res = {}, {}, {}
t_all = time.perf_counter()
for si, name in enumerate(names):
    if d["analytic"][si]:
        a = d["glass_cte"] * (d["T_analytic"] - 25.0)
        u = basis.project(lambda x: a * x)
    else:
        g = lambda k: d[f"{k}__{name}"]
        cEk, cEf, ceps, cEt, cEtf, cb = g("cEk"), g("cEf"), g("ceps"), g("cEt"), g("cEtf"), g("cb")
        w = dict(nu0=qp(cnu[:, 0]), nu1=qp(cnu[:, 1]))
        for k in (0, 1):
            w[f"E{k}"], w[f"Et{k}"] = qp(cEk[:, k]), qp(cEt[:, k])
            w[f"Ef{k}"], w[f"Etf{k}"] = qp(cEf[:, k]), qp(cEtf[:, k])
            eig = np.zeros((3, 3, nel, nqp))
            sel = cb[cell, k]
            for j, bname in enumerate(slots):
                m = sel == j
                if m.any():
                    eig[:, :, m, :] = strain_of[bname][:, :, m, :]
            eig += qp(ceps[:, k])[None, None] * np.eye(3)[:, :, None, None]
            w[f"eig{k}"] = eig
        K = asm(kform, basis, **{k: v for k, v in w.items() if not k.startswith("eig") and not k.startswith("Ef") and not k.startswith("Etf")})
        f = asm(rform, basis, **{k: v for k, v in w.items() if k.startswith(("eig", "Ef", "Etf", "nu"))})
        u = np.zeros(basis.N)
        Kf = K[free][:, free].tocsc()
        u[free] = spla.splu(Kf).solve(f[free])
    u_of[name] = u
    gu = basis.interpolate(u).grad
    strain_of[name] = 0.5 * (gu + np.transpose(gu, (1, 0, 2, 3)))
    uz = lambda v: u[basis.nodal_dofs[2, v]]
    res[name] = {k: float((uz(v) - uz(c0)) * 1e3) for k, v in (("L", vL), ("S", vS), ("D", vD))}
    print(name, json.dumps({k: round(v, 6) for k, v in res[name].items()}), flush=True)
wall = time.perf_counter() - t_all

# compare with warp
wr = json.loads(str(d["results"]))
rows, worst = {}, 0.0
for name in names:
    rows[name] = {}
    for k in "LSD":
        a, b = res[name][k], wr[name][k]
        rel = 0.0 if a == b == 0 else (b - a) / a
        rows[name][k] = dict(skfem=a, warp=b, rel=rel)
        if not d["analytic"][names.index(name)]:
            worst = max(worst, abs(rel))
# vertex displacements: skfem vertex dofs vs warp nodes at the same positions
wn = d["warp_nodes"]
key = lambda p: tuple(np.round(p / 1e-7).astype(np.int64))
widx = {key(p): i for i, p in enumerate(wn)}
vmap = np.array([widx[key(P[:, i])] for i in range(P.shape[1])])
maxdiff, maxabs = 0.0, 0.0
for name in names:
    us = np.stack([u_of[name][basis.nodal_dofs[c]] for c in range(3)], 1)
    uw = d[f"u__{name}"][vmap]
    maxdiff = max(maxdiff, float(np.abs(us - uw).max()) * 1e3)
    maxabs = max(maxabs, float(np.abs(uw).max()) * 1e3)
out = dict(dofs=int(basis.N), elements=int(nel), wall_s=wall, stages=rows, worst_rel_LSD=worst,
           max_vertex_diff_um=maxdiff, max_vertex_disp_um=maxabs)
with open(sys.argv[2], "w") as fh:
    json.dump(out, fh, indent=1)
print(f"skfem {basis.N} dofs, {wall:.1f} s; worst |rel| L/S/D over solved stages {worst:.2e}; "
      f"max vertex displacement difference {maxdiff:.3e} um (displacements up to {maxabs:.1f} um)")
