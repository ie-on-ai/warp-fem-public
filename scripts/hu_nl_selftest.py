"""Code checks of scripts/hu_nl_plate.py (no physics claims): residual = gradient of the energy and
tangent = derivative of the residual (central finite differences), on a coarse full panel in a random
state with model P's layers at step 5, gravity and contact on; inertia from SuperLU's pivots against
numpy's eigenvalues on a small symmetric indefinite matrix.
Usage: python scripts/hu_nl_selftest.py OUT.json"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import hu_nl_plate as nl

rng = np.random.default_rng(1)
out = {}
p = nl.Plate(h=100.0, full=True)
p.set_fixed(p.bc_free_centre())
m = nl.Model(p)
for g in m.groups:
    if g != "glass":
        m.active[m.groups.index(g)] = True
        m.Tb[m.groups.index(g)] = 230.0
        m.eb[m.groups.index(g)] = 1e-4 * rng.standard_normal((p.nel, p.ngp, 6))
m.gravity, m.contact = 1.0, dict(k=1e-3, z=-0.5, side=1.0)
q = np.zeros(p.ndof)
q[8::12] = rng.uniform(-2, 2, p.nn)          # w (mm), mixed signs so that part of the panel is in contact
q[9::12] = rng.uniform(-0.02, 0.02, p.nn)
q[10::12] = rng.uniform(-0.02, 0.02, p.nn)
q[0::12] = rng.uniform(-0.05, 0.05, p.nn)
q[4::12] = rng.uniform(-0.05, 0.05, p.nn)
T = 25.0
r, K, en, s = m.assemble(q, T)
for name, idx in (("u", 0), ("v", 4), ("w", 8), ("w_x", 9), ("w_xy", 11)):
    errs = []
    for n in rng.choice(p.nn, 4, replace=False):
        i = 12 * n + idx
        h = 1e-6 * max(1.0, abs(q[i]))
        qp, qm = q.copy(), q.copy()
        qp[i] += h; qm[i] -= h
        ep = m.assemble(qp, T, want_K=False)[2]
        em = m.assemble(qm, T, want_K=False)[2]
        g_fd = (ep - em) / (2 * h)
        errs.append(abs(g_fd - r[i]) / max(abs(r[i]), 1e-12 * np.abs(r).max()))
    out[f"grad_{name}"] = max(errs)
    print(f"residual vs FD energy gradient, dof {name}: max rel err {max(errs):.2e}")
v = rng.standard_normal(p.ndof)
v[8::12] *= 1.0; v[0::12] *= 0.01; v[4::12] *= 0.01
for h in (1e-4, 1e-5, 1e-6):
    rp = m.assemble(q + h * v, T, want_K=False)[0]
    rm = m.assemble(q - h * v, T, want_K=False)[0]
    Kv_fd = (rp - rm) / (2 * h)
    Kv = K @ v
    err = np.linalg.norm(Kv_fd - Kv) / np.linalg.norm(Kv)
    out[f"tangent_h{h:g}"] = err
    print(f"tangent vs FD of the residual, h = {h:g}: rel err {err:.2e} (contact kinks can add O(h))")
# symmetric tangent
asym = abs(K - K.T).max() / abs(K).max()
out["tangent_asym"] = float(asym)
print(f"tangent asymmetry max|K - K^T| / max|K| = {asym:.1e}")
# inertia check
A = sp.random(300, 300, density=0.03, random_state=3)
A = (A + A.T).tocsc() + sp.diags(rng.uniform(-1, 3, 300))
lu = spla.splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
neg_lu, same = nl.Model.inertia(lu)
neg_np = int(np.sum(np.linalg.eigvalsh(A.toarray()) < 0))
out.update(inertia_lu=neg_lu, inertia_numpy=neg_np, perm_sym=same)
print(f"inertia: SuperLU pivots {neg_lu} negative (perm_r == perm_c: {same}); numpy eigvalsh {neg_np}")
json.dump(out, open(sys.argv[1], "w"), indent=1)
