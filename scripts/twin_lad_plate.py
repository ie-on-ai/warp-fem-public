"""Ladder 3 (closed form): 03's three-layer plate check (scripts/cheng_staged_check.py, imported, unedited) extended with the
two things the twin adds: a cure-shrinkage eigenstrain -s on the EMC-like layer c, and a final temperature T2 other than 25 C.
Closed form (equibiaxial plate, as in 03): layer c carries alpha_c (T2 - T1) - s plus the stage-A strain e0_A + kappa_A z as its
birth strain. FEM: the same Staged solver with the per-stage tables supplied (tables_override), so this tests the staging
with an extra eigenstrain on a group born at stage A, not the material kernel (that is checked by lad-linear and the
scikit-fem comparison). Acceptance: kappa_B relative error <= 1e-5 at N = 24 and smaller than at N = 12.
Usage: .venv/bin/python scripts/twin_lad_plate.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_staged_check as sc
import twin_core as tc

cw = tc.cw


def closed(T2, s, L):
    """tdep case, equal nu (0.3), as 03's closed_form but with T2 and s."""
    Bf = lambda E, nu: E / (1 - nu)
    z = np.cumsum([0.0, L["a"]["t"], L["b"]["t"], L["c"]["t"]])
    stA = [(z[0], z[1], Bf(L["a"]["E1"], 0.3), L["a"]["alpha"] * (sc.T1 - sc.T0), 0.0),
           (z[1], z[2], Bf(L["b"]["E1"], 0.3), L["b"]["alpha"] * (sc.T1 - sc.T0), 0.0),
           (z[2], z[3], cw.UNBORN * Bf(L["c"]["E2"], 0.3), 0.0, 0.0)]
    e0A, kA = sc.laminate(stA)
    stB = [(z[0], z[1], Bf(L["a"]["E2"], 0.3), L["a"]["alpha"] * (T2 - sc.T0), 0.0),
           (z[1], z[2], Bf(L["b"]["E2"], 0.3), L["b"]["alpha"] * (T2 - sc.T0), 0.0),
           (z[2], z[3], Bf(L["c"]["E2"], 0.3), L["c"]["alpha"] * (T2 - sc.T1) - s + e0A, kA)]
    e0B, kB = sc.laminate(stB)
    return dict(kappa_A=kA, kappa_B=kB)


def tables(T2, s, L):
    S, P = len(sc.STAGES), len(cw.PARTS)
    tabE, tabEps, tabE0 = np.zeros((S, P)), np.zeros((S, P)), np.zeros((S, P))
    for k, Lk in L.items():
        p = sc.PART_OF[k]
        tref = sc.T1 if k == "c" else sc.T0
        tabE[0, p], tabE[1, p] = Lk["E1"], Lk["E2"]
        tabEps[0, p], tabEps[1, p] = Lk["alpha"] * (sc.T1 - tref), Lk["alpha"] * (T2 - tref) - (s if k == "c" else 0.0)
        tabE0[:, p] = Lk["E2"]
    return dict(tabE=tabE, tabEps=tabEps, tabE0=tabE0)


def main():
    cw.init_warp()
    res = dict(accept=1e-5, rows=[])
    L = {k: dict(v, nu=0.3) for k, v in sc.LAYERS.items()}
    nu = np.full(len(cw.PARTS), 0.3)
    for T2, s in ((25.0, 0.0), (25.0, 3e-4), (100.0, 3e-4), (150.0, 3e-4)):
        cf = closed(T2, s, L)
        for n, nz in ((12, 1), (12, 2), (24, 1)):
            st = cw.Staged(sc.fem_model(n, nz), stages=sc.STAGES, nu_part=nu)
            r = st.run(cw.THETA0, tables_override=tables(T2, s, L))
            uz = r["u"]["B"][:, 2]
            xy = st.nodes[st.bottom_vtx, :2]
            w = uz[st.bottom_vtx] - uz[st.centre]
            r2 = (xy ** 2).sum(1)
            inner = (xy[:, 0] <= sc.LX / 2 + 1e-9) & (xy[:, 1] <= sc.LX / 2 + 1e-9)
            A = np.stack([np.ones(inner.sum()), -0.5 * r2[inner]], 1)
            coef, *_ = np.linalg.lstsq(A, w[inner], rcond=None)
            row = dict(T2=T2, s=s, n=n, nz=nz, kappa_fit=float(coef[1]), kappa_closed=cf["kappa_B"],
                       rel=float((coef[1] - cf["kappa_B"]) / cf["kappa_B"]))
            res["rows"].append(row)
            print(f"T2={T2:5.0f} s={s:.1e} N={n:2d} nz={nz}: kappa_B fit {coef[1]:+.10e} closed {cf['kappa_B']:+.10e} rel {row['rel']:+.2e}", flush=True)
    ok = True
    for T2, s in ((25.0, 0.0), (25.0, 3e-4), (100.0, 3e-4), (150.0, 3e-4)):
        rr = {(r["n"], r["nz"]): abs(r["rel"]) for r in res["rows"] if r["T2"] == T2 and r["s"] == s}
        ok &= rr[(24, 1)] <= res["accept"] and rr[(24, 1)] < rr[(12, 1)]
    res["pass"] = bool(ok)
    json.dump(res, open(sys.argv[1], "w"), indent=1)
    print(f"PLATE CLOSED FORM -> {'PASS' if ok else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
