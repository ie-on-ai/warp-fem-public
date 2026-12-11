"""Step 2: independent check of the staged (element-birth) solve against a closed form.

A square three-layer plate, quarter model with the same symmetry conditions, mesh class, integrands,
staging code and adjoint-free forward path as the package model (scripts/cheng_warp.py):

  stage A (T1): layers a + b, born strain-free at T0, cooled to T1; layer c unborn (1e-6 stiffness)
  stage B (T2): layer c born strain-free at T1 on the curved a + b (birth displacement = stage A),
                everything cooled to T2

Closed form (no FEM): in the interior of a free plate under uniform temperature the exact linear
solution is equibiaxial, eps_xx = eps_yy = e0 + kappa z, w = -kappa (x^2 + y^2) / 2, with biaxial
modulus B = E / (1 - nu) in each layer (sigma_zz = 0; valid for any nu per layer). Force and moment
balance give a 2 x 2 linear system for (e0, kappa) per stage. Stage B uses the total-strain form of the
staged code: a, b carry alpha (T2 - T0) at modulus E(T2); c carries alpha_c (T2 - T1) plus the stage-A
strain e0_A + kappa_A z as its birth strain.

Case 'const': temperature-independent moduli. Then kappa_B = kappa_ab(T1 - T0) + kappa_abc(T2 - T1),
the superposition of two one-step (Timoshenko-type) curvatures; computed both ways.
Case 'tdep': the modulus of a differs between T1 and T2 (like the read-off polymer curves).
Poisson ratios: 'equal' (0.3 in every layer) makes the closed form exact for the finite 3-D plate.
'mixed' (0.20 / 0.28 / 0.30) is a control: then the 3-D plate departs from the plate-theory closed
form by an amount that falls with plate size (an edge-strip effect of the Poisson mismatch, see
results/03-cheng2023-warp.md), so it is reported but is not the check.

Synthetic, illustrative layer values (not the paper's stack). Units: mm, MPa, K.
Usage: python scripts/cheng_staged_check.py OUT.json
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import bilayer_timoshenko as bt
import cheng_warp as cw

T0, T1, T2 = 217.0, 175.0, 25.0
LAYERS = dict(  # thickness, E(T1), E(T2), nu, alpha
    a=dict(t=0.168, E1=17_500.0, E2=24_000.0, nu=0.20, alpha=15e-6),    # substrate-like
    b=dict(t=0.200, E1=160_000.0, E2=160_000.0, nu=0.28, alpha=2.8e-6),  # Si
    c=dict(t=0.190, E1=2_300.0, E2=20_700.0, nu=0.30, alpha=10e-6))     # EMC-like (E1 unused: c is unborn at T1)
PART_OF = dict(a=cw.PART[("sub", "pp")], b=cw.PART[("sub", "cu")], c=cw.PART[("emc", "emc")])
STAGES = [("A", 1, ("sub",), {}), ("B", 0, ("sub", "emc"), {"emc": "A"})]
LX = cw.PKG / 2


def laminate(layers):
    """layers: list of (z0, z1, B, e0, e1) with eigenstrain e0 + e1 z. Returns (eps0, kappa)."""
    A = np.zeros((2, 2)); r = np.zeros(2)
    for z0, z1, B, e0, e1 in layers:
        I0, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        A += B * np.array([[I0, I1], [I1, I2]])
        r += B * np.array([e0 * I0 + e1 * I1, e0 * I1 + e1 * I2])
    return np.linalg.solve(A, r)


def closed_form(case, L):
    E2 = lambda k: L[k]["E2"] if case == "tdep" else L[k]["E1"] if k != "c" else L[k]["E2"]
    E1 = lambda k: L[k]["E1"] if case == "tdep" else (L[k]["E1"] if k != "c" else L[k]["E2"])
    Bf = lambda E, nu: E / (1 - nu)
    z = np.cumsum([0.0, L["a"]["t"], L["b"]["t"], L["c"]["t"]])
    # stage A: a, b at E(T1); c unborn: 1e-6 x E(25 C) (the staged code's convention), no load
    stA = [(z[0], z[1], Bf(E1("a"), L["a"]["nu"]), L["a"]["alpha"] * (T1 - T0), 0.0),
           (z[1], z[2], Bf(E1("b"), L["b"]["nu"]), L["b"]["alpha"] * (T1 - T0), 0.0),
           (z[2], z[3], cw.UNBORN * Bf(L["c"]["E2"], L["c"]["nu"]), 0.0, 0.0)]
    e0A, kA = laminate(stA)
    stB = [(z[0], z[1], Bf(E2("a"), L["a"]["nu"]), L["a"]["alpha"] * (T2 - T0), 0.0),
           (z[1], z[2], Bf(E2("b"), L["b"]["nu"]), L["b"]["alpha"] * (T2 - T0), 0.0),
           (z[2], z[3], Bf(E2("c"), L["c"]["nu"]), L["c"]["alpha"] * (T2 - T1) + e0A, kA)]
    e0B, kB = laminate(stB)
    out = dict(kappa_A=kA, kappa_B=kB, eps0_A=e0A, eps0_B=e0B)
    if case == "const":
        # superposition: one-step curvature of a+b over T1-T0, plus one-step a+b+c over T2-T1 (no 1e-6 layer)
        k1 = laminate(stA[:2])[1]
        k2 = laminate([(z[0], z[1], Bf(E2("a"), L["a"]["nu"]), L["a"]["alpha"] * (T2 - T1), 0.0),
                       (z[1], z[2], Bf(E2("b"), L["b"]["nu"]), L["b"]["alpha"] * (T2 - T1), 0.0),
                       (z[2], z[3], Bf(E2("c"), L["c"]["nu"]), L["c"]["alpha"] * (T2 - T1), 0.0)])[1]
        # Timoshenko (1925) bilayer formula with biaxial moduli for the a+b step (01's implementation)
        kt = bt.timoshenko_curvature(bt.Layer(L["a"]["t"], E1("a"), L["a"]["nu"], L["a"]["alpha"]),
                                     bt.Layer(L["b"]["t"], E1("b"), L["b"]["nu"], L["b"]["alpha"]), T1 - T0, "biaxial")
        out.update(kappa_ab_one_step=k1, kappa_abc_one_step=k2, kappa_superposed=k1 + k2,
                   kappa_ab_timoshenko_formula=-kt)  # 01's sign: + = ends up; here + = ends down
    return out


def fem_model(n, nz):
    xs = np.linspace(0, LX, n + 1)
    z = np.cumsum([0.0] + [LAYERS[k]["t"] for k in "abc"])
    zs = np.concatenate([[0.0]] + [np.linspace(z[i], z[i + 1], nz + 1)[1:] for i in range(3)])
    IX, IY, IZ = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n), np.arange(3 * nz), indexing="ij"))
    slab = IZ // nz
    cpart = -np.ones((IX.size, 2), np.int32)
    for i, k in enumerate("abc"):
        cpart[slab == i, 0] = PART_OF[k]
    return cw.Model(name=f"check-n{n}-nz{nz}", xs=xs, ys=xs.copy(), zs=zs, cell_slab=slab, cpart=cpart,
                    cfac=np.zeros_like(cpart), meta=dict(n=n, nz=nz))


def tables(case, layers):
    S, P = len(STAGES), len(cw.PARTS)
    tabE, tabEps, tabE0 = np.zeros((S, P)), np.zeros((S, P)), np.zeros((S, P))
    for k, L in layers.items():
        p = PART_OF[k]
        e1 = L["E1"] if (case == "tdep" or k != "c") else L["E2"]
        e2 = L["E2"] if (case == "tdep" or k == "c") else L["E1"]
        tref = T1 if k == "c" else T0
        tabE[0, p], tabE[1, p] = e1, e2
        tabEps[0, p], tabEps[1, p] = L["alpha"] * (T1 - tref), L["alpha"] * (T2 - tref)
        tabE0[:, p] = L["E2"]   # unborn stiffness uses the 25 C modulus
    return dict(tabE=tabE, tabEps=tabEps, tabE0=tabE0)


def main():
    cw.init_warp()
    res = dict(layers=LAYERS, T=(T0, T1, T2), cases=[])
    for case, nus in (("const", "equal"), ("tdep", "equal"), ("tdep", "mixed")):
        layers = {k: dict(v, nu=0.3) if nus == "equal" else dict(v) for k, v in LAYERS.items()}
        nu = np.full(len(cw.PARTS), 0.3)
        for k, p in PART_OF.items():
            nu[p] = layers[k]["nu"]
        cf = closed_form(case, layers)
        print(f"== {case}, nu {nus}: closed form {json.dumps({k: f'{v:+.10e}' for k, v in cf.items()})}", flush=True)
        for n, nz in ((12, 1), (12, 2), (24, 1)):
            st = cw.Staged(fem_model(n, nz), stages=STAGES, nu_part=nu)
            t0 = time.perf_counter()
            r = st.run(cw.THETA0, tables_override=tables(case, layers))
            dt = time.perf_counter() - t0
            row = dict(case=case, nu=nus, n=n, nz_per_layer=nz, dofs=st.dofs, s=dt, closed=cf)
            for s, kc in (("A", cf["kappa_A"]), ("B", cf["kappa_B"])):
                uz = r["u"][s][:, 2]
                xy = st.nodes[st.bottom_vtx, :2]
                w = uz[st.bottom_vtx] - uz[st.centre]
                r2 = (xy ** 2).sum(1)
                inner = (xy[:, 0] <= LX / 2 + 1e-9) & (xy[:, 1] <= LX / 2 + 1e-9)
                A = np.stack([np.ones(inner.sum()), -0.5 * r2[inner]], 1)
                coef, *_ = np.linalg.lstsq(A, w[inner], rcond=None)
                fit_rms = float(np.sqrt(np.mean((A @ coef - w[inner]) ** 2)))
                W_fem = r["stages"][s]["centre_minus_corner"]
                W_closed = kc * (LX**2 + LX**2) / 2 * 1e3
                row[s] = dict(kappa_fit_inner=float(coef[1]), kappa_closed=kc, kappa_rel_err=float((coef[1] - kc) / kc),
                              fit_rms_um=fit_rms * 1e3, W_fem_um=W_fem, W_closed_um=W_closed,
                              W_rel_err=(W_fem - W_closed) / W_closed)
                print(f"   n={n:2d} nz={nz} {s}: kappa fit (inner quarter) {coef[1]:+.10e} vs closed {kc:+.10e} "
                      f"rel {row[s]['kappa_rel_err']:+.2e} | W corner {W_fem:9.4f} um vs closed {W_closed:9.4f} um "
                      f"rel {row[s]['W_rel_err']:+.2e} | fit rms {fit_rms*1e3:.1e} um", flush=True)
            res["cases"].append(row)
    with open(sys.argv[1], "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
