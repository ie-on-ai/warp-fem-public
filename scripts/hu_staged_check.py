"""Check (a): the staged solve of the panel model against a closed form, stage by stage.

Same code path as the protocol model (scripts/hu_foplp.py, scenario P: WAL born at 360 C on the glass,
release at 230 C, dielectric at 230 C, Cu at 25 C, Cu + dielectric fill in parallel in the RM layers),
with two changes that make an exact closed form exist:
  - the RM mixture over the whole layer (no Fig. 5 regions), so the interior is laterally uniform;
  - every Poisson ratio 0.30 (results/03, section 3: with unequal nu the 3-D plate departs from plate
    theory by an edge-strip effect of a few 1e-4).
Closed form (no FEM): in the interior of a free laminate under uniform temperature the exact linear
solution is equibiaxial, eps = e0 + kappa z, w = -kappa (x^2 + y^2) / 2, biaxial modulus E/(1 - nu).
At each stage, each born part carries the eigenstrain alpha (T_s - T_birth) plus its birth strain
e0_b + kappa_b z (the stage on whose shape it was born); the glass carries alpha_g (T_s - 25); unborn
parts have 1e-6 of their stiffness and no load; the analytic stage is free expansion of the glass.
Force and moment balance give a 2 x 2 system per stage. FEM kappa: least-squares fit of
w - w(0) = -kappa r^2 / 2 to the bottom vertices with x <= 150 and y <= 175 mm.
Usage: python scripts/hu_staged_check.py OUT.json
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu


def laminate(layers):
    A = np.zeros((2, 2)); r = np.zeros(2)
    for z0, z1, B, e0, e1 in layers:
        I0, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        A += B * np.array([[I0, I1], [I1, I2]])
        r += B * np.array([e0 * I0 + e1 * I1, e0 * I1 + e1 * I2])
    return np.linalg.solve(A, r)


def closed_form(sc, th):
    zb = np.concatenate([[0.0], np.cumsum([t for _, t in hu.SLABS])])
    names = [s["name"] for s in sc.stages]
    T = lambda key: hu.T_ROOM if key is None else th[hu.PI[key]]
    out = {}
    for st in sc.stages:
        Ts = T(st["T"])
        if st.get("analytic"):
            out[st["name"]] = (th[hu.PI["glass_cte"]] * 1e-6 * (Ts - hu.T_ROOM), 0.0)
            continue
        layers = []
        for si, (sname, _) in enumerate(hu.SLABS):
            for p, fc in sc.layout[sname][0]:
                g, m = sc.parts[p]
                cte, Ep, _ = hu.MATS[m]
                fac = 1.0 if fc == 0 else (hu.COVF[fc] * th[hu.PI["cov"]] if fc <= 3 else 1 - hu.COVF[fc - 3] * th[hu.PI["cov"]])
                B = fac * th[hu.PI[Ep]] * 1e3 / (1 - sc.nu_override)
                if g not in st["active"]:
                    layers.append((zb[si], zb[si + 1], hu.UNBORN * B, 0.0, 0.0)); continue
                b = sc.birth.get(g)
                a = th[hu.PI[cte]] * 1e-6
                if b is None:
                    layers.append((zb[si], zb[si + 1], B, a * (Ts - hu.T_ROOM), 0.0))
                else:
                    Tb = T(sc.stages[names.index(b)]["T"])
                    e0b, kb = out[b]
                    layers.append((zb[si], zb[si + 1], B, a * (Ts - Tb) + e0b, kb))
        out[st["name"]] = tuple(laminate(layers))
    return out


def main():
    hu.init_warp()
    sc = hu.scenario_process(name="P-check", whole_layer=True, nu_override=0.3)
    th = sc.theta
    cf = closed_form(sc, th)
    res = dict(scenario=sc.name, closed_form={k: dict(eps0=v[0], kappa_per_mm=v[1]) for k, v in cf.items()}, runs=[])
    print("closed form kappa (1/mm) per stage:", json.dumps({k: f"{v[1]:+.10e}" for k, v in cf.items()}), flush=True)
    for h, nzg in ((50.0, 1), (25.0, 1), (25.0, 2)):
        m = hu.build_mesh(h, nz_glass=nzg)
        st = hu.Staged(m, sc)
        t0 = time.perf_counter(); r = st.run(); dt = time.perf_counter() - t0
        xy = st.nodes[st.bottom_vtx, :2]
        inner = (xy[:, 0] <= hu.LX / 2 + 1e-9) & (xy[:, 1] <= hu.LY / 2 + 1e-9)
        r2 = (xy ** 2).sum(1)
        row = dict(h=h, nz_glass=nzg, dofs=st.dofs, s=dt, stages={})
        worst = 0.0
        for name in [s["name"] for s in sc.stages if not s.get("analytic")]:
            uz = r["u"][name][:, 2]
            w = uz[st.bottom_vtx] - uz[st.centre]
            A = np.stack([np.ones(inner.sum()), -0.5 * r2[inner]], 1)
            coef, *_ = np.linalg.lstsq(A, w[inner], rcond=None)
            kc = cf[name][1]
            rel = (coef[1] - kc) / kc
            Dcl = -kc * (hu.LX**2 + hu.LY**2) / 2 * 1e3
            rms = float(np.sqrt(np.mean((A @ coef - w[inner]) ** 2))) * 1e3
            row["stages"][name] = dict(kappa_fit=float(coef[1]), kappa_closed=kc, kappa_rel_err=float(rel), fit_rms_um=rms,
                                       D_fem_um=r["stages"][name]["D"], D_closed_um=Dcl,
                                       D_rel_diff=(r["stages"][name]["D"] - Dcl) / Dcl, rel_residual=r["stages"][name]["rel_residual"])
            worst = max(worst, abs(rel))
            print(f"  h={h:4.0f} nzg={nzg} {name:7s} kappa fit {coef[1]:+.8e} closed {kc:+.8e} rel {rel:+.2e} | "
                  f"D fem {r['stages'][name]['D']:+11.3f} um, closed-form paraboloid {Dcl:+11.3f} um "
                  f"(rel {(r['stages'][name]['D'] - Dcl) / Dcl:+.2e}) | fit rms {rms:.1e} um", flush=True)
        row["worst_kappa_rel_err"] = worst
        print(f"== h={h} nzg={nzg} dofs {st.dofs} {dt:.1f} s, worst |kappa rel err| {worst:.2e}", flush=True)
        res["runs"].append(row)
    with open(sys.argv[1], "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
