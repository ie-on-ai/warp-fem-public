"""Check (a): the staged solve of the wafer model against a closed form (laminate theory), stage by stage.

Same code path as the protocol model (scripts/chen_fowlp.py, history_P, elastic), with the package map
replaced by a laterally uniform laminate (populated fraction phi = 1 everywhere, or 0), so that the interior
of the free plate is in uniform equibiaxial bending. Closed form (no FEM): every part carries the eigenstrain
eps_th(T_birth -> T) plus its birth strain e0_b + kappa_b z; force and moment balance of the laminate
(biaxial modulus E/(1 - nu), iso-strain mixing inside a sub-layer, unborn / removed parts at 1e-6 of their
stiffness) give (e0, kappa) per solve. FEM kappa: least-squares fit of w - w(0) = -kappa r^2 / 2 over the
bottom nodes with r <= 0.6 R. 'nu=0.3' runs set every Poisson ratio to 0.3 (exact plate theory); 'native'
keeps the Table 7/8 values (a free-edge strip effect of order t/R is expected there).
Usage: python scripts/chen_staged_check.py OUT.json n [n ...]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf


def laminate(layers):
    A = np.zeros((2, 2)); r = np.zeros(2)
    for z0, z1, B, e0, e1 in layers:
        I0, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        A += B * np.array([[I0, I1], [I1, I2]])
        r += B * np.array([e0 * I0 + e1 * I1, e0 * I1 + e1 * I2])
    return np.linalg.solve(A, r)


def closed_form(p, events, phi):
    M = cf.materials(p)
    rows = cf.build_stack(p)
    parts = []   # (z0, z1, mat, frac, group)
    for r in rows:
        for (a, b, kind, payload) in r.subs:
            if kind == "film":
                for mname, f, g in payload:
                    parts.append((a, b, mname, f, g))
            else:
                mats, fr = cf.comp_arrays(payload, phi=np.array([phi]))
                for kk in range(cf.KC):
                    if mats[0, kk] >= 0 and fr[0, kk] > 0:
                        parts.append((a, b, cf.MATS[mats[0, kk]], fr[0, kk], payload["group"]))
    active, Tb, birth = {}, {}, {}
    T = cf.T_ROOM
    cur = (0.0, 0.0)
    out = {}
    for ev in events:
        if ev.kind == "birth":
            if ev.groups == ("c1",):
                T = ev.T; active["c1"] = True; Tb["c1"] = ev.T; birth["c1"] = (0.0, 0.0); continue
            for g in ev.groups:
                active[g] = True; Tb[g] = T; birth[g] = cur
        elif ev.kind == "remove":
            for g in ev.groups:
                active[g] = False
        elif ev.kind == "ramp":
            T = ev.T
            layers = []
            for z0, z1, mname, f, g in parts:
                B = f * M[mname]["E"] / (1 - M[mname]["nu"])
                if not active.get(g, False):
                    layers.append((z0, z1, cf.UNBORN * B, 0.0, 0.0)); continue
                e0b, kb = birth[g]
                layers.append((z0, z1, B, cf.eps_th(mname, M, T, Tb[g]) + e0b, kb))
            cur = tuple(laminate(layers))
        elif ev.kind == "record":
            out[ev.name] = cur
    return out


def fem_kappa(model, x):
    nodes = model.nodes[model.bottom]
    uz = x[2::3][model.bottom] - x[2::3][model.centre]
    r2 = nodes[:, 0] ** 2 + nodes[:, 1] ** 2
    sel = r2 <= (0.6 * cf.R_WAFER) ** 2
    return float(-2.0 * np.sum(uz[sel] * r2[sel]) / np.sum(r2[sel] ** 2))


def main():
    out_path = sys.argv[1]
    ns = [int(a) for a in sys.argv[2:]] or [6]
    cf.init_warp()
    res = []
    for nu_mode in ("nu=0.3", "native"):
        for phi in (1.0, 0.0):
            p = cf.Params(nu_override=0.3 if nu_mode == "nu=0.3" else None)
            ev = cf.history_P(ve=False)
            cfm = closed_form(p, ev, phi)
            for n in ns:
                model, _ = cf.wafer_model(p, n=n, ve=False, uniform_phi=phi)
                t0 = time.perf_counter()
                run = cf.Solver(model).run(ev, keep_fields=True)
                dt = time.perf_counter() - t0
                for name, x in run["fields"].items():
                    k_fem = fem_kappa(model, x)
                    k_cf = cfm[name][1]
                    W_cf = -k_cf * cf.R_WAFER ** 2 / 2
                    rec = dict(nu=nu_mode, phi=phi, n=n, record=name, kappa_fem=k_fem, kappa_cf=k_cf,
                               rel_err_kappa=(k_fem - k_cf) / k_cf, W_edge_fem=run["records"][name]["W"],
                               W_cf=W_cf, rel_err_W=(run["records"][name]["W"] - W_cf) / W_cf,
                               dofs=model.dofs, seconds=dt, rel_residual=run["records"][name]["rel_residual"])
                    res.append(rec)
                    print(json.dumps({k: (f"{v:.6e}" if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
                json.dump(res, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
