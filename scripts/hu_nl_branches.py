"""Post-hoc diagnostic for results/06 (asked by nothing in the protocol; added after the free runs showed a
cylinder bent along the 700 mm side while the measured step-5 shape has L ~ D): does a second stable
state exist at the 25 C steps, a cylinder bent along the 600 mm side (x)? Quarter model, reporting mesh.
At each measured step of the free path, Newton from a guess w = (Kx x^2 + Ky y^2)/2 with
Kx = (1 + 0.22) kappa_lin, Ky = 0 (u = -Kx^2 x^3/6, the inextensional cylinder) at the frozen layer state;
if it converges to a state with zero negative pivots and |L| > |S|, it is a second stable branch; the
four gravity/support cases are then run on it as on the main branch.
Usage: python scripts/hu_nl_branches.py OUT.json [h=10]"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu
import hu_nl_plate as nl
import hu_nl_run as run


KLIN = {r["step"]: r["kappa_lin_per_m"] for r in json.load(open(
    str(_REPO / "results/06/laminate.json")))["rows"] if r["region"] == "outside"}


def main():
    out = sys.argv[1]
    h = float(sys.argv[2].split("=")[1]) if len(sys.argv) > 2 else 10.0
    sc = hu.scenario_process("P")
    p = nl.Plate(h=h, full=False)
    p.set_fixed(p.bc_symmetry())
    m = nl.Model(p, sc=sc)
    res, lines = {}, []

    def log(s):
        print(s, flush=True); lines.append(s)

    def on_stage(name, q, T):
        if name not in ("step2", "step3", "step4", "step5"):
            return
        main_meas = m.measures(q)
        # small-deflection curvature of this step's stack (results/06/laminate.json, outside the regions), 1/mm
        k_lin = KLIN[int(name[-1])] * 1e-3
        r = {"main": {k: main_meas[k] for k in ("L", "S", "D", "Kx_fit", "Ky_fit")}}
        X = np.repeat(p.xs, p.ny + 1)
        Y = np.tile(p.ys, p.nx + 1)
        for label, (kx, ky) in (("x-cylinder", (1.22 * k_lin, 0.0)), ("x-cylinder-b", (1.0 * k_lin, -0.1 * k_lin))):
            g = q.copy()
            g[8::12] = 0.5 * (kx * X**2 + ky * Y**2); g[9::12] = kx * X; g[10::12] = ky * Y; g[11::12] = 0.0
            g[0::12] = q[0::12] - kx**2 * X**3 / 6; g[1::12] = q[1::12] - kx**2 * X**2 / 2
            g[4::12] = q[4::12] - ky**2 * Y**3 / 6; g[6::12] = q[6::12] - ky**2 * Y**2 / 2
            t0 = time.perf_counter()
            qn, its, ok, _ = m.newton(g, T, maxit=200)
            if not ok:
                log(f"  {name} {label}: Newton did not converge ({its} its)")
                r[label] = dict(converged=False)
                continue
            rr, K, en, s = m.assemble(qn, T)
            neg = m.inertia(m.factor(K)[0])[0]
            r0, K0, en0, s0 = m.assemble(q, T)
            meas = m.measures(qn)
            same = abs(meas["D"] - main_meas["D"]) < 1e-3 * abs(main_meas["D"]) and abs(meas["L"] - main_meas["L"]) < 1e-3 * abs(main_meas["S"])
            d = dict(converged=True, neg=neg, energy=en, energy_main=en0, same_as_main=bool(same), its=its,
                     **{k: meas[k] for k in ("L", "S", "D", "Kx_fit", "Ky_fit", "w_over_h")})
            log(f"  {name} {label}: L {meas['L']:+.1f} S {meas['S']:+.1f} D {meas['D']:+.1f} um, fit Kx {meas['Kx_fit']:+.4f} "
                f"Ky {meas['Ky_fit']:+.4f} 1/m, neg {neg}, energy {en:.6e} vs main {en0:.6e} N mm, same as main: {same} "
                f"({its} its, {time.perf_counter() - t0:.0f} s)")
            if neg == 0 and not same:
                d["supports"] = {}
                for case in ("flat-up", "flat-down", "pins-up", "pins-down"):
                    try:
                        sm, _ = run.supported(m, qn, T, case, 1.0, log)
                        d["supports"][case] = {k: sm[k] for k in ("L", "S", "D", "ptp", "neg")}
                    except RuntimeError as ex:
                        d["supports"][case] = dict(error=str(ex))
                r[label] = d
                break
            r[label] = d
        res[name] = r
        json.dump(dict(h=h, branches=res, log=lines), open(out, "w"), indent=1)
    nl.run_path(m, log=log, eig_at_stages=False, on_stage=on_stage)
    json.dump(dict(h=h, branches=res, log=lines), open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
