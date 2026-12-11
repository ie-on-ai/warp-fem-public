"""Ladder 6: W is exactly linear in (EMC CTE scale, s) given the other unknowns, W = A + B cte + C s, with B and C
from one adjoint pass at (1, 0). Also the kernel equivalence at 25 C: shrinkage s = d x E25 equals a CTE scale 1 + d, with
E25 = 1e-6 x (integral of the EMC CTE curve 175 -> 25 C). TV1, N = 8, at (EMC modulus 0.95, T_bond 208 C).
Acceptance: relative difference <= 1e-8.
Usage: .venv/bin/python scripts/twin_lad_linear.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc


def main():
    tc.init()
    st = tc.make_solver(tc.DESIGNS[0], n=8)
    res = dict(accept=1e-8, rows=[])
    u1, tb = 0.95, 208.0
    xs, ys = tc.cw.CTE["emc"]
    E25 = 1e-6 * float(np.sum(0.5 * (np.array(ys[:-1]) + np.array(ys[1:])) * np.diff(xs)))   # exact: piecewise-linear, 25..175 are table nodes
    for T in tc.TEMPS:
        r0 = tc.evaluate(st, T, tc.theta_of([1.0, u1, tb, 0.0]), grad=True)
        B, C = r0["grad"][0], r0["grad"][7]
        A = r0["W"] - B
        for cte, s in ((1.2, 4.0e-4), (0.8, 5.5e-4)):
            Wd = tc.evaluate(st, T, tc.theta_of([cte, u1, tb, s]))["W"]
            Wl = A + B * cte + C * s
            res["rows"].append(dict(kind="linear", T=T, cte=cte, s=s, W_direct=Wd, W_linear=Wl, rel=(Wl - Wd) / Wd))
            print(f"T={T} cte={cte} s={s:.1e}: direct {Wd:.10f} linear {Wl:.10f} rel {(Wl - Wd) / Wd:+.2e}", flush=True)
    d = 0.10
    a = tc.evaluate(st, 25, tc.theta_of([1.0 + d, u1, tb, 0.0]))["W"]
    b = tc.evaluate(st, 25, tc.theta_of([1.0, u1, tb, d * E25]))["W"]
    res["rows"].append(dict(kind="equivalence_25C", E25=E25, W_cte=a, W_shrink=b, rel=(b - a) / a))
    print(f"25 C equivalence: E25={E25:.6e}; W(cte 1.1) {a:.10f}  W(s=0.1*E25) {b:.10f} rel {(b - a) / a:+.2e}", flush=True)
    worst = max(abs(r["rel"]) for r in res["rows"])
    res["worst"] = worst; res["pass"] = bool(worst <= res["accept"])
    json.dump(res, open(sys.argv[1], "w"), indent=1)
    print(f"LINEARITY worst {worst:.2e} (accept {res['accept']:.0e}) -> {'PASS' if res['pass'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
