"""Emulator acceptance (protocol): FEM + Warp adjoint at off-grid points against the emulator, W and the Jacobian.
12 points drawn with default_rng(77) uniformly in the prior box (all four unknowns), designs 0, 5 and the held-out one (9),
three temperatures: 108 adjoint passes. Acceptance: max |dW| <= 0.02 um; per Jacobian column max |dJ| <= 1e-3 x max |J|.
Usage: .venv/bin/python scripts/twin_emu_check.py OUT.json N
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc
import twin_emul as te


def main():
    out, n = sys.argv[1], int(sys.argv[2])
    tc.init()
    emu = te.Emulator(n=n)
    rng = np.random.default_rng(77)
    pts = te.PRIOR_LO + (te.PRIOR_HI - te.PRIOR_LO) * rng.random((12, 4))
    res = dict(n=n, points=pts.tolist(), rows=[], accept_W=0.02, accept_J=1e-3)
    for di in (0, 5, 9):
        st = tc.make_solver(tc.ALL_DESIGNS[di], n=n)
        for p in pts:
            u = (p - te.CENTRE) / te.HALF
            Wm, Jm = emu.eval_all(u)
            for ti, T in enumerate(tc.TEMPS):
                r = tc.evaluate(st, T, tc.theta_of(p), grad=True)
                g = r["grad"][tc.UNK] * te.HALF                       # dW/du from the adjoint
                k = 3 * di + ti
                res["rows"].append(dict(design=di, T=T, theta=p.tolist(), W_fem=r["W"], W_emu=float(Wm[k]), dW=float(Wm[k] - r["W"]),
                                        J_adj=g.tolist(), J_emu=Jm[k].tolist()))
        print(f"design {di} done; max |dW| so far {max(abs(r['dW']) for r in res['rows']):.3e} um", flush=True)
        json.dump(res, open(out, "w"), indent=1)
    dW = np.array([r["dW"] for r in res["rows"]])
    Ja = np.array([r["J_adj"] for r in res["rows"]]); Je = np.array([r["J_emu"] for r in res["rows"]])
    colrel = (np.abs(Je - Ja).max(0) / np.abs(Ja).max(0))
    res.update(max_abs_dW=float(np.abs(dW).max()), rms_dW=float(np.sqrt((dW**2).mean())), J_col_rel=colrel.tolist(),
               passed=bool(np.abs(dW).max() <= 0.02 and np.all(colrel <= 1e-3)))
    json.dump(res, open(out, "w"), indent=1)
    print(f"EMULATOR CHECK max|dW| {res['max_abs_dW']:.3e} um (rms {res['rms_dW']:.2e}); Jacobian column rel err "
          f"{np.array2string(colrel, precision=2)} -> {'PASS' if res['passed'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
