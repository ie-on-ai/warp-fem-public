"""Emulator nodes for one design: Warp adjoint passes at a Chebyshev-Lobatto grid in (EMC modulus scale, T_bond),
all three measurement temperatures, at (EMC CTE scale = 1, s = 0). W is exactly linear in (cte, s):
W = A + B cte + C s with B = dW/dcte, C = dW/ds (adjoint), A = W(1, 0) - B.
Usage: .venv/bin/python scripts/twin_emu_nodes.py OUT.json N DESIGN_IDX NNODE
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc


def lobatto(lo, hi, n):
    k = np.arange(n)
    return 0.5 * (lo + hi) - 0.5 * (hi - lo) * np.cos(np.pi * k / (n - 1))


def main():
    out, n, di, nn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    tc.init()
    st = tc.make_solver(tc.ALL_DESIGNS[di], n=n)
    u1 = lobatto(tc.PRIOR_LO[1], tc.PRIOR_HI[1], nn)
    tb = lobatto(tc.PRIOR_LO[2], tc.PRIOR_HI[2], nn)
    res = dict(n=n, design=di, dims=tc.ALL_DESIGNS[di], nn=nn, u1=u1.tolist(), tb=tb.tolist(), temps=tc.TEMPS, nodes=[])
    t00 = time.perf_counter()
    for i, a in enumerate(u1):
        for j, b in enumerate(tb):
            for T in tc.TEMPS:
                th = tc.theta_of([1.0, a, b, 0.0])
                r = tc.evaluate(st, T, th, grad=True)
                g = r["grad"]
                res["nodes"].append(dict(i=i, j=j, T=T, W=r["W"], ptp=r["ptp"], B=g[0], C=g[7], dW_du1=g[1], dW_dTb=g[6],
                                         rel_residual=r["rel_residual"]))
        print(f"design {di} node row {i + 1}/{nn} done, {time.perf_counter() - t00:.0f} s", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)
    print(f"design {di} emulator nodes complete: {len(res['nodes'])} adjoint passes, {time.perf_counter() - t00:.0f} s", flush=True)


if __name__ == "__main__":
    main()
