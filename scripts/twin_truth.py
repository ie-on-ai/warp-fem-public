"""Truth FEM (N given, aligned) at the protocol's truth values for every design and measurement temperature, with the
adjoint Jacobian of W with respect to all 8 theta entries. Noise-free W here; measurements = W + sigma * noise elsewhere.
Usage: .venv/bin/python scripts/twin_truth.py OUT.json N
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc


def main():
    out, n = sys.argv[1], int(sys.argv[2])
    tc.init()
    th = tc.theta_of(tc.TRUTH)
    res = dict(n=n, truth=tc.TRUTH.tolist(), theta=th.tolist(), designs=tc.ALL_DESIGNS, temps=tc.TEMPS, rows=[])
    for di, des in enumerate(tc.ALL_DESIGNS):
        st = tc.make_solver(des, n=n)
        for T in tc.TEMPS:
            t0 = time.perf_counter()
            r = tc.evaluate(st, T, th, grad=True)
            over = des[0] - tc.cw.BUMP - des[1]
            row = dict(design=di, emc=des[0], die=des[1], T=T, W=r["W"], ptp=r["ptp"], rel_residual=r["rel_residual"],
                       grad=r["grad"].tolist(), s=time.perf_counter() - t0)
            res["rows"].append(row)
            print(f"design {di} {des} T={T}: W={r['W']:+.6f} ptp={r['ptp']:.6f} ({time.perf_counter() - t0:.1f} s)", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
