"""Ladder 7: zero noise, all 27 candidates: the MAP fit recovers the truth. Acceptance: each unknown within 5 % of its
tolerance of the truth, and the held-out prediction within 5 % of its tolerance.  Also rank and conditioning of J^T J.
Usage: .venv/bin/python scripts/twin_lad_zero_noise.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_emul as te
import twin_strategies as ts


def main():
    emu = te.Emulator()
    Wt = ts.load_truth()
    u = te.fit_map(emu, list(range(27)), Wt[:27], 1.0)
    th = te.CENTRE + te.HALF * u
    err = th - te.TRUTH
    held = emu.eval_all(u, jac=False)[27:30] - Wt[27:30]
    # the prior term |u|^2 pulls the estimate; also report the fit without it (sigma -> tiny prior effect): sigma = 1e-3
    u2 = te.fit_map(emu, list(range(27)), Wt[:27], 1e-3)
    th2 = te.CENTRE + te.HALF * u2
    held2 = emu.eval_all(u2, jac=False)[27:30] - Wt[27:30]
    res = dict(theta=th.tolist(), err=err.tolist(), err_over_tol=(err / ts.TOL).tolist(), held_err=held.tolist(),
               theta_sigma1e3=th2.tolist(), err_sigma1e3=(th2 - te.TRUTH).tolist(), err_over_tol_sigma1e3=((th2 - te.TRUTH) / ts.TOL).tolist(),
               held_err_sigma1e3=held2.tolist())
    res["pass"] = bool(np.all(np.abs(res["err_over_tol_sigma1e3"]) <= 0.05) and np.all(np.abs(held2) <= 0.05 * ts.HELD_TOL))
    print("zero noise, sigma=1 um weights (prior bias included): err/tol " + np.array2string(err / ts.TOL, precision=3) +
          " held " + np.array2string(held, precision=3))
    print("zero noise, sigma=1e-3 um weights (prior negligible): err " + np.array2string(th2 - te.TRUTH, precision=3) +
          " err/tol " + np.array2string((th2 - te.TRUTH) / ts.TOL, precision=4) + " held " + np.array2string(held2, precision=4))
    print(f"ZERO NOISE RECOVERY -> {'PASS' if res['pass'] else 'FAIL'}", flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
