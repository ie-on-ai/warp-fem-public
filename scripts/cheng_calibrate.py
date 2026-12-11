"""Step 5: gradient-based least-squares calibration of two inputs with a hold-out test.

Follows results/03-protocol.md exactly (written and time-stamped before the first run of this script):
  * model: warp staged quarter model, 'aligned' mesh N=12, one Q2 element per slab, inputs of
    scripts/cheng_warp.py; all other parameters at their read/assumed values;
  * fitted parameters and bounds: as given on the command line, which must match the protocol;
  * objective: r_i = W_i(theta) - W_measured,i in um, i over the two fitted test vehicles, equal weights;
  * solver: scipy.optimize.least_squares, method 'trf', start at the read values (scale 1),
    Jacobian from the tape + adjoint gradients (one forward + one adjoint pass per vehicle);
  * then a forward prediction of the held-out vehicle with the fitted values.
Usage: python scripts/cheng_calibrate.py OUT.json SPLIT P1,P2 LO HI
  SPLIT 'A': fit TV1, TV2, predict TV3.  SPLIT 'B': fit TV2, TV3, predict TV1.
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy.optimize import least_squares

import cheng_warp as cw

MESH = dict(n=12, mode="aligned", nz_per_slab=1)
SPLITS = dict(A=(("TV1", "TV2"), "TV3"), B=(("TV2", "TV3"), "TV1"))


def main():
    out, split, pnames, lo, hi = sys.argv[1], sys.argv[2], sys.argv[3].split(","), float(sys.argv[4]), float(sys.argv[5])
    fit_tvs, hold = SPLITS[split]
    idx = [cw.PARAMS.index(p) for p in pnames]
    x_read = cw.THETA0[idx]
    lb, ub = x_read * lo, x_read * hi
    cw.init_warp()
    t_start = time.perf_counter()
    solvers = {tv: cw.Staged(cw.build_package(cw.TV[tv], **MESH)) for tv in ("TV1", "TV2", "TV3")}
    meas = cw.PAPER["measured"]
    cache, log = {}, []

    def theta_of(x):
        th = cw.THETA0.copy()
        th[idx] = x
        return th

    def evaluate(x):
        key = tuple(np.round(x, 15))
        if key not in cache:
            t0 = time.perf_counter()
            Ws, J, ptps = [], [], []
            for tv in fit_tvs:
                r = solvers[tv].run(theta_of(x), grad=True, need=("S4",))
                # protocol: W = w(centre) - w(corner); the bottom peak-to-valley is logged next to it
                # (attempt 1 asserted they were equal and aborted at the first trial step)
                Ws.append(r["W"]); J.append(r["grad"][idx]); ptps.append(r["stages"]["S4"]["ptp"])
            cache[key] = (np.array(Ws), np.array(J))
            res = np.array(Ws) - np.array([meas[tv] for tv in fit_tvs])
            same = [bool(abs(p_ - abs(w_)) < 1e-9 * max(abs(w_), 1e-12)) for p_, w_ in zip(ptps, Ws)]
            log.append(dict(x=x.tolist(), W=Ws, ptp=ptps, ptp_equals_absW=same, residual_um=res.tolist(),
                            jac=np.array(J).tolist(), s=time.perf_counter() - t0))
            print(f"   eval {len(log):2d}: x = {np.array2string(x, precision=10)}  W = {np.array2string(np.array(Ws), precision=4)}  "
                  f"ptp = {np.array2string(np.array(ptps), precision=4)}  r = {np.array2string(res, precision=4)} um  "
                  f"({time.perf_counter() - t0:.1f} s)", flush=True)
        return cache[key]

    fun = lambda x: evaluate(x)[0] - np.array([meas[tv] for tv in fit_tvs])
    jac = lambda x: evaluate(x)[1]
    print(f"== split {split}: fit {fit_tvs} -> predict {hold}; parameters {pnames}, read values {x_read}, bounds {lb} .. {ub}", flush=True)
    sol = least_squares(fun, x_read.copy(), jac=jac, bounds=(lb, ub), method="trf", ftol=1e-10, xtol=1e-10, gtol=1e-10,
                        max_nfev=30)
    x = sol.x
    Wfit, Jfit = evaluate(x)
    at_bound = [bool(min(abs(x[k] - lb[k]), abs(x[k] - ub[k])) <= 1e-3 * abs(x_read[k])) for k in range(len(x))]
    # condition number of the Jacobian in relative units, (theta/W) dW/dtheta
    Jrel = Jfit * x[None, :] / Wfit[:, None]
    cond = float(np.linalg.cond(Jrel))
    # forward predictions: calibrated and uncalibrated, every vehicle
    pred, base = {}, {}
    pred_ptp = {}
    for tv in ("TV1", "TV2", "TV3"):
        rr = solvers[tv].run(theta_of(x), need=("S4",))
        pred[tv], pred_ptp[tv] = rr["W"], rr["stages"]["S4"]["ptp"]
        base[tv] = solvers[tv].run(cw.THETA0, need=("S4",))["W"]
    err = lambda w, tv: w - meas[tv]
    summary = dict(
        split=split, fit=fit_tvs, hold_out=hold, params=pnames, read_values=x_read.tolist(), bounds=[lb.tolist(), ub.tolist()],
        mesh=MESH, fitted=x.tolist(), fitted_rel_to_read=(x / x_read).tolist(), at_bound=at_bound,
        status=int(sol.status), message=sol.message, nfev=int(sol.nfev), njev=int(sol.njev) if sol.njev is not None else None,
        fit_residuals_um={tv: float(Wfit[i] - meas[tv]) for i, tv in enumerate(fit_tvs)},
        jacobian_rel=Jrel.tolist(), jacobian_rel_cond=cond,
        predicted_calibrated=pred, predicted_calibrated_ptp=pred_ptp, predicted_uncalibrated=base, measured=meas,
        hold_out_error_um=dict(calibrated=err(pred[hold], hold), uncalibrated=err(base[hold], hold),
                               paper_fem_elastic=err(cw.PAPER["fem_elastic"][hold], hold),
                               paper_fem_visco=err(cw.PAPER["fem_visco"][hold], hold)),
        hold_out_rel_error={k: v / meas[hold] for k, v in dict(calibrated=err(pred[hold], hold), uncalibrated=err(base[hold], hold),
                                                                paper_fem_elastic=err(cw.PAPER["fem_elastic"][hold], hold),
                                                                paper_fem_visco=err(cw.PAPER["fem_visco"][hold], hold)).items()},
        evals=log, wall_s=time.perf_counter() - t_start)
    print(json.dumps({k: summary[k] for k in ("fitted", "at_bound", "fit_residuals_um", "jacobian_rel_cond", "predicted_calibrated",
                                              "predicted_calibrated_ptp",
                                              "hold_out_error_um", "nfev", "message", "wall_s")}, indent=1), flush=True)
    with open(out, "w") as fh:
        json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main()
