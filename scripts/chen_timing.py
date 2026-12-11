"""Cost of one viscoelastic staged wafer run (before the protocol; prints cost only, no warpage).

Uses a laterally uniform laminate (populated fraction 0.8 everywhere), not the protocol model, so that no
comparison quantity is computed before results/05-protocol.md is fixed.
Usage: python scripts/chen_timing.py OUT.json n n_cool
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import chen_fowlp as cf


def main():
    out, n, nc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    cf.init_warp()
    p = cf.Params()
    t0 = time.perf_counter()
    model, _ = cf.wafer_model(p, n=n, ve=True, uniform_phi=0.8)
    t_setup = time.perf_counter() - t0
    sol = cf.Solver(model)
    t0 = time.perf_counter()
    run = sol.run(cf.history_P(ve=True, n_cool=nc))
    t_run = time.perf_counter() - t0
    res = dict(n=n, n_cool=nc, dofs=model.dofs, nqp=model.nqp, setup_s=t_setup, run_s=t_run, timings=run["timings"],
               counts=run["counts"], residuals={k: v["rel_residual"] for k, v in run["records"].items()})
    print(json.dumps(res), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
