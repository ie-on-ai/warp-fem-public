"""One run of the nonlinear solid (scripts/chen_nls_core.py) along 05's history P; writes
results/08/runs/<tag>.json (+ .npz with the displacement fields and the face profiles of every record).

Usage: python scripts/chen_nls_run.py TAG key=value ...
  mode=el|ve          [ve]
  n=16                O-grid elements along the inner square side
  ncool=120           VE steps per 3-h cooling
  dTmax=10            EL temperature substep (C)
  nel_mould=1         elements per mould row (through-thickness check: 2)
  alpha_scale=1       multiplies every CTE (small-load check: 1e-3)
  linear=0            1: run 05's linear solver instead (same mesh, same CTE scaling), for the small-load check
  lag=0               1: tangent assembled once per step (chord) instead of every iteration
  stab_every=5        inertia check every k-th accepted step (EL: every substep when 1)
"""
import json
import sys
import time
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf
import chen_nls_core as nc

OUT = _REPO / "results/08/runs"


def parse(argv):
    return dict(a.split("=", 1) for a in argv)


def main():
    tag = sys.argv[1]
    kv = parse(sys.argv[2:])
    mode = kv.get("mode", "ve")
    n = int(kv.get("n", 16))
    ncool = int(kv.get("ncool", 120))
    dTmax = float(kv.get("dTmax", 10.0))
    nel_mould = int(kv.get("nel_mould", 1))
    asc = float(kv.get("alpha_scale", 1.0))
    linear = kv.get("linear", "0") == "1"
    lag = kv.get("lag", "0") == "1"
    stab_every = int(kv.get("stab_every", 1 if mode == "el" else 5))
    ve = mode == "ve"
    pk = {}
    if asc != 1.0:
        for k, d in cf.MAT0.items():
            d["a"] *= asc
            if "a2" in d:
                d["a2"] *= asc
        pk.update(a_emc1=cf.MAT0["emc"]["a"], a_emc2=cf.MAT0["emc"]["a2"])
    p = cf.Params(**pk)
    cf.init_warp()
    t0 = time.perf_counter()
    ev = cf.history_P(ve=ve, n_cool=ncool)
    if linear:
        model, _ = cf.wafer_model(p, n=n, ve=ve, nel_mould=nel_mould)
        sol = cf.Solver(model)
        run = sol.run(ev, keep_fields=False)
        recs = {k: dict(W=float(np.sign(v["W"]) * v["ptp_z0"]) if "ptp_z0" in v else v["W"], ptp=v["ptp"]) for k, v in run["records"].items()}
        res = dict(tag=tag, mode=mode, n=n, linear=True, alpha_scale=asc, records=recs, run_s=time.perf_counter() - t0)
        OUT.mkdir(parents=True, exist_ok=True)
        json.dump(res, open(OUT / f"{tag}.json", "w"), indent=1)
        print(tag, {k: round(v["ptp"], 8) for k, v in recs.items() if k.startswith("step")}, flush=True)
        return
    model, phi = nc.nl_wafer_model(p, n=n, ve=ve, nel_mould=nel_mould)
    t_setup = time.perf_counter() - t0
    print(f"{tag}: n={n} dofs={model.dofs} free={len(model.free)} nqp={model.nqp} setup {t_setup:.0f}s", flush=True)
    sol = nc.NLSolver(model, dTmax=dTmax, stab_every=stab_every, lag=lag, log=lambda s: print(s, flush=True))
    t0 = time.perf_counter()
    run = sol.run(ev, keep=True)
    t_run = time.perf_counter() - t0
    res = dict(tag=tag, mode=mode, n=n, ncool=ncool, dTmax=dTmax, nel_mould=nel_mould, alpha_scale=asc, lag=lag,
               records=run["records"], births=run["births"], stab=run["stab"], timings=run["timings"],
               counts=run["counts"], meta={k: v for k, v in model.meta.items() if k != "zb"}, zb=model.meta["zb"],
               setup_s=t_setup, run_s=t_run,
               conv=[dict(T=c["T"], t=c["t"], rn=c["rn"], dn=c["dn"]) for c in sol.conv_log])
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(OUT / f"{tag}.json", "w"), indent=1)
    arrs = {"nodes": model.nodes}
    for k, xv in run["fields"].items():
        arrs[f"x_{k}"] = xv
        for pk_, pv in run["profiles"][k].items():
            arrs[f"p_{k}_{pk_}"] = pv
    np.savez_compressed(OUT / f"{tag}.npz", **arrs)
    line = " ".join(f"{k}: W={v['W']:+.6f}" for k, v in run["records"].items() if k.startswith("step"))
    print(f"{tag} [{mode} n={n} dofs={model.dofs} {t_run:.0f}s] {line}", flush=True)


if __name__ == "__main__":
    main()
