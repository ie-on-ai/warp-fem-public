"""Campaign 11 convergence study of the compared quantities on the CHECK period (model only; input channels only).

usage: floor_ladder.py <out.json>
Studies, each one parameter refined with the others at the primary values (level 3, N = 32, dt = 5 min: the ladder baseline, not the protocol primary of N = 64, dt = 2.5 min):
  mesh  levels 1..4 (section mesh; h halves per level), water cells N = 8, 16, 32, 64, time step 10, 5, 2.5, 1.25 min.
Quantities (check period 2018-12-27 .. 2019-01-03): living heat (kWh), mean return temperature of the steady-flow
intervals (pooled C1..C3, K) and mean downward flux (W/m2). Observed order from the three finest, Richardson estimate.
"""
import json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc, floor_data as fd, floor_compare as cmp


def qty(inp, P, level):
    r = cmp.run_model(inp, P, level, "check", check_energy=True)
    q = cmp.quantities(inp, dict(t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"]), "check")
    Tr = np.concatenate([np.array(v["T"]) for v in q["ret"].values()])
    return dict(heat=float(sum(q["heat_day_kWh"])), Tret=float(Tr.mean()), n_ret=int(len(Tr)),
                qdown=float(np.nanmean(q["flux_day"])), resid=float(r["resid"].max()), nodes=int(r["nodes"]))


def analyse(vals, key, ratio=2.0):
    v = [x[key] for x in vals]
    e1, e2 = v[-2] - v[-3], v[-1] - v[-2]
    p = math.log(abs(e1 / e2), ratio) if e1 != 0 and e2 != 0 else None
    rich = v[-1] + e2 / (ratio ** p - 1) if p else None
    return dict(values=v, diffs=[v[i + 1] - v[i] for i in range(len(v) - 1)], order=p, richardson=rich,
                last_change_rel=abs(e2) / abs(v[-1]))


if __name__ == "__main__":
    fc.init_warp()
    inp = fd.load_inputs()
    out = {}
    t0 = time.time()
    studies = {
        "mesh": [(dict(), lv) for lv in (1, 2, 3, 4)],
        "cells": [(dict(N=n), 3) for n in (8, 16, 32, 64)],
        "dt": [(dict(dt_min=d), 3) for d in (10.0, 5.0, 2.5, 1.25)],
    }
    for name, runs in studies.items():
        vals = []
        for ov, lv in runs:
            P = dict(fc.DEFAULTS)
            P.update(N=32, dt_min=5.0)
            P.update(ov)
            q = qty(inp, P, lv)
            q["setting"] = dict(ov, level=lv)
            vals.append(q)
            print(name, q, flush=True)
        out[name] = dict(rows=vals, **{k: analyse(vals, k) for k in ("heat", "Tret", "qdown")})
    out["seconds"] = time.time() - t0
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print("done ladder", {n: {k: (round(out[n][k]["order"], 2) if out[n][k]["order"] else None) for k in ("heat", "Tret", "qdown")} for n in studies})
