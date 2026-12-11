"""Campaign 12: model runs of the joint designs (inputs only; no outcome channel is read here).

  .venv/bin/python scripts/joint12_run.py run <id>      id = P, A000..A063, B000..B063 (scripts/joint12_design.py)
        level 3, comparison period, uncalibrated, as 11's primary.  Prints and asserts the run's P, writes the series to
        results/12/private/runs/pred-<id>.npz and aggregates (model only) to results/12/runs/pred-<id>.json.
  .venv/bin/python scripts/joint12_run.py repro         reproduce 11's stored primary and two one-at-a-time variants
        (Rp-hi, fscale-lo) from results/11/private/runs/pred-cmp-*.npz to <= 1e-9 in Tret and Q (NaN pattern equal).
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402
import joint12_design as jd  # noqa: E402

ROOT = fd.ROOT
PRIV12 = os.path.join(ROOT, "results", "12", "private", "runs")
RUNS12 = os.path.join(ROOT, "results", "12", "runs")
LEVEL, PERIOD = 3, "comp"


def run_one(inp, P, extra):
    r = fcmp.run_model(inp, P, LEVEL, PERIOD, check_energy=False, **extra)
    return r


def cmd_run(sid):
    P, extra = jd.settings_P(sid)
    jd.check_ranges(sid, P, extra)
    ov = {k: v for k, v in P.items() if v != fc.DEFAULTS[k]}
    print("P", sid, "overrides", json.dumps(ov, sort_keys=True), "extra", json.dumps(extra, sort_keys=True))
    assert P["N"] == 64 and P["dt_min"] == 2.5 and not P["shift"] and P["pipes"], "numerical settings must stay at 11's primary"
    fc.init_warp()
    inp = fd.load_inputs()
    t0 = time.time()
    r = run_one(inp, P, extra)
    wall = time.time() - t0
    os.makedirs(PRIV12, exist_ok=True)
    os.makedirs(RUNS12, exist_ok=True)
    np.savez(os.path.join(PRIV12, "pred-%s.npz" % sid), t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"], qup=r["qup"])
    q = fcmp.quantities(inp, dict(t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"]), PERIOD)
    summ = dict(id=sid, level=LEVEL, period=PERIOD, nodes=r["nodes"], P_overrides=ov, extra=extra, wall_s=wall,
                heat_total_kWh=float(sum(q["heat_day_kWh"])), n_ret={c: len(v["T"]) for c, v in q["ret"].items()})
    json.dump(summ, open(os.path.join(RUNS12, "pred-%s.json" % sid), "w"), indent=1)
    print("done", sid, "wall %.0fs" % wall, "heat_total_kWh %.3f" % summ["heat_total_kWh"])


def cmd_repro():
    fc.init_warp()
    inp = fd.load_inputs()
    cases = [("primary", {}), ("Rp-hi", None), ("fscale-lo", None)]
    worst = 0.0
    for name, _ in cases:
        P = dict(fc.DEFAULTS)
        extra = dict(fscale=1.0, dtsup=0.0)
        if name != "primary":
            ov = fcmp.VARIANTS[name]
            for k, v in ov.items():
                if k == "_fscale":
                    extra["fscale"] = v
                else:
                    P[k] = v
        t0 = time.time()
        r = run_one(inp, P, extra)
        z = np.load(os.path.join(fcmp.PRUNS, "pred-cmp-%s.npz" % name))
        assert np.array_equal(r["t"], z["t"]), name
        for key in ("Tret", "Q"):
            a, b = r[key], z[key]
            assert np.array_equal(np.isnan(a), np.isnan(b)), (name, key, "NaN pattern")
            d = float(np.nanmax(np.abs(a - b)))
            worst = max(worst, d)
            print("repro %-10s %-5s max|diff| %.3e  (n=%d, wall %.0fs)" % (name, key, d, a.size, time.time() - t0))
            assert d <= 1e-9, (name, key, d)
    print("done repro worst %.3e (<= 1e-9)" % worst)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        cmd_run(sys.argv[2])
    elif sys.argv[1] == "repro":
        cmd_repro()
    else:
        raise SystemExit("modes: run <id> | repro")
