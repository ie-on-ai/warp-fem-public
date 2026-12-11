"""Campaign 15 part C: verification ladder (check runs, declared not blind; results in results/15C/ladder/).

  .venv/bin/python scripts/uq15c_verify.py repro       reproduce 11's stored primary through the uq15c wrapper (series and items, <= 1e-6 relative) and
                                                        three stored one-at-a-time settings (Rp-hi, Rtop-hi, fscale-lo) by the wrapper's end runs;
                                                        finite-difference slope of the heat total against Rp from the stored Rp-lo / Rp-hi runs and from
                                                        the wrapper, plus a small-step slope (+-1 %) for the curvature
  .venv/bin/python scripts/uq15c_verify.py asserts     the wrapper's assertions reject a wrong vector (wrong end, outside the interval, unknown input, extra input)
  .venv/bin/python scripts/uq15c_verify.py synthetic   the whole analysis (planner outputs, corners, vertices, report) on synthetic run records in a scratch directory
Stored files named in the output: results/11/private/runs/pred-cmp-primary.npz (+ -Rp-hi, -Rp-lo, -Rtop-hi, -fscale-lo), results/11/private/runs-json/eval-cmp-primary.json,
results/11/s2-window-check.json.
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = str(_REPO)
LAD = os.path.join(ROOT, "results", "15C", "ladder")


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def repro():
    import floor_compare as fcmp
    import floor_data as fd
    import uq15c_model as M
    import uq15c_quant as Q
    os.makedirs(LAD, exist_ok=True)
    inp = fd.load_inputs()
    out, worst = {}, 0.0

    def stored_q(name):
        z = np.load(os.path.join(fd.PRIV, "runs", f"pred-cmp-{name}.npz"))
        return Q.quantities_from_series(inp, dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"]))[0], z

    cases = [("primary", {}, "nominal"), ("Rp-hi", {"Rp": 0.245}, "end-Rp-hi"), ("Rp-lo", {"Rp": 0.115}, "end-Rp-lo"), ("Rtop-hi", {"Rtop": 0.12}, "end-Rtop-hi"),
             ("fscale-lo", {"flow_gain": 0.95}, "end-flow_gain-lo")]
    runs = {}
    for name, x, kind in cases:
        t0 = time.time()
        res = M.run(x, kind, save_series=os.path.join(LAD, f"series-{name}.npz"))
        sq, z = stored_q(name)
        d = max(rel(res["q"][q], sq[q]) for q in Q.QNAMES)
        zz = np.load(os.path.join(LAD, f"series-{name}.npz"))
        ds = max(float(np.nanmax(np.abs(zz[k] - z[k]))) for k in ("Q", "Tret", "qdown"))
        worst = max(worst, d)
        out[name] = dict(max_rel_diff_19_quantities=d, max_abs_diff_series=ds, stored="results/11/private/runs/pred-cmp-%s.npz" % name, overrides=res["overrides"], extra=res["extra"], wall_s=res["wall_s"])
        runs[name] = res["q"]
        print(f"repro {name:10s} max rel diff of the 19 quantities {d:.2e}, max abs diff of the series {ds:.2e}  ({time.time() - t0:.0f} s)", flush=True)
        assert d <= 1e-6, (name, d)
    # items of 11's primary from the wrapper's run
    ev = json.load(open(os.path.join(fd.PRIV, "runs-json", "eval-cmp-primary.json")))["items"]
    chk = json.load(open(os.path.join(ROOT, "results", "11", "s2-window-check.json")))["settings"]["primary"]["protocol"]
    z = np.load(os.path.join(LAD, "series-primary.npz"))
    ser = dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"])
    qm = fcmp.quantities(inp, ser, "comp")
    ms = fcmp.restrict(fcmp.measured_series("comp"), ser["t"])
    qs = fcmp.quantities(inp, ms, "comp")
    it = fcmp.evaluate_items(qm, qs)
    checks = {
        "P1 total ratio": (it["P1_heat"]["total_ratio"], ev["P1_heat"]["total_ratio"]),
        "P2 median (K)": (it["P2_return"]["median"], ev["P2_return"]["median"]),
        "P2 p90 (K)": (it["P2_return"]["p90_abs"], ev["P2_return"]["p90_abs"]),
        "P3 mean difference (W/m2)": (it["P3_flux"]["mean_diff"], ev["P3_flux"]["mean_diff"]),
        "S2 up model mean (W)": (runs["primary"]["S2_up"], ev["S2a_up_sign"]["model_mean_W"]),
        "S2 up model mean (W), s2-window-check": (runs["primary"]["S2_up"], chk["model_up_W"]),
        "S2 down model mean (W), protocol window": (runs["primary"]["S2_down"], chk["model_down_W"]),
    }
    items = {}
    for k, (a, b) in checks.items():
        d = rel(a, b)
        items[k] = dict(ours=a, stored=b, rel_diff=d)
        worst = max(worst, d)
        print(f"repro item {k:42s} ours {a:.8g} stored {b:.8g} rel {d:.2e}")
        assert d <= 1e-6, (k, d)
    out["items_of_11_primary"] = items
    # finite-difference slope of the heat total against Rp
    sp = runs["Rp-hi"]["P1_total"] - runs["Rp-lo"]["P1_total"]
    slope_w = sp / (0.245 - 0.115)
    h = {}
    for n in ("Rp-lo", "Rp-hi"):
        qq, _ = stored_q(n)
        h[n] = qq["P1_total"]
    slope_s = (h["Rp-hi"] - h["Rp-lo"]) / (0.245 - 0.115)
    out["slope_dP1_total_dRp"] = dict(wrapper=slope_w, stored_11_runs=slope_s, rel_diff=rel(slope_w, slope_s))
    print("slope dP1_total/dRp  wrapper %.6f  stored %.6f  rel %.2e" % (slope_w, slope_s, rel(slope_w, slope_s)))
    assert rel(slope_w, slope_s) <= 1e-6
    # small-step central slope (curvature)
    pm = M.run({"Rp": 0.1485}, "check")["q"]["P1_total"]
    pp = M.run({"Rp": 0.1515}, "check")["q"]["P1_total"]
    slope_small = (pp - pm) / 0.003
    out["slope_small_step"] = dict(small=slope_small, range_secant=slope_w, rel_diff=rel(slope_small, slope_w), step="+-1 % of Rp")
    print("slope small step %.6f vs range secant %.6f (rel %.2e)" % (slope_small, slope_w, rel(slope_small, slope_w)))
    out["worst_rel_diff"] = worst
    json.dump(out, open(os.path.join(LAD, "verify-repro.json"), "w"), indent=1)
    print("done repro worst relative difference %.2e (<= 1e-6)" % worst)


def asserts():
    import uq15c_model as M
    import uq15c_inputs as I
    sp = I.specs()
    lo, hi = sp["Rp"].interval(1.0)
    bad = [("nominal", {"Rp": 0.2}), ("end-Rp-hi", {"Rp": 0.2}), ("end-Rp-hi", {"Rp": hi, "Rtop": 0.12}), ("end-Rp-lo", {"Rp": hi}),
           ("end-Rp-hi", {"Rp": hi * 1.01}), ("corner", {"Rp": 0.2}), ("check", {"Rp": 0.5}), ("end-zc_rel-lo", {"zc_rel": 0.010}),
           ("end-nonexistent-hi", {"nonexistent": 1.0}), ("vertex", {"Rp": hi}), ("sc-bogus", {}), ("whatever", {})]
    ok = [("nominal", {}), ("end-Rp-hi", {"Rp": hi}), ("end-Rp-lo", {"Rp": lo}), ("corner", {"Rp": hi}), ("check", {"Rp": 0.2})]
    res = dict(rejected=[], accepted=[])
    for kind, x in bad:
        try:
            M.assert_vector(x, kind)
        except (AssertionError, KeyError, ValueError):
            res["rejected"].append(kind)
        else:
            raise SystemExit(f"FAIL: {kind} {x} was accepted")
    for kind, x in ok:
        M.assert_vector(x, kind)
        res["accepted"].append(kind)
    # the planner's files: every end job is exactly one input at one end; every vertex sets every input at an end
    import glob
    n = 0
    for f in ("ends", "rv", "scen"):
        p = os.path.join(ROOT, "results", "15C", "jobs", f + ".jsonl")
        for line in open(p):
            j = json.loads(line)
            M.assert_vector(j["x"], j["kind"])
            n += 1
    res["job_files_asserted"] = n
    os.makedirs(LAD, exist_ok=True)
    json.dump(res, open(os.path.join(LAD, "verify-asserts.json"), "w"), indent=1)
    print("done asserts: %d wrong vectors rejected, %d right accepted, %d planned jobs asserted" % (len(res["rejected"]), len(res["accepted"]), n))


def synthetic(tmp):
    """The analysis end to end on synthetic run records (a smooth function of the inputs), in a scratch directory; no solver, no data."""
    os.environ["UQ15C_R15"] = tmp
    import uq14_logic as L14
    import uq15c_analyze as A
    import uq15c_inputs as I
    import uq15c_quant as Q
    sp = I.specs()
    rng = np.random.default_rng(7)
    names = list(sp)
    W = {q: rng.normal(size=len(names)) for q in A.QN}
    base = {q: 100.0 + 10 * i for i, q in enumerate(A.QN)}

    def f(x):
        out = {}
        for q in A.QN:
            v = base[q]
            for j, n in enumerate(names):
                lo, hi = sp[n].interval(1.0)
                scale = max(hi - lo, 1e-12)
                d = (x.get(n, sp[n].nominal) - sp[n].nominal) / scale
                v += W[q][j] * d * 5.0 + 0.3 * W[q][j] * d * d * 5.0
            out[q] = v
        return out
    os.makedirs(os.path.join(tmp, "private", "runs"), exist_ok=True)
    os.makedirs(os.path.join(tmp, "jobs"), exist_ok=True)

    def write(fname, recs):
        with open(os.path.join(tmp, "private", "runs", fname), "w") as fh:
            for r in recs:
                fh.write(json.dumps(r) + "\n")
    ends = [dict(id="nominal", kind="nominal", x={}, q=f({}))]
    for n, s in sp.items():
        lo, hi = s.interval(1.0)
        for end, v in (("lo", lo), ("hi", hi)):
            if v != s.nominal:
                ends.append(dict(id=f"end-{n}-{end}", kind=f"end-{n}-{end}", x={n: v}, q=f({n: v})))
    write("ends.w0.jsonl", ends)
    # measured intervals around a value near the model's, in the shape Q.measured_intervals returns
    meas = {}
    for i, q in enumerate(A.QN):
        v = base[q] + (3.0 if i % 2 else -2.0)
        meas[q] = dict(value=v, hull_lo=v - 1.0, hull_hi=v + 1.0, r1=0.5, h4=0.2)
    os.makedirs(os.path.join(tmp, "private"), exist_ok=True)
    json.dump(dict(intervals=meas, detail={}), open(os.path.join(tmp, "private", "measured.json"), "w"))
    # numerics from 11's ladder file (a real model-only file) is used as is
    A.corners_cmd()
    cj = [json.loads(l) for l in open(os.path.join(tmp, "jobs", "corners.jsonl"))]
    mp = json.load(open(os.path.join(tmp, "jobs", "corners-map.json")))
    import uq15c_model as M
    for j in cj:
        M.assert_vector(j["x"], j["kind"])
    write("corners.w0.jsonl", [dict(id=j["id"], kind="corner", x=j["x"], q=f(j["x"])) for j in cj])
    rv = []
    g = np.random.default_rng(3)
    for k in range(32):
        x = {n: float(s.interval(1.0)[1] if g.integers(2) else s.interval(1.0)[0]) for n, s in sp.items()}
        rv.append(dict(id=f"vertex{k:02d}", kind="vertex", x=x, q=f(x)))
    write("rv.w0.jsonl", rv)
    write("scen.w0.jsonl", [dict(id="sc-delay", kind="sc-delay", x={}, q=f({}))])
    A.report_cmd()
    out = json.load(open(os.path.join(tmp, "private", "uq-15c.json")))
    # checks: every corner run lies inside the predicted extremes up to curvature; the verdict logic ran on all 19 quantities
    assert len(out["quantities"]) == 19
    for q in A.QN:
        e = out["quantities"][q]
        assert e["observed"][0] <= e["q0"] <= e["observed"][1]
        assert e["verdict"]["verdict"] in ("consistent", "inconsistent", "not decidable under the protocol")
    summ = json.load(open(os.path.join(tmp, "summary.json")))
    assert set(summ["headline"]) == set(A.HEADLINE) and "daily" in summ
    print("done synthetic: %d corner jobs for %d pairs, report and tables written to %s" % (len(cj), len(mp), tmp))
    return dict(n_corner_jobs=len(cj), n_pairs=len(mp), counts=summ["daily"]["verdict_counts"])


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "repro":
        repro()
    elif cmd == "asserts":
        asserts()
    elif cmd == "synthetic":
        r = synthetic(sys.argv[2])
        os.makedirs(LAD, exist_ok=True)
        json.dump(r, open(os.path.join(LAD, "verify-synthetic.json"), "w"), indent=1)
    else:
        raise SystemExit("modes: repro | asserts | synthetic <scratch dir>")
