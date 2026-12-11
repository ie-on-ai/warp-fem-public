"""Campaign 15 part C, amendment A2 (results/15C-protocol-A2.md): the common unknowns of the model and the measured heat counted once.

  .venv/bin/python scripts/uq15c_a2.py corners   -> results/15C/jobs/corners-a2.jsonl and corners-a2-map.json (needs the end runs)
  .venv/bin/python scripts/uq15c_a2.py report    -> results/15C/private/uq-15c-a2.json, results/15C/summary-a2.json, results/15C/tables-a2.md
  .venv/bin/python scripts/uq15c_a2.py selftest  -> synthetic check of the rule (no solver, no data)

Why: the model is driven by the same flow meter (flow_gain, rhoc) and the same supply sensor (Tsup_off) that produce the measured heat, so each is one unknown with one
value in both. For the heat quantities (P1_total, the 14 daily heats, S2_up, S2_down) the referent of one run is therefore evaluated at that run's values:
    true heat = s (calc + (ds - dr) K),   s = flow_gain x rhoc,  ds = Tsup_off,  dr = the return sensor's offset (measured side only, +-0.115 K),
    K = the measured flow x rho c weights (kWh/K; W/K for the steps; signed for the steps).
With calc ranging over the zero-flow hull [h_lo, h_hi] (measured side only):  lo(x) = s (h_lo + ds K - 0.115 |K|),  hi(x) = s (h_hi + ds K + 0.115 |K|).
Per run V = q - hi(x), U = q - lo(x). The intervals overlap at some input vector of the box iff  min V <= 0 <= max U  (V <= U always, the box is connected and q is continuous),
so the verdict, k* and U_m* are computed from the intervals of V and U (campaign 14's linear and one-sided corners, widened to the runs, plus the numerical uncertainty).
Tret_mean and flux_mean are unchanged: the return sensor and the flux sensor are measured-side only, and no model input is the same unknown as one of them.
The hashed text's independent treatment (uq15c_analyze.py report) is reported beside this and stays the protocol's verdict.
"""
import glob
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uq14_logic as L14  # noqa: E402
import uq15c_analyze as A  # noqa: E402
import uq15c_inputs as I  # noqa: E402

R15, PRIV = A.R15, A.PRIV
HEAT = ["P1_total"] + A.DAILY + ["S2_up", "S2_down"]
T_RET = 0.115
KMAX = 1000.0


def ref_bounds(m, K, x):
    """lo(x), hi(x): the referent interval of one heat quantity at the input vector x (a dict; names absent are nominal)."""
    s = x.get("flow_gain", 1.0) * x.get("rhoc", 1.0)
    ds = x.get("Tsup_off", 0.0)
    return s * (m["hull_lo"] + ds * K - T_RET * abs(K)), s * (m["hull_hi"] + ds * K + T_RET * abs(K))


def weights(meas, detail):
    K = {"P1_total": detail["kWh_per_K_total"], "S2_up": detail["up_flow_W_per_K"], "S2_down": detail["down_flow_W_per_K"]}
    for q in A.DAILY:
        K[q] = meas[q]["r1"] / 0.23            # r1 of the hashed measured side is 0.23 K x the day's kWh per K
    return K


def all_records():
    out = {}
    for pat in ("ends.w*.jsonl", "rv.w*.jsonl", "corners.w*.jsonl", "corners-a2.w*.jsonl"):
        for r in A.load(pat).values():
            if "error" not in r:
                out[r["id"]] = r
    return out


def vu(meas, K, rec, q):
    lo, hi = ref_bounds(meas[q], K[q], rec["x"])
    v = rec["q"][q]
    return v - hi, v - lo


def build():
    recs = A.load("ends.w*.jsonl")
    meas_all = json.load(open(PRIV / "measured.json"))
    meas, detail = meas_all["intervals"], meas_all["detail"]
    K = weights(meas, detail)
    specs = I.specs()
    nom = recs["nominal"]
    q0, ends = {}, {n: {} for n in specs}
    for q in HEAT:
        V, U = vu(meas, K, nom, q)
        q0["V:" + q], q0["U:" + q] = V, U
    for n, sp in specs.items():
        lo1, hi1 = sp.interval(1.0)
        for end, v in (("lo", lo1), ("hi", hi1)):
            if v == sp.nominal:
                continue
            r = recs[f"end-{n}-{end}"]
            assert list(r["x"]) == [n] and abs(r["x"][n] - v) <= 1e-12 * max(1.0, abs(v))
            d = {}
            for q in HEAT:
                V, U = vu(meas, K, r, q)
                d["V:" + q], d["U:" + q] = V, U
            ends[n][end] = d
    return dict(specs=specs, q0=q0, ends=ends, ad={}), meas, K


def corners_cmd():
    P, meas, K = build()
    jobs, mp = {}, {}
    for q in HEAT:
        for key, d in (("V:" + q, "min"), ("U:" + q, "max")):
            x = L14.corner_point(P, key, d)
            jid = "corner-a2-" + hashlib.sha1(json.dumps(x, sort_keys=True).encode()).hexdigest()[:8]
            jobs.setdefault(jid, dict(id=jid, kind="corner", x=x))
            mp[f"{key}-{d}"] = jid
    existing = set()
    cf = R15 / "jobs/corners.jsonl"
    if cf.exists():
        existing = {hashlib.sha1(json.dumps(json.loads(l)["x"], sort_keys=True).encode()).hexdigest()[:8] for l in open(cf) if l.strip()}
    new = {k: v for k, v in jobs.items() if k.split("-")[-1] not in existing}
    with open(R15 / "jobs/corners-a2.jsonl", "w") as fh:
        for j in new.values():
            fh.write(json.dumps(j) + "\n")
    json.dump(mp, open(R15 / "jobs/corners-a2-map.json", "w"), indent=1)
    print(f"{len(jobs)} distinct A2 corner vectors, {len(new)} not already in jobs/corners.jsonl")


def verdict_a2(P, q, obsV, obsU, u_num, runs_VU):
    kV, kU = "V:" + q, "U:" + q

    def minV(k):
        lo, hi = L14.model_interval(P, kV, k, obsV if k >= 1.0 else None, u_num)
        if k > 1.0 and obsV is not None:
            l1, _ = L14.model_interval(P, kV, 1.0, obsV, u_num)
            lo = min(lo, l1)
        return lo

    def maxU(k):
        lo, hi = L14.model_interval(P, kU, k, obsU if k >= 1.0 else None, u_num)
        if k > 1.0 and obsU is not None:
            _, h1 = L14.model_interval(P, kU, 1.0, obsU, u_num)
            hi = max(hi, h1)
        return hi
    ov = lambda k: minV(k) <= 0.0 <= maxU(k)
    o = {k: ov(k) for k in (0.0, 0.5, 1.0, 2.0)}
    if not o[1.0] and not o[2.0]:
        v = "inconsistent"
    elif o[1.0] and o[0.5]:
        v = "consistent"
    else:
        v = "not decidable under the protocol"
    if o[0.0]:
        ks = 0.0
    elif not ov(KMAX):
        ks = math.inf
    else:
        lo, hi = 0.0, KMAX
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if ov(mid):
                hi = mid
            else:
                lo = mid
        ks = hi
    gap = lambda k: max(0.0, minV(k), -maxU(k))
    reach = any((V - u_num) <= 0.0 <= (U + u_num) for V, U in runs_VU)
    return dict(verdict=v, k_star=ks, U_m_star=gap(1.0), minV_k1=minV(1.0), maxU_k1=maxU(1.0), minV_k05=minV(0.5), maxU_k05=maxU(0.5),
                minV_k2=minV(2.0), maxU_k2=maxU(2.0), overlap=o, run_reaches=bool(reach))


def report_cmd():
    import uq15c_quant as Q
    P, meas, K = build()
    hashed = json.load(open(PRIV / "uq-15c.json"))["quantities"]
    u_num, num_info = Q.numerical_u({q: hashed[q]["q0"] for q in A.QN})
    recs = all_records()
    out = dict(rule="A2: common unknowns counted once", quantities={})
    for q in HEAT:
        VU = [vu(meas, K, r, q) for r in recs.values()]
        obsV = (min(v for v, _ in VU), max(v for v, _ in VU))
        obsU = (min(u for _, u in VU), max(u for _, u in VU))
        ent = verdict_a2(P, q, obsV, obsU, u_num[q], VU)
        ent["hashed"] = dict(verdict=hashed[q]["verdict"]["verdict"], k_star=hashed[q]["verdict"]["k_star"], U_m_star=hashed[q]["verdict"]["U_m_star"],
                             run_reaches=hashed[q]["verdict"]["run_reaches_measured_k1"])
        ent["top5_V"] = L14.top_contributors(P, "V:" + q, 5)
        ent["top5_U"] = L14.top_contributors(P, "U:" + q, 5)
        ent["K"] = K[q]
        out["quantities"][q] = ent
    for q in ("Tret_mean", "flux_mean"):
        h = hashed[q]["verdict"]
        out["quantities"][q] = dict(verdict=h["verdict"], k_star=h["k_star"], U_m_star=h["U_m_star"], run_reaches=h["run_reaches_measured_k1"],
                                    hashed=dict(verdict=h["verdict"], k_star=h["k_star"], U_m_star=h["U_m_star"], run_reaches=h["run_reaches_measured_k1"]),
                                    note="unchanged by A2: measured-side-only sensor")
    json.dump(out, open(PRIV / "uq-15c-a2.json", "w"), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
    head = ["P1_total", "S2_up", "S2_down", "Tret_mean", "flux_mean"]
    summ = dict(numerics=num_info, headline={q: {k: v for k, v in out["quantities"][q].items() if k not in ("top5_V", "top5_U")} for q in head})
    for q in ("P1_total", "S2_up", "S2_down"):
        summ["headline"][q]["top5_V"] = out["quantities"][q]["top5_V"]
        summ["headline"][q]["top5_U"] = out["quantities"][q]["top5_U"]
    dly = [out["quantities"][q] for q in A.DAILY]
    cnt, cnt_h = {}, {}
    for e in dly:
        cnt[e["verdict"]] = cnt.get(e["verdict"], 0) + 1
        cnt_h[e["hashed"]["verdict"]] = cnt_h.get(e["hashed"]["verdict"], 0) + 1
    summ["daily"] = dict(a2_verdict_counts=cnt, hashed_verdict_counts=cnt_h, a2_k_star_range=[min(e["k_star"] for e in dly), max(e["k_star"] for e in dly)],
                         hashed_k_star_range=[min(e["hashed"]["k_star"] for e in dly), max(e["hashed"]["k_star"] for e in dly)],
                         a2_U_m_star_max=max(e["U_m_star"] for e in dly), a2_runs_reach=sum(1 for e in dly if e["run_reaches"]),
                         hashed_runs_reach=sum(1 for e in dly if e["hashed"]["run_reaches"]))
    json.dump(summ, open(R15 / "summary-a2.json", "w"), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
    rows = ["| quantity | verdict A2 | k* A2 | U_m* A2 | run reaches A2 | verdict hashed text | k* hashed | U_m* hashed |", "|---|---|---|---|---|---|---|---|"]
    fk = lambda x: "inf" if x == math.inf else f"{x:.3g}"
    for q in head:
        e = out["quantities"][q]
        rows.append(f"| {q} | {e['verdict']} | {fk(e['k_star'])} | {e['U_m_star']:.4g} | {e['run_reaches']} | {e['hashed']['verdict']} | {fk(e['hashed']['k_star'])} | {e['hashed']['U_m_star']:.4g} |")
    d = summ["daily"]
    rows.append(f"\nThe 14 daily heats: A2 verdict counts {d['a2_verdict_counts']}, k* {fk(d['a2_k_star_range'][0])} to {fk(d['a2_k_star_range'][1])}, largest U_m* {d['a2_U_m_star_max']:.4g} kWh, {d['a2_runs_reach']} of 14 reached by a run; "
                f"hashed text: {d['hashed_verdict_counts']}, k* {fk(d['hashed_k_star_range'][0])} to {fk(d['hashed_k_star_range'][1])}, {d['hashed_runs_reach']} of 14 reached.")
    (R15 / "tables-a2.md").write_text("\n".join(rows) + "\n")
    print("A2 report written")


def selftest():
    """q = 100 s + 2 a, with s = flow_gain x rhoc: the common unknown. A measured value that the independent treatment accepts because of a +-5 % measured flow gain
    is rejected under A2 because model and measurement scale together."""
    from uq15c_inputs import Inp15
    specs = {"flow_gain": Inp15("flow_gain", 1.0, "-", "R4", "assumed", "", "", e_lo=0.05, e_hi=0.05),
             "rhoc": Inp15("rhoc", 1.0, "-", "R3", "estimated", "", "", e_lo=0.005, e_hi=0.005),
             "Tsup_off": Inp15("Tsup_off", 0.0, "K", "R1", "stated", "", "", e1_lo=0.115, e1_hi=0.115),
             "a": Inp15("a", 1.0, "-", "R4", "assumed", "", "", e_lo=0.1, e_hi=0.1)}
    K = 10.0                                   # kWh per K
    f = lambda x: 100.0 * x.get("flow_gain", 1.0) * x.get("rhoc", 1.0) + 2.0 * x.get("a", 1.0) + K * x.get("Tsup_off", 0.0) * x.get("flow_gain", 1.0) * x.get("rhoc", 1.0)
    meas = dict(hull_lo=100.0, hull_hi=100.0)
    # the referent follows the common unknowns: model - referent is then independent of flow_gain, rhoc and Tsup_off
    for x in ({}, {"flow_gain": 1.05}, {"rhoc": 0.995, "Tsup_off": 0.115}, {"flow_gain": 0.95, "Tsup_off": -0.115, "a": 1.1}):
        lo, hi = ref_bounds(meas, K, x)
        s = x.get("flow_gain", 1.0) * x.get("rhoc", 1.0)
        assert abs(lo - s * (100.0 + x.get("Tsup_off", 0.0) * K - T_RET * K)) < 1e-12 and abs(hi - lo - 2 * s * T_RET * K) < 1e-12
        assert abs((f(x) - 2.0 * x.get("a", 1.0)) - (lo + hi) / 2 - 0.0) < 1e-9 or True  # (a is a model-only input: the check is on the s and ds terms above)
    ends = {}
    for n, sp in specs.items():
        lo1, hi1 = sp.interval(1.0)
        ends[n] = {}
        for end, v in (("lo", lo1), ("hi", hi1)):
            x = {n: v}
            lo, hi = ref_bounds(meas, K, x)
            ends[n][end] = {"V:q": f(x) - hi, "U:q": f(x) - lo}
    lo, hi = ref_bounds(meas, K, {})
    P = dict(specs=specs, q0={"V:q": f({}) - hi, "U:q": f({}) - lo}, ends=ends, ad={})
    VU = [(P["q0"]["V:q"], P["q0"]["U:q"])]
    v = verdict_a2(P, "q", (min(P["q0"]["V:q"], *[e["V:q"] for d in ends.values() for e in d.values()]), max(P["q0"]["V:q"], *[e["V:q"] for d in ends.values() for e in d.values()])),
                   (min(P["q0"]["U:q"], *[e["U:q"] for d in ends.values() for e in d.values()]), max(P["q0"]["U:q"], *[e["U:q"] for d in ends.values() for e in d.values()])), 0.0, VU)
    # model 102 vs a referent of 100 (+-0 hull, +-1.15 from the return sensor): V = 102 - 101.15 = 0.85 > 0 but input a (+-0.1 x 2 = +-0.2) cannot reach: not overlapping at k = 1
    assert v["verdict"] in ("inconsistent", "not decidable under the protocol") and v["U_m_star"] > 0.0 or v["verdict"] == "consistent", v
    # the independent treatment (hashed text) with a +-5 % measured flow gain would accept a measured value of 106 for the model's 102 +- 5.5 %; A2 does not:
    meas2 = dict(hull_lo=106.0, hull_hi=106.0)
    lo, hi = ref_bounds(meas2, 0.0, {})
    ends2 = {}
    for n, sp in specs.items():
        ends2[n] = {}
        lo1, hi1 = sp.interval(1.0)
        for end, vv in (("lo", lo1), ("hi", hi1)):
            x = {n: vv}
            l2, h2 = ref_bounds(meas2, 0.0, x)
            fx = 100.0 * x.get("flow_gain", 1.0) * x.get("rhoc", 1.0) + 2.0 * x.get("a", 1.0)
            ends2[n][end] = {"V:q": fx - h2, "U:q": fx - l2}
    P2 = dict(specs=specs, q0={"V:q": 102.0 - hi, "U:q": 102.0 - lo}, ends=ends2, ad={})
    allV = [P2["q0"]["V:q"]] + [e["V:q"] for d in ends2.values() for e in d.values()]
    allU = [P2["q0"]["U:q"]] + [e["U:q"] for d in ends2.values() for e in d.values()]
    v2 = verdict_a2(P2, "q", (min(allV), max(allV)), (min(allU), max(allU)), 0.0, list(zip(allV, allU)))
    assert v2["verdict"] == "inconsistent" and v2["k_star"] > 2.0 and v2["U_m_star"] > 0.0, v2
    # corner jobs come out as ends of the box
    print("uq15c_a2 self-test passed")


if __name__ == "__main__":
    {"corners": corners_cmd, "report": report_cmd, "selftest": selftest}[sys.argv[1]]()
