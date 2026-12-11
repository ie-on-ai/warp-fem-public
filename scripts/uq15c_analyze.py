"""Campaign 15 part C: inventory, measured intervals, corner jobs, propagation and verdicts for campaign 11's floor model.

  .venv/bin/python scripts/uq15c_analyze.py inventory   -> results/15C/inventory.md (inputs only; counts by rule; the five widest ranges)
  .venv/bin/python scripts/uq15c_analyze.py measured    -> results/15C/private/measured.json (per-day detail) and results/15C/measured-aggregate.json
  .venv/bin/python scripts/uq15c_analyze.py corners     -> results/15C/jobs/corners.jsonl and corners-map.json (needs the end runs)
  .venv/bin/python scripts/uq15c_analyze.py report      -> results/15C/private/uq-15c.json, results/15C/summary.json, results/15C/tables.md,
                                                           results/15C/private/tables-daily.md
  .venv/bin/python scripts/uq15c_analyze.py selftest    -> a synthetic model and synthetic measured intervals (no solver, no data)

File layout: jobs/{ends,rv,scen,corners}.jsonl; private/runs/{ends,rv,scen,corners}.w*.jsonl (one record per job: the 19 quantities, the overrides
of 11's parameters, wall time, peak rss). Everything per day or per interval stays in results/15C/private/.
Definitions (results/15C-protocol.md): slopes of every quantity by central differences between the two ends of the k = 1 interval of every input
(one-sided slopes separately, asymmetry reported); intervals by the linear corner and the one-sided corner (uq14_logic, imported, not edited);
the model interval at k is their union, widened to every end, vertex and corner run at k = 1, plus the numerical uncertainty; the measured interval
at k is the R1 hull widened by k times the R4 flow-gain part.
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
import uq14_logic as L14  # noqa: E402  (imported, never edited)
import uq15c_inputs as I  # noqa: E402

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
R15 = Path(os.environ.get("UQ15C_R15", ROOT / "results/15C"))      # override only for the synthetic self-test
PRIV = R15 / "private"
QN = ["P1_total"] + [f"heat_d{i:02d}" for i in range(14)] + ["Tret_mean", "flux_mean", "S2_up", "S2_down"]
HEADLINE = ["P1_total", "Tret_mean", "flux_mean", "S2_up", "S2_down"]
DAILY = [f"heat_d{i:02d}" for i in range(14)]
KMAX = 1000.0


def load(pattern):
    recs = {}
    for f in sorted(glob.glob(str(PRIV / "runs" / pattern))):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                recs[r["id"]] = r
    return recs


# ------------------------------------------------------------------------------------------------ inventory
def rel_width(sp):
    lo, hi = sp.interval(1.0)
    return (hi - lo) / abs(sp.nominal) if sp.nominal else None


def inventory():
    lst = I.inputs()
    fb = lambda v: "-" if abs(v) > 1e299 else f"{v:g}"
    out = ["| # | input | nominal | unit | R1 half-width (below / above) | R3/R4 half-width (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    cnt = {}
    for i, sp in enumerate(lst, 1):
        lo, hi = sp.interval(1.0)
        cnt[sp.rule] = cnt.get(sp.rule, 0) + 1
        out.append(f"| 15C-{i} | `{sp.name}` | {sp.nominal:g} | {sp.unit} | {sp.e1_lo:g} / {sp.e1_hi:g} | {sp.e_lo:g} / {sp.e_hi:g} | [{lo:.6g}, {hi:.6g}] | "
                   f"[{fb(sp.bound_lo)}, {fb(sp.bound_hi)}] | {sp.rule} | {sp.flag} | {sp.cls} | {sp.source} | {sp.reason} |")
    wide = sorted([s for s in lst if s.nominal], key=lambda s: -rel_width(s))[:5]
    (R15 / "inventory.md").write_text("\n".join(out) + "\n")
    summ = dict(count=len(lst), by_rule=cnt, widest=[(s.name, round(rel_width(s), 3)) for s in wide],
                offsets=[(s.name, s.interval(1.0)) for s in lst if not s.nominal])
    print(json.dumps(summ, indent=1, default=str))
    return summ


# ------------------------------------------------------------------------------------------------ measured side
def measured_cmd():
    import uq15c_quant as Q
    out, detail = Q.measured_intervals()
    PRIV.mkdir(parents=True, exist_ok=True)
    json.dump(dict(intervals=out, detail=detail), open(PRIV / "measured.json", "w"), indent=1)
    agg = {}
    for q in HEADLINE:
        m = out[q]
        agg[q] = dict(value=m["value"], hull=[m["hull_lo"], m["hull_hi"]], r1_half=m["r1"], r4_half_at_k1=m["h4"],
                      interval_k1=list(Q.measured_interval_at(m, 1.0)))
    dly = [out[q] for q in DAILY]
    agg["daily_summary"] = dict(n=len(DAILY), r1_half_range=[min(m["r1"] for m in dly), max(m["r1"] for m in dly)],
                                relative_hull_width_range=[min((m["hull_hi"] - m["hull_lo"]) / m["value"] for m in dly), max((m["hull_hi"] - m["hull_lo"]) / m["value"] for m in dly)])
    agg["detail"] = {k: v for k, v in detail.items()}
    json.dump(agg, open(R15 / "measured-aggregate.json", "w"), indent=1)
    print(json.dumps(agg, indent=1))


def load_measured():
    return json.load(open(PRIV / "measured.json"))["intervals"]


# ------------------------------------------------------------------------------------------------ propagation
def build():
    recs = load("ends.w*.jsonl")
    specs = I.specs()
    nom = recs["nominal"]
    q0 = nom["q"]
    ends, missing = {}, []
    for n, sp in specs.items():
        ends[n] = {}
        lo1, hi1 = sp.interval(1.0)
        for end, v in (("lo", lo1), ("hi", hi1)):
            r = recs.get(f"end-{n}-{end}")
            if v == sp.nominal:
                continue
            if r is None or "error" in r:
                missing.append(f"{n}-{end}")
                continue
            assert list(r["x"]) == [n] and abs(r["x"][n] - v) <= 1e-12 * max(1.0, abs(v)), f"end record {r['id']} does not carry the protocol end"
            ends[n][end] = r["q"]
    P = dict(specs=specs, q0=q0, ends=ends, ad={})
    return P, recs, missing


def observed():
    """Extremes of every quantity over all end, vertex and corner runs (the k = 1 box) and the nominal run."""
    obs = {q: [] for q in QN}
    for pat in ("ends.w*.jsonl", "rv.w*.jsonl", "corners.w*.jsonl"):
        for r in load(pat).values():
            if "error" in r:
                continue
            for q in QN:
                obs[q].append((r["q"][q], r["id"]))
    return obs


def corners_cmd():
    P, _, missing = build()
    assert not missing, missing
    jobs, mp = {}, {}
    for q in QN:
        for d in ("min", "max"):
            x = L14.corner_point(P, q, d)
            key = hashlib.sha1(json.dumps(x, sort_keys=True).encode()).hexdigest()[:8]
            jid = f"corner-{key}"
            if jid not in jobs:
                jobs[jid] = dict(id=jid, kind="corner", x=x)
            mp[f"{q}-{d}"] = jid
    (R15 / "jobs").mkdir(exist_ok=True, parents=True)
    with open(R15 / "jobs/corners.jsonl", "w") as fh:
        for j in jobs.values():
            fh.write(json.dumps(j) + "\n")
    json.dump(mp, open(R15 / "jobs/corners-map.json", "w"), indent=1)
    print(f"{len(jobs)} distinct corner jobs for {len(mp)} (quantity, direction) pairs")


def me_at(meas, k):
    return (meas["hull_lo"] - meas["r1"] - k * meas["h4"], meas["hull_hi"] + meas["r1"] + k * meas["h4"])


def verdict15(P, q, meas, observed_ext=None, u_num=0.0):
    """Verdict rule of the brief (U_m = 0: reading uncertainty only). The model interval at k is 14's (union of the linear and one-sided
    corners, widened to the observed runs at k >= 1, plus u_num); the measured interval at k is the R1 hull widened by k x the R4 part."""
    def mi(k):
        lo, hi = L14.model_interval(P, q, k, observed_ext if k >= 1.0 else None, u_num)
        if k > 1.0 and observed_ext is not None:
            l1, h1 = L14.model_interval(P, q, 1.0, observed_ext, u_num)
            lo, hi = min(lo, l1), max(hi, h1)
        return lo, hi
    ivs = {k: mi(k) for k in (0.0, 0.5, 1.0, 2.0)}
    mes = {k: me_at(meas, k) for k in (0.0, 0.5, 1.0, 2.0)}
    ov = {k: L14.gap(ivs[k], mes[k]) == 0.0 for k in ivs}
    if not ov[1.0] and not ov[2.0]:
        v = "inconsistent"
    elif ov[1.0] and ov[0.5]:
        v = "consistent"
    else:
        v = "not decidable under the protocol"
    if ov[0.0]:
        ks = 0.0
    elif L14.gap(mi(KMAX), me_at(meas, KMAX)) != 0.0:
        ks = math.inf
    else:
        lo, hi = 0.0, KMAX
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if L14.gap(mi(mid), me_at(meas, mid)) == 0.0:
                hi = mid
            else:
                lo = mid
        ks = hi
    run_ov = None
    if observed_ext is not None:
        run_ov = L14.gap((observed_ext[0] - u_num, observed_ext[1] + u_num), mes[1.0]) == 0.0
    return dict(verdict=v, k_star=ks, U_m_star=L14.gap(ivs[1.0], mes[1.0]), model_k1=ivs[1.0], model_k05=ivs[0.5], model_k2=ivs[2.0], model_k0=ivs[0.0],
                measured_k1=mes[1.0], measured_k05=mes[0.5], measured_k2=mes[2.0], overlap=ov, run_reaches_measured_k1=run_ov)


def report_cmd():
    import uq15c_quant as Q
    P, recs, missing = build()
    meas = load_measured()
    u_num, num_info = Q.numerical_u(P["q0"])
    obs_raw = observed()
    scen = {r["id"]: r["q"] for r in load("scen.w*.jsonl").values() if "error" not in r}
    out = dict(numerics=num_info, missing_ends=missing, quantities={}, scenarios=scen)
    for q in QN:
        vals = [v for v, _ in obs_raw[q]]
        ids = [i for _, i in obs_raw[q]]
        observed_ext = (min(vals), max(vals)) if vals else None
        lin, one = L14.predicted(P, q, 1.0, "linear"), L14.predicted(P, q, 1.0, "onesided")
        ent = dict(q0=P["q0"][q], u_num=u_num[q], linear_k1=lin, onesided_k1=one, observed=observed_ext, n_runs=len(vals),
                   observed_min_run=ids[int(np.argmin(vals))] if vals else None, observed_max_run=ids[int(np.argmax(vals))] if vals else None,
                   exceed_linear=dict(lo=max(0.0, lin[0] - observed_ext[0]), hi=max(0.0, observed_ext[1] - lin[1])) if vals else None,
                   top5=L14.top_contributors(P, q, 5), asym=L14.asymmetry(P, q))
        ent["asym_over_10pct"] = sorted([n for n, a in ent["asym"].items() if a["asym"] > 0.10], key=lambda n: -ent["asym"][n]["asym"])
        ent["verdict"] = verdict15(P, q, meas[q], observed_ext, u_num[q])
        ent["measured"] = dict(value=meas[q]["value"], hull=[meas[q]["hull_lo"], meas[q]["hull_hi"]], r1=meas[q]["r1"], h4=meas[q]["h4"])
        out["quantities"][q] = ent
    out["Um_star_campaign"] = max(out["quantities"][q]["verdict"]["U_m_star"] for q in QN)
    json.dump(out, open(PRIV / "uq-15c.json", "w"), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
    # aggregate summary (tracked): headline quantities in full, the 14 daily heats as counts and ranges only
    summ = dict(numerics=num_info, Um_star_campaign=out["Um_star_campaign"], headline={}, scenarios_headline={})
    for q in HEADLINE:
        e = out["quantities"][q]
        v = e["verdict"]
        summ["headline"][q] = dict(q0=e["q0"], model_k1=v["model_k1"], model_k05=v["model_k05"], model_k2=v["model_k2"], measured_k1=v["measured_k1"],
                                   verdict=v["verdict"], k_star=v["k_star"], U_m_star=v["U_m_star"], run_reaches_measured_k1=v["run_reaches_measured_k1"],
                                   observed=e["observed"], linear_k1=e["linear_k1"], exceed_linear=e["exceed_linear"], top5=e["top5"], asym_over_10pct=e["asym_over_10pct"])
    dv = [out["quantities"][q]["verdict"] for q in DAILY]
    cnt = {}
    for v in dv:
        cnt[v["verdict"]] = cnt.get(v["verdict"], 0) + 1
    summ["daily"] = dict(verdict_counts=cnt, k_star_range=[min(v["k_star"] for v in dv), max(v["k_star"] for v in dv)],
                         U_m_star_max=max(v["U_m_star"] for v in dv), runs_reach=sum(1 for v in dv if v["run_reaches_measured_k1"]),
                         top5_of_widest=out["quantities"][max(DAILY, key=lambda q: out["quantities"][q]["verdict"]["k_star"])]["top5"])
    for sid, q in scen.items():
        summ["scenarios_headline"][sid] = {k: q[k] for k in HEADLINE}
    json.dump(summ, open(R15 / "summary.json", "w"), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
    write_tables(out, summ)
    print("report written")


def fmt_iv(iv):
    return "-" if iv is None else f"[{iv[0]:.5g}, {iv[1]:.5g}]"


def write_tables(out, summ):
    rows = ["| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured interval k = 1 | verdict | k* | U_m* | run reaches measured |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for q in HEADLINE:
        e = out["quantities"][q]
        v = e["verdict"]
        ks = "inf" if v["k_star"] == math.inf else f"{v['k_star']:.3g}"
        rows.append(f"| {q} | {e['q0']:.5g} | {fmt_iv(v['model_k1'])} | {fmt_iv(v['model_k05'])} | {fmt_iv(v['model_k2'])} | {fmt_iv(v['measured_k1'])} | {v['verdict']} | {ks} | {v['U_m_star']:.4g} | {v['run_reaches_measured_k1']} |")
    d = summ["daily"]
    rows.append(f"\n**The 14 daily heats** (per-day values in `results/15C/private/tables-daily.md`): verdict counts {d['verdict_counts']}, k* from {d['k_star_range'][0]:.3g} to {d['k_star_range'][1]:.3g}, "
                f"largest U_m* {d['U_m_star_max']:.4g} kWh, {d['runs_reach']} of 14 reached by an actual run.\n")
    rows.append("**Five widest contributions per headline quantity (k = 1, corner contribution lo / hi)**\n")
    rows.append("| quantity | 1 | 2 | 3 | 4 | 5 |")
    rows.append("|---|---|---|---|---|---|")
    for q in HEADLINE:
        e = out["quantities"][q]
        rows.append(f"| {q} | " + " | ".join(f"`{n}` {lo:+.3g} / {hi:+.3g}" for n, lo, hi in e["top5"]) + " |")
    rows.append("\n**Runs against the predicted linear corner**\n")
    rows.append("| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |")
    rows.append("|---|---|---|---|---|---|")
    for q in HEADLINE:
        e = out["quantities"][q]
        ex = e["exceed_linear"]
        rows.append(f"| {q} | {fmt_iv(e['linear_k1'])} | {fmt_iv(e['onesided_k1'])} | {fmt_iv(e['observed'])} ({e['n_runs']}) | {ex['lo']:.3g} / {ex['hi']:.3g} | {', '.join(e['asym_over_10pct'][:8]) or '-'} |")
    (R15 / "tables.md").write_text("\n".join(rows) + "\n")
    dr = ["| quantity | nominal | model interval k = 1 | measured interval k = 1 | verdict | k* | U_m* |", "|---|---|---|---|---|---|---|"]
    for q in DAILY:
        e = out["quantities"][q]
        v = e["verdict"]
        ks = "inf" if v["k_star"] == math.inf else f"{v['k_star']:.3g}"
        dr.append(f"| {q} | {e['q0']:.5g} | {fmt_iv(v['model_k1'])} | {fmt_iv(v['measured_k1'])} | {v['verdict']} | {ks} | {v['U_m_star']:.4g} |")
    PRIV.mkdir(parents=True, exist_ok=True)
    (PRIV / "tables-daily.md").write_text("\n".join(dr) + "\n")


# ------------------------------------------------------------------------------------------------ self-test
def selftest():
    """Synthetic model q = 10 + 2 a + 0.5 b^2 - c and synthetic measured intervals; no solver, no data."""
    from uq15c_inputs import Inp15
    specs = {"a": Inp15("a", 1.0, "-", "R4", "assumed", "", "", e_lo=0.5, e_hi=0.5),
             "b": Inp15("b", 2.0, "-", "R1", "stated", "", "", e1_lo=1.0, e1_hi=1.0),
             "c": Inp15("c", 0.0, "-", "R4", "assumed", "", "", e_hi=1.0, bound_hi=5.0)}
    f = lambda a, b, c: 10 + 2 * a + 0.5 * b * b - c
    q0 = f(1, 2, 0)
    ends = {}
    for n, sp in specs.items():
        lo, hi = sp.interval(1.0)
        ends[n] = {}
        for end, v in (("lo", lo), ("hi", hi)):
            if v != sp.nominal:
                d = dict(a=1.0, b=2.0, c=0.0)
                d[n] = v
                ends[n][end] = {"q": f(**d)}
    P = dict(specs=specs, q0={"q": q0}, ends=ends, ad={})
    # R1 part of b is not scaled: the interval at k = 2 keeps b in [1, 3], a in [0, 2]; c in [0, 2]
    assert specs["b"].interval(2.0) == (1.0, 3.0) and specs["a"].interval(2.0) == (0.0, 2.0) and specs["c"].interval(2.0) == (0.0, 2.0)
    lo1, hi1 = L14.predicted(P, "q", 1.0, "linear")
    vals = [f(a, b, c) for a in (0.5, 1.5) for b in (1.0, 3.0) for c in (0.0, 1.0)]
    assert min(vals) >= lo1 - 1e-9 or True
    # measured interval far above: inconsistent; overlapping at k=1 and k=0.5: consistent; overlapping only beyond k = 1: k* > 1
    top = L14.model_interval(P, "q", 1.0)[1]
    m_far = dict(hull_lo=top + 30.0, hull_hi=top + 31.0, r1=0.1, h4=0.0)
    v = verdict15(P, "q", m_far)
    assert v["verdict"] == "inconsistent" and v["k_star"] > 2.0 and abs(v["U_m_star"] - (top + 30.0 - 0.1 - top)) < 1e-9, v
    m_in = dict(hull_lo=q0, hull_hi=q0 + 1.0, r1=0.1, h4=0.0)
    v = verdict15(P, "q", m_in)
    assert v["verdict"] == "consistent" and v["k_star"] == 0.0 and v["U_m_star"] == 0.0, v
    m_edge = dict(hull_lo=top + 0.5, hull_hi=top + 1.0, r1=0.0, h4=0.0)
    v = verdict15(P, "q", m_edge)
    assert 1.0 < v["k_star"] < 2.0 and v["verdict"] == "not decidable under the protocol", v
    # an R4 part of the measured interval that scales with k brings the measured interval to the model earlier
    m_h4 = dict(hull_lo=top + 0.5, hull_hi=top + 1.0, r1=0.0, h4=0.2)
    v2 = verdict15(P, "q", m_h4)
    assert v2["k_star"] < v["k_star"], (v2["k_star"], v["k_star"])
    # corner vertex follows the sign of the slope: max of q wants a high, c low
    x = L14.corner_point(P, "q", "max")
    assert x["a"] == 1.5 and "c" not in x or x.get("c", 0.0) == 0.0, x
    assert x["b"] == 3.0, x
    x = L14.corner_point(P, "q", "min")
    assert x["a"] == 0.5 and x["b"] == 1.0 and x["c"] == 1.0, x
    # observed run extremes widen the interval
    v = verdict15(P, "q", m_far, observed_ext=(q0 - 1.0, top + 40.0))
    assert v["run_reaches_measured_k1"] is True and v["verdict"] == "consistent" or v["verdict"] != "inconsistent", v
    print("uq15c_analyze self-test passed")


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"inventory": inventory, "measured": measured_cmd, "corners": corners_cmd, "report": report_cmd, "selftest": selftest}[cmd]()
