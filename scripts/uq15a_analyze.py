"""Campaign 15A: analysis (propagation data of 05's VE-P, corner jobs, verdicts, tables).

  .venv/bin/python scripts/uq15a_analyze.py inventory | corners | nlcorners | report
Files (results/15A/): jobs/ends.jsonl, jobs/rv.jsonl, jobs/corners.jsonl, jobs/nl.jsonl; runs/ends.w*.jsonl, rv, corners, nl;
uq-15A.json, tables-15A.md, inventory.md. Interval logic: uq15a_logic (copy of campaign 14's uq14_logic).
"""
import glob
import json
import math
import os
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import uq15a_logic as L
from uq15a_inputs import FIG_RANGE, MEAS, PRINT_RES, SCENARIOS, chen_inputs

ROOT = _REPO
R15 = Path(os.environ.get("UQ15A_R", ROOT / "results/15A"))
QS = ["step1", "step2", "step3"]
PROTO = "15A-hashed"


def load(pattern):
    recs = {}
    for f in sorted(glob.glob(str(R15 / pattern))):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                recs[r["id"]] = r
    return recs


def sptp(d, k):
    return math.copysign(d["records"][k]["ptp"], d["records"][k]["W"])


def rel_width(sp):
    lo, hi = sp.interval(1.0)
    ref = abs(sp.nominal - 25.0) if (sp.unit == "C" and sp.name not in ("T_room",) and abs(sp.nominal - 25.0) > 1) else abs(sp.nominal) or 1.0
    return (hi - lo) / ref


def inventory():
    lst = chen_inputs()
    fb = lambda v: "-" if abs(v) > 1e299 else f"{v:g}"
    out = ["| # | input | nominal | unit | R2 half-width | R3/R4 extent (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    cnt = {}
    for i, sp in enumerate(lst, 1):
        lo, hi = sp.interval(1.0)
        cnt[sp.rule] = cnt.get(sp.rule, 0) + 1
        out.append(f"| 05-{i} | `{sp.name}` | {sp.nominal:g} | {sp.unit} | {sp.e2:g} | {sp.e_lo:.4g} / {sp.e_hi:.4g} | [{lo:.5g}, {hi:.5g}] | [{fb(sp.bound_lo)}, {fb(sp.bound_hi)}] | {sp.rule} | {sp.flag} | {sp.cls} | {sp.source} | {sp.reason} |")
    (R15 / "inventory.md").write_text("\n".join(out) + "\n")
    wide = sorted(lst, key=lambda s: -rel_width(s))[:5]
    print(json.dumps(dict(count=len(lst), by_rule=cnt, widest=[(s.name, round(rel_width(s), 3)) for s in wide]), indent=1))


def numerics():
    """u_num per step: mesh = |W(n=24) - W(n=12)| and time step = |W(240 steps) - W(120)| of 05's stored VE-P runs (signed ptp), added."""
    R = ROOT / "results/05/runs"
    d = {t: json.load(open(R / f"{t}.json")) for t in ("P-ve-n12", "P-ve-n16", "P-ve-n24", "P-ve-n12-c240")}
    u, info = {}, {}
    for k in QS:
        w12, w16, w24, wc = (sptp(d[t], k) for t in ("P-ve-n12", "P-ve-n16", "P-ve-n24", "P-ve-n12-c240"))
        um, ut = abs(w24 - w12), abs(wc - w12)
        u[k] = um + ut
        info[k] = dict(W12=w12, W16=w16, W24=w24, W12_240steps=wc, u_mesh=um, u_time=ut, u_num=um + ut)
    return u, info


def build():
    recs = load("runs/ends.w*.jsonl")
    nom = recs["15A-nominal"]["res"]["steps"]
    q0 = {k: nom[k]["W"] for k in QS}
    specs = {s.name: s for s in chen_inputs()}
    ends = {}
    for n in specs:
        ends[n] = {}
        for end in ("lo", "hi"):
            r = recs.get(f"15A-{n}-{end}")
            if r is None or "error" in r:
                continue
            ends[n][end] = {k: r["res"]["steps"][k]["W"] for k in QS}
    return dict(specs=specs, q0=q0, ends=ends, ad={}), recs


def observed():
    obs = {k: [] for k in QS}
    for pat in ("runs/ends.w*.jsonl", "runs/rv.w*.jsonl", "runs/corners.w*.jsonl"):
        for r in load(pat).values():
            if "error" in r:
                continue
            for k in QS:
                obs[k].append((r["res"]["steps"][k]["W"], r["id"]))
    return obs


def corners():
    P, _ = build()
    jobs = [dict(id=f"15A-corner-{q}-{d}", protocol=PROTO, x=L.corner_point(P, q, d), n=12, ncool=120) for q in QS for d in ("min", "max")]
    (R15 / "jobs").mkdir(exist_ok=True)
    with open(R15 / "jobs/corners.jsonl", "w") as fh:
        for j in jobs:
            fh.write(json.dumps(j) + "\n")
    print(len(jobs), "corner jobs written")


def nlcorners():
    jobs = []
    for q in ("step2", "step3"):
        for d in ("min", "max"):
            c = load("runs/corners.w*.jsonl")[f"15A-corner-{q}-{d}"]
            jobs.append(dict(id=f"15A-nl-{q}-{d}", protocol=PROTO, x=c["x"], nl=True, h=7.5, ncool=60))
    with open(R15 / "jobs/nl.jsonl", "w") as fh:
        for j in jobs:
            fh.write(json.dumps(j) + "\n")
    print(len(jobs), "nonlinear corner jobs written")


def scenarios():
    R = ROOT / "results/05/runs"
    out = {}
    for tag, lab in (("P-ve-n12", "05 reading (n = 12)"), ("B-ve-embedded", "films embedded (15 um)"), ("B-ve-grind375", "grinding to 375 um (EMC only)")):
        d = json.load(open(R / f"{tag}.json"))
        out[lab] = {k: sptp(d, k) for k in QS if k in d["records"]}
    return out


def fmt(iv):
    return "-" if iv is None else f"[{iv[0]:.4g}, {iv[1]:.4g}]"


def report():
    P, recs = build()
    u_num, num_info = numerics()
    obs_raw = observed()
    meas = {k: (MEAS[k] - PRINT_RES, MEAS[k] + PRINT_RES) for k in QS}
    out = dict(campaign="05 (15A)", numerics=num_info, quantities={}, scenarios=scenarios())
    missing = []
    for n, sp in P["specs"].items():
        lo1, hi1 = sp.interval(1.0)
        for end, v in (("lo", lo1), ("hi", hi1)):
            if v != sp.nominal and end not in P["ends"][n]:
                missing.append(f"{n}-{end}")
    out["missing_ends"] = missing
    for q in QS:
        vals = [v for v, _ in obs_raw[q]]
        observed_ = (min(vals), max(vals))
        lin = L.predicted(P, q, 1.0, "linear")
        one = L.predicted(P, q, 1.0, "onesided")
        ent = dict(q0=P["q0"][q], u_num=u_num[q], linear_k1=lin, onesided_k1=one, observed=observed_, n_runs=len(vals),
                   exceed_linear=dict(lo=max(0.0, lin[0] - observed_[0]), hi=max(0.0, observed_[1] - lin[1])),
                   top5=L.top_contributors(P, q, 5), asym=L.asymmetry(P, q))
        ent["asym_over_10pct"] = sorted([n for n, a in ent["asym"].items() if a["asym"] > 0.10], key=lambda n: -ent["asym"][n]["asym"])
        v = L.verdict(P, q, meas[q], observed=observed_, u_num=u_num[q])
        ent["verdict"] = v
        m = meas[q]
        inside = [(x, i) for x, i in obs_raw[q] if m[0] <= x <= m[1]]
        near = min(obs_raw[q], key=lambda t: abs(t[0] - MEAS[q]))
        ent["runs_reach"] = dict(bracketed=bool(observed_[0] <= m[1] and observed_[1] >= m[0]), run_inside_interval=bool(inside), nearest_run=near, n_inside=len(inside))
        out["quantities"][q] = ent
    out["Um_star_campaign"] = max(out["quantities"][q]["verdict"]["U_m_star"] for q in QS)
    # nonlinear plate at the extreme corners (no verdict)
    nl = load("runs/nl.w*.jsonl")
    out["nonlinear_corners"] = {i: {k: r["res"]["steps"][k]["W"] for k in QS} for i, r in nl.items() if "error" not in r}
    json.dump(out, open(R15 / "uq-15A.json", "w"), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
    rows = ["| quantity | measured (mm) | nominal | model interval k = 1 | k = 0.5 | k = 2 | verdict | k* | U_m* | a run in the measured interval | runs bracket it |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for q in QS:
        e = out["quantities"][q]; v = e["verdict"]
        ks = "inf (clipped)" if v["k_star"] == float("inf") else f"{v['k_star']:.3g}"
        rows.append(f"| {q} | {fmt(v['measured'])} | {e['q0']:.5g} | {fmt(v['model_k1'])} | {fmt(v['model_k05'])} | {fmt(v['model_k2'])} | {v['verdict']} | {ks} | {v['U_m_star']:.4g} | {'yes' if e['runs_reach']['run_inside_interval'] else 'no'} (nearest {e['runs_reach']['nearest_run'][0]:.4f}, {e['runs_reach']['nearest_run'][1]}) | {'yes' if e['runs_reach']['bracketed'] else 'no'} |")
    rows += ["", "**Five widest contributions per quantity (k = 1, corner contribution lo / hi, mm)**", "", "| quantity | 1 | 2 | 3 | 4 | 5 |", "|---|---|---|---|---|---|"]
    for q in QS:
        rows.append(f"| {q} | " + " | ".join(f"`{n}` {lo:+.3g} / {hi:+.3g}" for n, lo, hi in out["quantities"][q]["top5"]) + " |")
    rows += ["", "**Runs against the predicted linear corner**", "", "| quantity | linear k = 1 | one-sided k = 1 | observed run extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |", "|---|---|---|---|---|---|"]
    for q in QS:
        e = out["quantities"][q]; ex = e["exceed_linear"]
        rows.append(f"| {q} | {fmt(e['linear_k1'])} | {fmt(e['onesided_k1'])} | {fmt(e['observed'])} ({e['n_runs']}) | {ex['lo']:.3g} / {ex['hi']:.3g} | {', '.join(e['asym_over_10pct'][:10]) or '-'} |")
    (R15 / "tables-15A.md").write_text("\n".join(rows) + "\n")
    print("report written")


if __name__ == "__main__":
    {"inventory": inventory, "corners": corners, "nlcorners": nlcorners, "report": report}[sys.argv[1]]()
