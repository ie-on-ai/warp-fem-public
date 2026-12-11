"""Campaign 16: analysis and verdicts under the hashed protocol.

  .venv/bin/python scripts/ve16_analyze.py report      -> results/16/ve-results.json, results/16/tables-16.md
Verdict items at the primary inputs (results/16-protocol.md Sec. 8):
  hold(TV)   : |W_VE - W_measured| <= 10 % of the measured mean (03's hold-out band);
  towards(TV): |W_VE - W_measured| < |W_elastic - W_measured| (the viscoelastic W is closer to the measurement than 03's elastic W);
  trend(d)   : the model trend dW_EMC = W(TV1) - W(TV2) (dW_die = W(TV2) - W(TV3)) is within 10 % of the first vehicle's measured mean of the
               measured trend 8.2 (3.2) um (03 had no formal rule for the trend test; this one is fixed here before the runs).
Robustness: the item is evaluated at the primary and at the eight range-end settings (E0 reading x Tr reading x cooling time); it "holds" only if
no setting changes its value, otherwise "not decidable under the protocol". The two scenarios (E0 at the 25 C modulus, Tr from the onset) are shown beside.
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

from ve16_inputs import HOLDOUT_BAND, MEASURED, N_STEPS, PAPER_ELASTIC, PAPER_VE, SCENARIOS, settings

ROOT = _REPO
R16 = Path(os.environ.get("VE16_R", ROOT / "results/16"))
TVS = ("TV1", "TV2", "TV3")
THICK_MM = dict(TV1=0.168 + 0.430, TV2=0.168 + 0.450, TV3=0.168 + 0.450)


def load():
    recs = {}
    for f in sorted(glob.glob(str(R16 / "runs/*.jsonl"))):
        for l in open(f):
            if l.strip():
                r = json.loads(l)
                recs[r["id"]] = r
    return recs


def elastic():
    return {tv: json.load(open(ROOT / f"results/03/gradients-n12-{tv}.json"))["tvs"][0]["W"] for tv in TVS}


def trends(W):
    return dict(dW_EMC=W["TV1"] - W["TV2"], dW_die=W["TV2"] - W["TV3"])


def items(W, Wel):
    out = {}
    for tv in TVS:
        m = MEASURED[tv]["mean"]
        out[f"hold_{tv}"] = bool(abs(W[tv] - m) <= HOLDOUT_BAND * m)
        out[f"towards_{tv}"] = bool(abs(W[tv] - m) < abs(Wel[tv] - m))
    t = trends(W)
    meas_t = dict(dW_EMC=MEASURED["TV1"]["mean"] - MEASURED["TV2"]["mean"], dW_die=MEASURED["TV2"]["mean"] - MEASURED["TV3"]["mean"])
    band = dict(dW_EMC=HOLDOUT_BAND * MEASURED["TV1"]["mean"], dW_die=HOLDOUT_BAND * MEASURED["TV2"]["mean"])
    for k in t:
        out[f"trend_{k}"] = bool(abs(t[k] - meas_t[k]) <= band[k])
    return out, t, meas_t, band


def report():
    recs = load()
    S = settings()
    Wel = elastic()
    W = {name: {tv: recs[f"16-{tv}-{name}"]["res"]["W"] for tv in TVS if f"16-{tv}-{name}" in recs and "res" in recs[f"16-{tv}-{name}"]} for name in S}
    missing = [f"16-{tv}-{name}" for name in S for tv in TVS if tv not in W[name]]
    out = dict(missing=missing, elastic_03=Wel, measured=MEASURED, paper_ve=PAPER_VE, paper_elastic=PAPER_ELASTIC, settings=S, W=W)
    prim, tp, meas_t, band = items(W["primary"], Wel)
    el_items, el_tr, _, _ = items(Wel, Wel)
    out["elastic_trends"] = el_tr; out["measured_trends"] = meas_t; out["trend_band"] = band
    out["primary_items"] = prim; out["primary_trends"] = tp
    robust = [n for n in S if n not in SCENARIOS and n != "primary"]
    verdict, flips = {}, {}
    for k, v in prim.items():
        fl = [n for n in robust if items(W[n], Wel)[0][k] != v]
        flips[k] = fl
        verdict[k] = dict(primary=v, verdict=("holds" if not fl else "not decidable under the protocol"), flipped_by=fl)
    out["verdict"] = verdict
    out["spread"] = {tv: [min(W[n][tv] for n in ["primary"] + robust), max(W[n][tv] for n in ["primary"] + robust)] for tv in TVS}
    out["trend_spread"] = {k: [min(trends(W[n])[k] for n in ["primary"] + robust), max(trends(W[n])[k] for n in ["primary"] + robust)] for k in tp}
    out["scenarios"] = {n: dict(W=W[n], trends=trends(W[n]), items=items(W[n], Wel)[0]) for n in S if n in SCENARIOS}
    out["w_over_h_final"] = {tv: W["primary"][tv] / (THICK_MM[tv] * 1e3) for tv in TVS}
    # time step (TV1, primary, N = 12)
    ts = {ns: recs[f"16-TV1-primary-ns{ns}"]["res"]["W"] for ns in (30, 60, 240) if f"16-TV1-primary-ns{ns}" in recs and "res" in recs[f"16-TV1-primary-ns{ns}"]}
    ts[N_STEPS] = W["primary"]["TV1"]
    out["timestep"] = dict(W=ts)
    if all(k in ts for k in (60, 120, 240)):
        d1, d2 = ts[60] - ts[120], ts[120] - ts[240]
        p = math.log2(d1 / d2) if d1 * d2 > 0 else None
        out["timestep"].update(order=p, W_richardson=(ts[240] + (ts[240] - ts[120]) / (2 ** p - 1)) if p else None,
                               rel_change_120_to_240=(ts[240] - ts[120]) / ts[120])
    mesh = {n: recs[f"16-TV1-primary{tag}"]["res"]["W"] for n, tag in ((8, "-N8"), (16, "-N16")) if f"16-TV1-primary{tag}" in recs and "res" in recs[f"16-TV1-primary{tag}"]}
    mesh[12] = W["primary"]["TV1"]
    out["mesh"] = dict(W=mesh, rss={n: recs[f"16-TV1-primary{tag}"]["rss_gb"] for n, tag in ((8, "-N8"), (16, "-N16")) if f"16-TV1-primary{tag}" in recs})
    nr = R16 / "mesh-not-run.txt"
    out["mesh"]["not_run"] = nr.read_text().strip() if nr.exists() else None
    out["peak_rss_gb"] = max(r["rss_gb"] for r in recs.values())
    out["n_factor_primary_TV1"] = recs.get("16-TV1-primary", {}).get("res", {}).get("timing", {})
    json.dump(out, open(R16 / "ve-results.json", "w"), indent=1, default=float)
    rows = ["| setting | E0 (GPa) | Tr (C) | t_cool (s) | W TV1 | W TV2 | W TV3 | dW_EMC | dW_die |", "|---|---|---|---|---|---|---|---|---|"]
    rows.append(f"| 03 elastic | | | | {Wel['TV1']:.2f} | {Wel['TV2']:.2f} | {Wel['TV3']:.2f} | {el_tr['dW_EMC']:.2f} | {el_tr['dW_die']:.2f} |")
    for n, s in S.items():
        if all(tv in W[n] for tv in TVS):
            t = trends(W[n])
            rows.append(f"| {n} | {s['E0']/1e3:.3f} | {s['Tr']:.2f} | {s['t_cool']:.0f} | {W[n]['TV1']:.2f} | {W[n]['TV2']:.2f} | {W[n]['TV3']:.2f} | {t['dW_EMC']:.2f} | {t['dW_die']:.2f} |")
    rows.append(f"| measured mean (range) | | | | {MEASURED['TV1']['mean']} ({MEASURED['TV1']['lo']}-{MEASURED['TV1']['hi']}) | {MEASURED['TV2']['mean']} ({MEASURED['TV2']['lo']}-{MEASURED['TV2']['hi']}) | {MEASURED['TV3']['mean']} ({MEASURED['TV3']['lo']}-{MEASURED['TV3']['hi']}) | {meas_t['dW_EMC']:.1f} | {meas_t['dW_die']:.1f} |")
    rows.append(f"| paper viscoelastic FEM | | | | {PAPER_VE['TV1']} | {PAPER_VE['TV2']} | {PAPER_VE['TV3']} | {PAPER_VE['TV1']-PAPER_VE['TV2']:.1f} | {PAPER_VE['TV2']-PAPER_VE['TV3']:.1f} |")
    rows += ["", "| item | primary | verdict | flipped by |", "|---|---|---|---|"]
    for k, v in verdict.items():
        rows.append(f"| {k} | {'yes' if v['primary'] else 'no'} | {v['verdict']} | {', '.join(v['flipped_by']) or '-'} |")
    (R16 / "tables-16.md").write_text("\n".join(rows) + "\n")
    print("report written; missing:", missing)


if __name__ == "__main__":
    {"report": report}[sys.argv[1]]()
