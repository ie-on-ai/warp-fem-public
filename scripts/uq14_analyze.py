"""Campaign 14: analysis. Builds the propagation data of 03 and 04 from the job results, the corner jobs, and the verdicts.

  .venv/bin/python scripts/uq14_analyze.py inventory          -> results/14/inventory.md (+ summary printed)
  .venv/bin/python scripts/uq14_analyze.py corners03|corners04 -> results/14/jobs/<c>-corners.jsonl (needs the end runs)
  .venv/bin/python scripts/uq14_analyze.py report03|report04   -> results/14/uq-<c>.json and results/14/tables-<c>.md

File layout (results/14/): jobs/<c>-ends.jsonl (+ 03-rv.jsonl), runs/<c>-ends.w*.jsonl, runs/<c>-rv..., runs/<c>-corners...,
ladder/verify-03-ad.json (nominal W and the 16 adjoint gradients per vehicle), ladder/verify-04-ad.json is not used for slopes
(the step-by-step adjoint runs of 04 are jobs 04-ad-step<k>).
"""
import glob
import json
import re
import sys
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import uq14_logic as L
from uq14_inputs import VARIANT, CHENG_MEAS, CHENG_PRINT_RES, HU_MEAS, HU_PRINT_RES, cheng_inputs, hu_inputs

import os

ROOT = _REPO
R14 = Path(os.environ.get("UQ14_R14", ROOT / "results/14"))      # override only for the synthetic self-test of this script
Q03 = ["W_TV1", "W_TV2", "W_TV3", "dW_EMC", "dW_die"]
NEED03 = dict(W_TV1=["TV1"], W_TV2=["TV2"], W_TV3=["TV3"], dW_EMC=["TV1", "TV2"], dW_die=["TV2", "TV3"])
Q04 = [f"s{k}{q}" for k in range(1, 6) for q in "LSD"]
HU_REL_NUM = 4.5e-5          # 04 mesh study: every value within 4.5e-5 of h = 12.5 mm (results/04-hu2026-foplp.md, Sec. 4.2)


def q03(W: dict) -> dict:
    d = {f"W_{tv}": W[tv] for tv in W}
    if "TV1" in W and "TV2" in W:
        d["dW_EMC"] = W["TV1"] - W["TV2"]
    if "TV2" in W and "TV3" in W:
        d["dW_die"] = W["TV2"] - W["TV3"]
    return d


def load(pattern: str) -> dict:
    recs = {}
    for f in sorted(glob.glob(str(R14 / pattern))):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                recs[r["id"]] = r
    return recs


# ------------------------------------------------------------------------------------------------ inventory
def rel_width(sp):
    lo, hi = sp.interval(1.0)
    ref = abs(sp.nominal - 25.0) if (sp.unit == "C" and sp.name != "T_room") else abs(sp.nominal)
    return (hi - lo) / ref


def inventory():
    out = ["| # | input | nominal | unit | R2 half-width | R3/R4 extent (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    summ = {}
    fb = lambda v: "-" if abs(v) > 1e299 else f"{v:g}"
    for camp, lst in (("03", cheng_inputs()), ("04", hu_inputs())):
        out.append(f"| | **{camp}** | | | | | | | | | | | |")
        cnt = {}
        for i, sp in enumerate(lst, 1):
            lo, hi = sp.interval(1.0)
            cnt[sp.rule] = cnt.get(sp.rule, 0) + 1
            out.append(f"| {camp}-{i} | `{sp.name}`{' (' + sp.vehicle + ')' if sp.vehicle else ''} | {sp.nominal:g} | {sp.unit} | {sp.e2:.4g} | {sp.e_lo:.4g} / {sp.e_hi:.4g} | "
                       f"[{lo:.5g}, {hi:.5g}] | [{fb(sp.bound_lo)}, {fb(sp.bound_hi)}] | {sp.rule} | {sp.flag} | {sp.cls} | {sp.source} | {sp.reason} |")
        wide = sorted(lst, key=lambda s: -rel_width(s))[:5]
        summ[camp] = dict(count=len(lst), by_rule=cnt, widest=[(s.name, round(rel_width(s), 3)) for s in wide])
    (R14 / "inventory.md").write_text("\n".join(out) + "\n")
    print(json.dumps(summ, indent=1, default=str))


# ------------------------------------------------------------------------------------------------ 03
def numerics03():
    """u_num per quantity: the Richardson correction factor of TV1 (mesh study) applied to the N12 - N24 difference of each vehicle."""
    txt = open(ROOT / "results/03/first-run/mesh-summary.txt").read()
    w12 = float(re.search(r"aligned:12:1\s+\d+\s+[\d.]+\s+([\d.]+)", txt).group(1))
    w24_1 = float(re.search(r"aligned:24:1\s+\d+\s+[\d.]+\s+([\d.]+)", txt).group(1))
    winf = float(re.search(r"Richardson W_inf = ([\d.]+)", txt).group(1))
    f = (w12 - winf) / (w12 - w24_1)
    n24 = {r["tv"]: r["W"] for r in json.load(open(ROOT / "results/03/first-run/forward-n24-baseline.json"))["runs"]}
    n24["TV1"] = w24_1
    lad = json.load(open(R14 / "ladder/verify-03-ad.json"))
    n12 = lad["W"]
    dW12, dW24 = q03(n12), q03(n24)
    u = {q: f * abs(dW12[q] - dW24[q]) for q in Q03}
    return u, dict(f_richardson=f, W12=n12, W24=n24, W_inf_TV1=winf, u_num=u)


def build03():
    lad = json.load(open(R14 / "ladder/verify-03-ad.json"))
    W0 = lad["W"]
    specs = {sp.name: sp for sp in cheng_inputs()}
    recs = load("runs/03-ends.w*.jsonl")
    ends = {}
    for n, sp in specs.items():
        ends[n] = {}
        for end in ("lo", "hi"):
            r = recs.get(f"03-{n}-{end}")
            if r is None or "error" in r:
                continue
            W = dict(W0)
            W.update({tv: v["W"] for tv, v in r["res"].items()})
            ends[n][end] = q03(W)
    ad = {q: {} for q in Q03}
    for n in lad["grad"]["TV1"]:
        g = {tv: lad["grad"][tv][n] for tv in ("TV1", "TV2", "TV3")}
        for tv in g:
            ad[f"W_{tv}"][n] = g[tv]
        ad["dW_EMC"][n] = g["TV1"] - g["TV2"]
        ad["dW_die"][n] = g["TV2"] - g["TV3"]
    P = dict(specs=specs, q0=q03(W0), ends=ends, ad=ad)
    return P, recs


def observed03():
    obs = {q: [] for q in Q03}
    extra = {}
    for pat in ("runs/03-ends.w*.jsonl", "runs/03-rv.w*.jsonl", "runs/03-corners.w*.jsonl"):
        for r in load(pat).values():
            if "error" in r:
                continue
            W = {tv: v["W"] for tv, v in r["res"].items()}
            for q, v in q03(W).items():
                obs[q].append((v, r["id"]))
            for tv, v in r["res"].items():
                extra[(r["id"], tv)] = abs(v["ptp"] - v["W"])
    return obs, extra


def measured03():
    A, B = {}, {}
    m = CHENG_MEAS
    r = CHENG_PRINT_RES
    for tv in ("TV1", "TV2", "TV3"):
        A[f"W_{tv}"] = (m[tv]["lo"] - r, m[tv]["hi"] + r)
        B[f"W_{tv}"] = (m[tv]["mean"] - r, m[tv]["mean"] + r)
    A["dW_EMC"] = (m["TV1"]["lo"] - m["TV2"]["hi"] - 2 * r, m["TV1"]["hi"] - m["TV2"]["lo"] + 2 * r)
    A["dW_die"] = (m["TV2"]["lo"] - m["TV3"]["hi"] - 2 * r, m["TV2"]["hi"] - m["TV3"]["lo"] + 2 * r)
    B["dW_EMC"] = (m["TV1"]["mean"] - m["TV2"]["mean"] - 2 * r, m["TV1"]["mean"] - m["TV2"]["mean"] + 2 * r)
    B["dW_die"] = (m["TV2"]["mean"] - m["TV3"]["mean"] - 2 * r, m["TV2"]["mean"] - m["TV3"]["mean"] + 2 * r)
    return A, B


def corners03():
    P, _ = build03()
    jobs = []
    for q in Q03:
        for d in ("min", "max"):
            jobs.append(dict(id=f"03-corner-{q}-{d}", x=L.corner_point(P, q, d), vehicles=NEED03[q], n=12))
    (R14 / "jobs").mkdir(exist_ok=True)
    with open(R14 / "jobs/03-corners.jsonl", "w") as fh:
        for j in jobs:
            fh.write(json.dumps(j) + "\n")
    print(f"{len(jobs)} corner jobs written")


def report(camp):
    if camp == "03":
        P, recs = build03()
        qs = Q03
        u_num, num_info = numerics03()
        obs_raw, extra = observed03()
        magnitude = False
        measA, measB = measured03()
        tiers = dict(A=measA, B=measB)
    else:
        P, recs = build04()
        qs = Q04
        obs_raw = observed04()
        u_num = {q: HU_REL_NUM * abs(P["q0"][q]) for q in qs}
        num_info = dict(rel=HU_REL_NUM)
        magnitude = True
        tiers = dict(A=measured04())
    missing = []
    for n, sp in P["specs"].items():
        lo1, hi1 = sp.interval(1.0)
        for end, v in (("lo", lo1), ("hi", hi1)):
            if v != sp.nominal and end not in P["ends"][n]:
                missing.append(f"{n}-{end}")
    out = dict(campaign=camp, numerics=num_info, quantities={}, missing_ends=missing)
    for q in qs:
        vals = [v for v, _ in obs_raw[q]]
        observed = (min(vals), max(vals)) if vals else None
        lin = L.predicted(P, q, 1.0, "linear")
        one = L.predicted(P, q, 1.0, "onesided")
        ent = dict(q0=P["q0"][q], u_num=u_num[q], linear_k1=lin, onesided_k1=one, observed=observed, n_runs=len(vals),
                   exceed_linear=dict(lo=max(0.0, lin[0] - observed[0]) if observed else None, hi=max(0.0, observed[1] - lin[1]) if observed else None),
                   top5=L.top_contributors(P, q, 5), asym={n: a for n, a in L.asymmetry(P, q).items()}, tiers={})
        ent["asym_over_10pct"] = sorted([n for n, a in ent["asym"].items() if a["asym"] > 0.10], key=lambda n: -ent["asym"][n]["asym"])
        for t, meas in tiers.items():
            if camp == "03":
                m = meas[q]
            else:
                m = meas[q]
            ent["tiers"][t] = L.verdict(P, q, m, observed=observed, u_num=u_num[q], magnitude=magnitude)
        out["quantities"][q] = ent
    out["Um_star_campaign"] = {t: max(out["quantities"][q]["tiers"][t]["U_m_star"] for q in qs) for t in tiers}
    json.dump(out, open(R14 / (f"uq-{camp}-A1.json" if VARIANT == "A1" and camp == "04" else f"uq-{camp}.json"), "w"), indent=1, default=lambda o: None if o is None else (float(o) if isinstance(o, (np.floating,)) else str(o)))
    write_tables(camp + ("-A1" if VARIANT == "A1" and camp == "04" else ""), out, qs)
    print(f"report {camp} written")


# ------------------------------------------------------------------------------------------------ 04
def qname04(step, q):
    return f"s{step}{q}"


def build04():
    specs = {sp.name: sp for sp in hu_inputs()}
    recs = load("runs/04-ends.w*.jsonl")
    recs.update(load("runs/04-A2-ends.w*.jsonl"))
    nom = recs["04-nominal"]["res"]["steps"]
    q0 = {qname04(k, q): nom[str(k)][q] for k in range(1, 6) for q in "LSD"}
    ends = {}
    for n in specs:
        ends[n] = {}
        for end in ("lo", "hi"):
            rid = f"04-A2-{n}-lo" if (VARIANT == "A1" and n in ("T_diel", "T_rel") and end == "lo") else f"04-{n}-{end}"
            r = recs.get(rid)
            if r is None or "error" in r:
                continue
            st = r["res"]["steps"]
            ends[n][end] = {qname04(k, q): st[str(k)][q] for k in range(1, 6) for q in "LSD"}
    ad = {q: {} for q in Q04}
    for k in range(1, 6):
        r = recs.get(f"04-ad-step{k}")
        if r is None or "error" in r:
            continue
        for q in "LSD":
            ad[qname04(k, q)] = dict(r["res"]["grad"][q])
    return dict(specs=specs, q0=q0, ends=ends, ad=ad), recs


def observed04():
    obs = {q: [] for q in Q04}
    for pat in (("runs/04-ends.w*.jsonl", "runs/04-A2-ends.w*.jsonl", "runs/04-A2-corners.w*.jsonl") if VARIANT == "A1" else ("runs/04-ends.w*.jsonl", "runs/04-corners.w*.jsonl")):
        for r in load(pat).values():
            if "error" in r or r["id"].startswith("04-ad"):
                continue
            if VARIANT == "A1" and r["id"] in ("04-T_diel-lo", "04-T_rel-lo"):
                continue          # outside the A1 box
            st = r["res"]["steps"]
            for k in range(1, 6):
                for q in "LSD":
                    obs[qname04(k, q)].append((st[str(k)][q], r["id"]))
    return obs


def measured04():
    m = {}
    for k in range(1, 6):
        for q in "LSD":
            v, r = HU_MEAS[q][k - 1], HU_PRINT_RES[q]
            m[qname04(k, q)] = (v - r, v + r)
    return m


def corners04():
    P, _ = build04()
    jobs = []
    for q in Q04:
        for d in ("min", "max"):
            jobs.append(dict(id=f"04-{'A2-' if VARIANT == 'A1' else ''}corner-{q}-{d}", x=L.corner_point(P, q, d), h=50.0))
    with open(R14 / ("jobs/04-A2-corners.jsonl" if VARIANT == "A1" else "jobs/04-corners.jsonl"), "w") as fh:
        for j in jobs:
            fh.write(json.dumps(j) + "\n")
    print(f"{len(jobs)} corner jobs written")


# ------------------------------------------------------------------------------------------------ tables
def fmt_iv(iv):
    return "-" if iv is None else f"[{iv[0]:.4g}, {iv[1]:.4g}]"


def write_tables(camp, out, qs):
    rows = []
    for t in out["quantities"][qs[0]]["tiers"]:
        rows.append(f"\n**Measured reading {t}**\n")
        rows.append("| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |")
        rows.append("|---|---|---|---|---|---|---|---|---|")
        for q in qs:
            e = out["quantities"][q]
            v = e["tiers"][t]
            ks = "inf (clipped)" if v["k_star"] == float("inf") else f"{v['k_star']:.3g}"
            rows.append(f"| {q} | {e['q0']:.5g} | {fmt_iv(v['model_k1'])} | {fmt_iv(v['model_k05'])} | {fmt_iv(v['model_k2'])} | {fmt_iv(v['measured'])} | {v['verdict']} | {ks} | {v['U_m_star']:.4g} |")
    rows.append("\n**Five widest contributions per quantity (k = 1, corner contribution lo / hi)**\n")
    rows.append("| quantity | 1 | 2 | 3 | 4 | 5 |")
    rows.append("|---|---|---|---|---|---|")
    for q in qs:
        e = out["quantities"][q]
        rows.append(f"| {q} | " + " | ".join(f"`{n}` {lo:+.3g} / {hi:+.3g}" for n, lo, hi in e["top5"]) + " |")
    rows.append("\n**Runs against the predicted linear corner**\n")
    rows.append("| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |")
    rows.append("|---|---|---|---|---|---|")
    for q in qs:
        e = out["quantities"][q]
        ex = e["exceed_linear"]
        rows.append(f"| {q} | {fmt_iv(e['linear_k1'])} | {fmt_iv(e['onesided_k1'])} | {fmt_iv(e['observed'])} ({e['n_runs']}) | {ex['lo']:.3g} / {ex['hi']:.3g} | {', '.join(e['asym_over_10pct'][:8]) or '-'} |")
    (R14 / f"tables-{camp}.md").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"inventory": inventory, "corners03": corners03, "corners04": corners04}.get(cmd, lambda: report(cmd[-2:]))()
