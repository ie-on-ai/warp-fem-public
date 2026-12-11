"""Summary of the 07 runs against results/07-protocol.md: verification, cases, verdicts, gap fractions,
shape, mesh study, cost. Writes results/07/summary.json and results/07/summary.txt.
Usage: python scripts/chen_nl_summary.py
"""
import json
import math
import re
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import chen_fowlp as cf

R7 = _REPO / "results/07"
R5 = _REPO / "results/05/runs"
STEPS = ["step1", "step2", "step3"]
CASES = ["free", "chuck", "pins", "chuck_flip"]
FIG10_RATIO = 0.42


def load(tag):
    f = R7 / "runs" / f"{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f))
    t = R7 / "runs" / f"{tag}.time"
    if t.exists():
        txt = t.read_text()
        m = re.search(r"(\d+)\s+maximum resident set size", txt)
        r = re.search(r"([\d.]+) real", txt)
        d["rss_GB"] = int(m.group(1)) / 1e9 if m else None
        d["wall_s"] = float(r.group(1)) if r else None
    return d


def lin05(mode):
    d = json.load(open(R5 / f"P-{mode}-n16.json"))
    return {s: math.copysign(d["records"][s]["ptp"], d["records"][s]["W"]) for s in STEPS}


def case_W(d, case, s):
    if case == "free":
        return d["records"][s]["W"], d["records"][s]
    m = d.get("supports", {}).get(s, {}).get(case)
    if not m or "error" in m:
        return None, m
    return m["W"], m


def main():
    S, L = {}, []
    P = lambda *a: L.append(" ".join(str(x) for x in a))
    paper = dict(el=dict(step1=0.175, step2=2.247), ve=dict(step1=0.172, step2=1.473, step3=1.022))
    # verification (a)
    for mode in ("el", "ve"):
        sm, ln = load(f"small-{mode}-h10"), None
        if sm is None:
            continue
        # linear limit: the same run's linear counterpart scales exactly; compare W/alpha with the linear plate
        lin = load(f"lin-{mode}-h10") or load(f"lin-{mode}-h7.5")
        if lin is not None:
            S.setdefault("verify_a", {})[mode] = {s: dict(W_over_alpha=sm["records"][s]["W"] / 1e-3, W_linear_plate=lin["records"][s]["W"],
                                                        linear_mesh=lin["options"]["h"],
                                                        ratio=sm["records"][s]["W"] / 1e-3 / lin["records"][s]["W"]) for s in STEPS}
            P(f"(a) small-load {mode}: " + " ".join(f"{s} {v['ratio']:.5f}" for s, v in S["verify_a"][mode].items()))
    # verification (b)
    for mode in ("el", "ve"):
        lin = load(f"lin-{mode}-h7.5")
        if lin is None:
            continue
        l5 = lin05(mode)
        S.setdefault("verify_b", {})[mode] = {s: dict(plate=lin["records"][s]["W"], solid05=l5[s], rel=lin["records"][s]["W"] / l5[s] - 1) for s in STEPS}
        P(f"(b) linear plate {mode}: " + " ".join(f"{s} {v['plate']:.4f} vs {v['solid05']:.4f} ({v['rel']:+.2e})" for s, v in S["verify_b"][mode].items()))
    # main cases
    S["cases"] = {}
    for mode in ("el", "ve"):
        d = load(f"nl-{mode}-h7.5")
        if d is None:
            continue
        l5 = lin05(mode)
        tab = {}
        for case in CASES:
            row = {}
            for s in STEPS:
                W, m = case_W(d, case, s)
                if W is None:
                    row[s] = dict(error=(m or {}).get("error", "not run"))
                    continue
                meas = cf.MEAS[s]
                f = math.log(l5[s] / W) / math.log(l5[s] / meas) if W > 0 and l5[s] > 0 else None
                row[s] = dict(W=W, ratio_meas=W / meas, agree=abs(W - meas) <= 0.25 * meas, ratio_lin05=W / l5[s], gap_fraction=f,
                              K1=m.get("K1"), K2=m.get("K2"), K_ratio=m.get("K_ratio"), neg=m.get("neg"),
                              ratio_paper=(W / paper[mode][s]) if s in paper[mode] else None)
            tab[case] = row
        S["cases"][mode] = tab
        P(f"== {mode} h=7.5 (05 linear: " + " / ".join(f"{l5[s]:.4f}" for s in STEPS) + ")")
        for case, row in tab.items():
            P(f"  {case:10s} " + "  ".join(
                (f"{s} W={v['W']:+.4f} x{v['ratio_meas']:.2f} {'AGREE' if v['agree'] else '-'} f={v['gap_fraction'] if v['gap_fraction'] is None else round(v['gap_fraction'], 3)} K2/K1={v['K_ratio'] if v['K_ratio'] is None else round(v['K_ratio'], 3)}"
                 if "W" in v else f"{s} {v['error']}") for s, v in row.items()))
        # verdict
        ok = lambda c: all(tab[c][s].get("agree") for s in ("step2", "step3"))
        if ok("free"):
            v = "nonlinearity explains the gap"
        elif any(ok(c) for c in CASES[1:]):
            v = "support/gravity explains the gap (" + ", ".join(c for c in CASES[1:] if ok(c)) + ")"
        else:
            v = "neither explains the gap"
        S["cases"][mode]["verdict"] = v
        P(f"  verdict {mode}: {v}")
        S["cases"][mode]["switches"] = d["switches"]
        S["cases"][mode]["records_free"] = d["records"]
    # mesh study and checks
    S["mesh"] = {}
    for mode, hs in (("el", [15, 10, 7.5, 5]), ("ve", [15, 10, 7.5])):
        rows = {}
        for h in hs:
            d = load(f"nl-{mode}-h{h:g}")
            if d is None:
                continue
            rows[h] = dict(**{s: d["records"][s]["W"] for s in STEPS}, K_ratio2=d["records"]["step2"]["K_ratio"], rss=d.get("rss_GB"), wall=d.get("wall_s"),
                           free_dofs=d["meta"]["free_dofs"])
        S["mesh"][mode] = rows
        for h, v in rows.items():
            P(f"  mesh {mode} h={h:g}: " + " ".join(f"{s} {v[s]:+.5f}" for s in STEPS) + f"  K2/K1 {v['K_ratio2']:.4f} rss {v['rss']} wall {v['wall']}")
    for tag, base in (("nl-ve-h10-c120", "nl-ve-h10"), ("nl-el-h10-k10", "nl-el-h10")):
        d, b = load(tag), load(base)
        if d is None or b is None:
            continue
        rr = {s: d["records"][s]["W"] / b["records"][s]["W"] - 1 for s in STEPS}
        if tag.endswith("k10"):
            for s in STEPS:
                for case in CASES[1:]:
                    Wd, _ = case_W(d, case, s); Wb, _ = case_W(b, case, s)
                    if Wd is not None and Wb is not None:
                        rr[f"{s}/{case}"] = Wd / Wb - 1
        S.setdefault("checks", {})[tag] = rr
        P(f"  check {tag} vs {base}: " + " ".join(f"{k} {v:+.2e}" for k, v in rr.items()))
    S["fig10_K_ratio"] = FIG10_RATIO
    S["cost"] = {}
    for f in sorted((R7 / "runs").glob("*.json")):
        d = load(f.stem)
        S["cost"][f.stem] = dict(rss_GB=d.get("rss_GB"), wall_s=d.get("wall_s"), newton_its=d["stats"].get("newton_its"))
    big = max((v for v in S["cost"].values() if v["rss_GB"]), key=lambda v: v["rss_GB"], default=None)
    if big:
        P(f"  largest peak RSS {big['rss_GB']:.2f} GB")
    json.dump(S, open(R7 / "summary.json", "w"), indent=1, default=float)
    (R7 / "summary.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
