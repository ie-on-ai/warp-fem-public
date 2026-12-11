"""Applies the hashed rule of results/09-protocol.md to the three strategy runs and prints the tables used in the report.
Usage: .venv/bin/python scripts/twin_verdict.py PREFIX OUT.json    (PREFIX: results/09/runs/strat-  -> strat-seq.json, strat-rand.json, strat-all.json)
"""
import json
import sys

import numpy as np


def stats(c):
    c = np.asarray(c)
    q25, med, q75 = np.percentile(c, [25, 50, 75])
    return dict(median=float(med), q25=float(q25), q75=float(q75), min=int(c.min()), max=int(c.max()), not_reached=int((c == 28).sum()), n=int(c.size),
                mean=float(c.mean()))


def rule(seq, comp):
    s, c = stats(seq), stats(comp)
    a = s["median"] <= 0.7 * c["median"]
    b = s["q75"] < c["q25"]
    cens = s["not_reached"] > 0.25 * s["n"] or c["not_reached"] > 0.25 * c["n"]
    return dict(seq=s, comp=c, a_median_le_0p7=bool(a), b_iqr_disjoint=bool(b), censored_over_25pct=bool(cens),
                fewer=bool(a and b and not cens))


def curve(runs_flags):
    """P(criteria hold at step k) over seeds (flags per step), k = 1..27."""
    F = np.array(runs_flags, float)
    return F.mean(0).tolist()


def main():
    prefix, out = sys.argv[1], sys.argv[2]
    d = {k: json.load(open(f"{prefix}{k}.json")) for k in ("seq", "rand", "all")}
    cnt = {k: d[k]["strategies"][k]["counts"] for k in d}
    res = dict(sigma=d["seq"]["sigma"], tolscale=d["seq"]["tolscale"], stats={k: stats(v) for k, v in cnt.items()},
               seq_vs_rand=rule(cnt["seq"], cnt["rand"]), seq_vs_all=rule(cnt["seq"], cnt["all"]))
    for k in ("seq", "rand"):
        res[f"P_hold_at_k_{k}"] = curve([r["flags"] for r in d[k]["strategies"][k]["runs"]])
    res["paired_diff_rand_minus_seq"] = stats(np.array(cnt["rand"]) - np.array(cnt["seq"]))["median"]
    print(json.dumps({k: res[k] for k in ("stats", "seq_vs_rand", "seq_vs_all")}, indent=1))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
