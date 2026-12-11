"""Campaign 13: applies 09's rule (twin_verdict.rule) to the N = 16-truth runs and evaluates the three parts of "09's result holds".
Usage: .venv/bin/python scripts/twin13_verdict.py SIGMA_TAG OUT.json
  SIGMA_TAG 1 -> results/13/runs/strat13-{seq,rand,all}.json vs 09 results/09/runs/strat-*.json
  SIGMA_TAG 2 -> results/13/runs/s2-{seq,rand,all}.json     vs 09 results/09/runs/sens-sigma2.0.json
Parts: (a) seq vs all: rule says fewer; (b) seq vs rand: rule says NOT fewer; (c) not-reached <= 25 % in every arm.
Also: success fraction (criteria hold at exactly k) at k = 3 and 6, seq and rand, 13 minus 09, no threshold."""
import json, sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import twin_verdict as tv

R = str(_REPO / "results")


def load(tag):
    if tag == "1":
        n = {k: json.load(open(f"{R}/13/runs/strat13-{k}.json"))["strategies"][k] for k in ("seq", "rand", "all")}
        o = {k: json.load(open(f"{R}/09/runs/strat-{k}.json"))["strategies"][k] for k in ("seq", "rand", "all")}
    else:
        n = {k: json.load(open(f"{R}/13/runs/s2-{k}.json"))["strategies"][k] for k in ("seq", "rand", "all")}
        d = json.load(open(f"{R}/09/runs/sens-sigma2.0.json"))["strategies"]
        o = {k: d[k] for k in ("seq", "rand", "all")}
    return n, o


def pk(blk, k):
    return float(np.mean([r["flags"][k - 1] for r in blk["runs"]]))


def main():
    tag, out = sys.argv[1], sys.argv[2]
    n, o = load(tag)
    res = {}
    for name, d in (("13", n), ("09", o)):
        cnt = {k: d[k]["counts"] for k in d}
        res[name] = dict(stats={k: tv.stats(v) for k, v in cnt.items()}, seq_vs_rand=tv.rule(cnt["seq"], cnt["rand"]), seq_vs_all=tv.rule(cnt["seq"], cnt["all"]))
    r = res["13"]
    a = r["seq_vs_all"]["fewer"]
    b = not r["seq_vs_rand"]["fewer"]
    c = all(r["stats"][k]["not_reached"] <= 0.25 * r["stats"][k]["n"] for k in r["stats"])
    failed = [x for x, ok in (("a", a), ("b", b), ("c", c)) if not ok]
    res["parts"] = dict(a_fewer_than_all=bool(a), b_not_fewer_than_random=bool(b), c_not_reached_le_25pct=bool(c),
                        verdict="holds" if not failed else "does not hold", failed=failed)
    res["success_k"] = {f"k{k}": {s: dict(v13=pk(n[s], k), v09=pk(o[s], k), diff=pk(n[s], k) - pk(o[s], k)) for s in ("seq", "rand")} for k in (3, 6)}
    print(json.dumps(res["parts"]))
    for name in ("13", "09"):
        for k, s in res[name]["stats"].items():
            print(name, k, {x: s[x] for x in ("median", "q25", "q75", "min", "max", "not_reached")})
        print(name, "a-part", {x: res[name]["seq_vs_all"][x] for x in ("a_median_le_0p7", "b_iqr_disjoint", "censored_over_25pct", "fewer")},
              "| vs rand", {x: res[name]["seq_vs_rand"][x] for x in ("a_median_le_0p7", "b_iqr_disjoint", "censored_over_25pct", "fewer")})
    print(json.dumps(res["success_k"]))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
