"""Derive what the calibration-twin clip shows, from the 09 run files (results/09/runs/strat-seq.json, strat-rand.json).

The run files hold, per seed (100) and per k = 1..27, the estimate theta_k of the four unknowns, the held-out errors and
the criteria flags; they hold no uncertainty (no covariance, no posterior width). So the clip shows, per unknown and k,
the ERROR of the estimate against the twin's known truth in units of the tolerance, |theta_k - truth| / tol (the quantity
the stopping rule tests), not an uncertainty width:
  median and 95th percentile over the 100 seeds, for the gradient-chosen order (seq) and random order (rand),
  k = 0 at the prior centre (both orders start there),
  the fraction of seeds whose criteria hold at k (from the stored flags),
  the median of the stored counts (the rule's count), which the clip marks.

Usage: python3 -I derive.py RUNS_DIR OUT.json      (also writes OUT-steps.csv, one row per strategy and k, for data.mjs)
Constants copied from scripts/twin_emul.py and scripts/twin_strategies.py (tolerances checked against the run files):
  TRUTH = (1.12, 0.86, 213.4, 2.2e-4); prior box (0.7..1.3, 0.7..1.3, 200..220 C, 0..6e-4), centre = its middle;
  TOL = (0.05, 0.11, 9.0 C, 2.1e-4); held-out tolerance 2.0 um. Unknowns: EMC CTE scale (alpha), EMC modulus scale (E),
  T_bond (T_b), cure shrinkage (s).
Percentiles: linear interpolation (numpy's default), written without numpy.
"""
import hashlib
import json
import os
import sys

RUNS, OUT = sys.argv[1], sys.argv[2]
TRUTH = [1.12, 0.86, 213.4, 2.2e-4]
LO, HI = [0.7, 0.7, 200.0, 0.0], [1.3, 1.3, 220.0, 6.0e-4]
CENTRE = [(a + b) / 2 for a, b in zip(LO, HI)]
TOL = [0.05, 0.11, 9.0, 2.1e-4]
HELD_TOL = 2.0
SYMBOLS = ["alpha (EMC CTE scale)", "E (EMC modulus scale)", "T_b (T_bond, C)", "s (cure shrinkage)"]


def pct(xs, p):
    xs = sorted(xs)
    h = (len(xs) - 1) * p / 100
    i = int(h)
    return xs[i] if i + 1 >= len(xs) else xs[i] + (h - i) * (xs[i + 1] - xs[i])


sources, res = {}, {}
for strat, fname in (("seq", "strat-seq.json"), ("rand", "strat-rand.json")):
    b = open(os.path.join(RUNS, fname), "rb").read()
    sources[fname] = hashlib.sha256(b).hexdigest()
    d = json.loads(b)
    assert d["tol"] == TOL and d["held_tol"] == HELD_TOL and d["sigma"] == 1.0 and d["tolscale"] == 1.0
    runs = d["strategies"][strat]["runs"]
    assert len(runs) == 100 and all(len(r["theta_k"]) == 27 and len(r["flags"]) == 27 for r in runs)
    rows = []
    for k in range(0, 28):
        if k == 0:
            errs = [[abs(CENTRE[j] - TRUTH[j]) / TOL[j] for j in range(4)] for _ in runs]
            held, hold = None, 0.0
        else:
            errs = [[abs(r["theta_k"][k - 1][j] - TRUTH[j]) / TOL[j] for j in range(4)] for r in runs]
            held = pct([max(abs(e) for e in r["held_err_k"][k - 1]) / HELD_TOL for r in runs], 50)
            hold = sum(r["flags"][k - 1] for r in runs) / len(runs)
        rows.append(dict(k=k, med=[pct([e[j] for e in errs], 50) for j in range(4)],
                         p95=[pct([e[j] for e in errs], 95) for j in range(4)],
                         median_heldout_over_tol=held, frac_criteria_hold=hold))
    counts = d["strategies"][strat]["counts"]
    res[strat] = dict(rows=rows, count_median=pct(counts, 50), count_q25=pct(counts, 25), count_q75=pct(counts, 75))

out = dict(what="calibration twin: |estimate - truth| / tolerance per unknown against k, median and 95th percentile over 100 seeds",
           not_uncertainty="errors against the twin's known truth, in units of the tolerance; the run files store no uncertainty",
           unknowns=SYMBOLS, truth=TRUTH, tol=TOL, held_tol=HELD_TOL, prior_centre=CENTRE,
           strategies=res, sources_dir=RUNS, sources_sha256=sources)
json.dump(out, open(OUT, "w"), indent=1)
with open(os.path.splitext(OUT)[0] + "-steps.csv", "w") as f:
    f.write("strat,k,a_med,E_med,T_med,s_med,a_p95,E_p95,T_p95,s_p95,hold_pct,count_median\n")
    for strat in ("seq", "rand"):
        for r in res[strat]["rows"]:
            f.write(",".join([strat, str(r["k"])] + [repr(v) for v in r["med"] + r["p95"]] +
                             [str(round(100 * r["frac_criteria_hold"])), repr(res[strat]["count_median"])]) + "\n")
for s in ("seq", "rand"):
    print(s, "count median", res[s]["count_median"], "[", res[s]["count_q25"], res[s]["count_q75"], "]",
          "max p95 over k:", round(max(max(r["p95"]) for r in res[s]["rows"]), 4))
    for r in res[s]["rows"][:11] + [res[s]["rows"][27]]:
        print(f"  k={r['k']:2d} med {[round(v, 3) for v in r['med']]} p95 {[round(v, 3) for v in r['p95']]} hold {r['frac_criteria_hold']:.2f}")
