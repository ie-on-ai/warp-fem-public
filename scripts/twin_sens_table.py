"""Applies the hashed rule's arithmetic to the sensitivity and stretch runs (reported only, not verdicts). Usage: .venv/bin/python scripts/twin_sens_table.py"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_verdict as tv

R = str(_REPO / "results/09/runs/")
for name in ("sens-sigma0.5", "sens-sigma2.0", "sens-tol0.5", "sens-tol2.0", "stretch-strat-s4e-4", "stretch-strat-s1e-3"):
    d = json.load(open(R + name + ".json"))
    c = {k: d["strategies"][k]["counts"] for k in ("seq", "rand", "all")}
    s = {k: tv.stats(v) for k, v in c.items()}
    r1, r2 = tv.rule(c["seq"], c["rand"]), tv.rule(c["seq"], c["all"])
    f = lambda k: f"{s[k]['median']:.1f} [{s[k]['q25']:.1f}-{s[k]['q75']:.1f}] 28s:{s[k]['not_reached']}"
    print(f"{name:22s} seq {f('seq'):26s} rand {f('rand'):26s} all {f('all'):22s} | vs rand: median<=0.7x {r1['a_median_le_0p7']}, IQR disjoint {r1['b_iqr_disjoint']}, "
          f">25% censored {r1['censored_over_25pct']} -> {r1['fewer']} | vs all: {r2['fewer']}")
