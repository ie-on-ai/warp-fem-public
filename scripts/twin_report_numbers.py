"""Derived numbers for results/09-twin-calibration.md: mesh-study order, w/h over the truth cases and the prior box, paired
count differences, estimate errors at the end of the sequential order, spread. Analysis only (no FEM).
Usage: .venv/bin/python scripts/twin_report_numbers.py
"""
import itertools
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy.optimize import brentq

import twin_emul as te
import twin_strategies as ts

R = te.ROOT + "/results/09/runs"
H_SUB = 0.016 + 0.016 + 0.045 + 0.018 + 0.045 + 0.018 + 0.010
DES = [(0.430, 0.200), (0.450, 0.200), (0.450, 0.175), (0.400, 0.200), (0.480, 0.200), (0.450, 0.150), (0.450, 0.225),
       (0.400, 0.150), (0.480, 0.225), (0.465, 0.160)]

# ---- mesh study: max cell sizes of 03's aligned meshes (results/03-cheng2023-warp.md section 4) for N = 8, 12, 16
hs = np.array([1.067, 0.680, 0.486])
print("== mesh study (TV1 at the truth values, N = 8, 12, 16; max cell size from 03: 1.067, 0.680, 0.486 mm)")
for T in te.TEMPS:
    W = [json.load(open(f"{R}/lad-mesh-n{n}.json"))["rows"][te.TEMPS.index(T)]["W"] for n in (8, 12, 16)]
    d1, d2 = W[0] - W[1], W[1] - W[2]
    f = lambda p: (hs[0] ** p - hs[1] ** p) / (hs[1] ** p - hs[2] ** p) - d1 / d2
    try:
        p = brentq(f, 0.1, 6.0)
        winf = W[2] - d2 * hs[2] ** p / (hs[1] ** p - hs[2] ** p)
        print(f"T={T}: W = {W[0]:.4f}, {W[1]:.4f}, {W[2]:.4f}; steps {-d1:+.4f}, {-d2:+.4f}; observed order {p:.2f}; Richardson W_inf {winf:.3f}; "
              f"N=8 is {100 * (W[0] - winf) / abs(winf):+.1f} %, N=16 {100 * (W[2] - winf) / abs(winf):+.1f} % of W_inf")
    except ValueError:
        print(f"T={T}: W = {W}; order not defined")

# ---- w/h at the truth (peak-to-valley of the bottom / total thickness) and |W|/h over the prior box corners
d = json.load(open(f"{R}/truth-n8.json"))
print("== small deflection: ptp/h at the truth values, every design and temperature (N = 8)")
mx = 0
for r in d["rows"]:
    h = H_SUB + DES[r["design"]][0]
    mx = max(mx, r["ptp"] * 1e-3 / h)
print(f"max over 30 truth cases of ptp/h = {mx:.3f}")
emu = te.Emulator()
corner = 0.0
for u in itertools.product((-1, 1), repeat=4):
    W = emu.eval_all(np.array(u, float), jac=False)
    for k in range(30):
        corner = max(corner, abs(W[k]) * 1e-3 / (H_SUB + DES[k // 3][0]))
print(f"max |W|/h over the 16 corners of the prior box (lower bound of ptp/h; the emulator has W only): {corner:.3f}")

# ---- counts
S = {k: json.load(open(f"{R}/strat-{k}.json"))["strategies"][k] for k in ("seq", "rand", "all")}
cs, cr = np.array(S["seq"]["counts"]), np.array(S["rand"]["counts"])
print("== counts: seq <= rand in", int((cs <= cr).sum()), "seeds, seq < rand in", int((cs < cr).sum()), ", seq > rand in", int((cs > cr).sum()))
print("paired difference rand - seq: median", np.median(cr - cs), "IQR", np.percentile(cr - cs, [25, 75]))
print("count histogram seq:", {int(k): int((cs == k).sum()) for k in np.unique(cs)})
print("count histogram rand:", {int(k): int((cr == k).sum()) for k in np.unique(cr)})
# bootstrap CI of the median difference and of the two medians (descriptive, not the rule)
rng = np.random.default_rng(5)
bs = [np.median(cr[i]) - np.median(cs[i]) for i in (rng.integers(0, 100, 100) for _ in range(2000))]
print("bootstrap 95 % interval of median(rand) - median(seq):", np.percentile(bs, [2.5, 97.5]))
# estimates at the end (k = 27) and at k = 3, 5, 10: spread of the errors relative to the tolerance
for st in ("seq", "rand"):
    runs = S[st]["runs"]
    for k in (3, 5, 10, 27):
        e = np.array([np.array(r["theta_k"][k - 1]) - te.TRUTH for r in runs]) / ts.TOL
        he = np.array([np.abs(r["held_err_k"][k - 1]).max() for r in runs])
        print(f"{st} k={k}: |err|/tol median {np.round(np.median(np.abs(e), 0), 2)} 95th pct {np.round(np.percentile(np.abs(e), 95, 0), 2)}; "
              f"held-out worst-T error median {np.median(he):.2f} um, 95th {np.percentile(he, 95):.2f} um")
# sequential order: first choices
from collections import Counter
print("sequential first/second/third choices (design, T):", [(Counter(r["order"][i] for r in S["seq"]["runs"]).most_common(1)[0][0] // 3,
      te.TEMPS[Counter(r["order"][i] for r in S["seq"]["runs"]).most_common(1)[0][0] % 3]) for i in range(3)])
# bound hits
hit = 0
for st in ("seq", "rand"):
    for r in S[st]["runs"]:
        for k in range(27):
            th = np.array(r["theta_k"][k])
            if np.any(np.isclose(th, te.PRIOR_LO, rtol=0, atol=1e-6 * te.HALF)) or np.any(np.isclose(th, te.PRIOR_HI, rtol=0, atol=1e-6 * te.HALF)):
                hit += 1
print("fits with an estimate at a domain bound (any k, both strategies, of 5400):", hit)
