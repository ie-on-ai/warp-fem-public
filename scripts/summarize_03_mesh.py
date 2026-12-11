"""Mesh-study summary: successive differences, observed order and a Richardson estimate from the three
finest in-plane levels (aligned meshes, one element per slab). Usage: python scripts/summarize_03_mesh.py A.json [B.json ...]"""
import json
import sys

import numpy as np
from scipy.optimize import brentq

runs = []
for p in sys.argv[1:]:
    runs += json.load(open(p))["runs"]
ser = sorted([r for r in runs if r["mode"] == "aligned" and r["nz"] == 1], key=lambda r: -r["h_max_xy"])
print(f"{'spec':16s} {'dofs':>8s} {'h_max mm':>9s} {'W um':>10s} {'dW vs prev':>11s} {'s':>7s}")
prev = None
for r in ser:
    d = "" if prev is None else f"{r['W'] - prev:+.4f}"
    print(f"{r['spec']:16s} {r['dofs']:8d} {r['h_max_xy']:9.4f} {r['W']:10.4f} {d:>11s} {r['timings']['total']:7.1f}")
    prev = r["W"]
for r in runs:
    if r not in ser:
        print(f"{r['spec']:16s} {r['dofs']:8d} {r['h_max_xy']:9.4f} {r['W']:10.4f} (not in the in-plane series) {r['timings']['total']:7.1f} s")
(h1, w1), (h2, w2), (h3, w3) = [(r["h_max_xy"], r["W"]) for r in ser[-3:]]
f = lambda p: (w1 - w2) / (w2 - w3) - (h1**p - h2**p) / (h2**p - h3**p)
p = brentq(f, 0.2, 6.0)
C = (w2 - w3) / (h2**p - h3**p)
w_inf = w3 - C * h3**p
print(f"observed order p = {p:.2f} (three finest levels); Richardson W_inf = {w_inf:.3f} um; "
      f"finest level is {100 * (w3 - w_inf) / w_inf:+.2f} % from it, N=12 level {100 * (ser[1]['W'] - w_inf) / w_inf:+.2f} %")
for r in ser:
    print(f"   {r['spec']:16s} {100 * (r['W'] - w_inf) / w_inf:+.2f} % from W_inf")
