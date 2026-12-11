"""Ladder 4 (mesh study) and 9 (small deflection): W at the protocol's truth values, TV1, aligned mesh N, the three
measurement temperatures (forward only). Also the bottom peak-to-valley and its ratio to the package thickness (w/h).
Usage: .venv/bin/python scripts/twin_lad_mesh.py OUT.json N
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc


def main():
    out, n = sys.argv[1], int(sys.argv[2])
    tc.init()
    t0 = time.perf_counter()
    st = tc.make_solver(tc.DESIGNS[0], n=n)
    h = sum(t for _, t in tc.cw.SUB) + tc.DESIGNS[0][0]
    res = dict(n=n, dofs=st.dofs, setup_s=time.perf_counter() - t0, h_mm=h, rows=[])
    th = tc.theta_of(tc.TRUTH)
    for T in tc.TEMPS:
        t1 = time.perf_counter()
        r = tc.evaluate(st, T, th)
        row = dict(T=T, W=r["W"], ptp=r["ptp"], w_over_h=r["ptp"] * 1e-3 / h, rel_residual=r["rel_residual"], s=time.perf_counter() - t1,
                   rss_gb=tc.peak_rss_gb())
        res["rows"].append(row)
        print(f"N={n} dofs={st.dofs} T={T}: W={r['W']:+.6f} um ptp={r['ptp']:.6f} um w/h={row['w_over_h']:.4f} "
              f"({row['s']:.0f} s, rss {row['rss_gb']:.2f} GB)", flush=True)
        json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
