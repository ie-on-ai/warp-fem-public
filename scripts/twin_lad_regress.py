"""Ladder 1 (regression): the twin model with s = 0 at 25 C (stage M025) equals 03's S4 computed with 03's original
kernel, TV1-TV3, N = 8 aligned, at the 03 baseline and at the protocol's truth values with s = 0 (T_bond 213.4 etc.).
Acceptance: relative difference of W <= 1e-9 and of every vertex displacement (relative to its max) <= 1e-9.
Usage: .venv/bin/python scripts/twin_lad_regress.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc


def main():
    out = sys.argv[1]
    tc.init(patch=False)
    res = dict(rows=[], accept=1e-9)
    pts = {"baseline": tc.THETA_BASE.copy(), "truth_s0": tc.theta_of([tc.TRUTH[0], tc.TRUTH[1], tc.TRUTH[2], 0.0])}
    for name in ("TV1", "TV2", "TV3"):
        st = tc.cw.Staged(tc.cw.build_package(tc.cw.TV[name], n=8, mode="aligned"), stages=tc.STAGES)
        for pn, th in pts.items():
            tc.unpatch()
            a = st.run(th[:7], need=("S4",))            # 03's kernel, 7 parameters as in 03
            tc.cw.tables_kernel = tc.twin_tables_kernel
            b = st.run(th, need=("M025",))              # twin kernel
            ua, ub = a["u"]["S4"], b["u"]["M025"]
            row = dict(tv=name, point=pn, W03=a["W"], Wtwin=b["W"], rel_W=(b["W"] - a["W"]) / a["W"],
                       max_rel_u=float(np.abs(ua - ub).max() / np.abs(ua).max()))
            res["rows"].append(row)
            print(f"{name} {pn}: W03 {a['W']:.10f} Wtwin {b['W']:.10f} rel {row['rel_W']:+.2e}  max|du|/max|u| {row['max_rel_u']:.2e}", flush=True)
    worst = max(max(abs(r["rel_W"]), r["max_rel_u"]) for r in res["rows"])
    res["worst"] = worst; res["pass"] = bool(worst <= res["accept"])
    json.dump(res, open(out, "w"), indent=1)
    print(f"REGRESSION worst {worst:.2e} (accept {res['accept']:.0e}) -> {'PASS' if res['pass'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
