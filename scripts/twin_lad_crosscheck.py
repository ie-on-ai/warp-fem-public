"""Ladder 2a (cross-code): twin model, compat mesh N = 12 (the scikit-fem mesh), s = 0, stage M025 against the stored
scikit-fem reference (results/03/skfem-ref-n12.npz, stage S4, phi = 0.15 -> baseline). W and every bottom vertex
displacement. Acceptance: relative ptp difference <= 1e-5.
Usage: .venv/bin/python scripts/twin_lad_crosscheck.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc

REF = str(_REPO / "results/03/skfem-ref-n12.npz")


def main():
    out = sys.argv[1]
    tc.init()
    ref = np.load(REF)
    res = dict(ref=REF, accept=1e-5, rows=[])
    for name, tv in tc.cw.TV.items():
        m = tc.cw.build_package(tv, n=12, mode="compat")
        st = tc.cw.Staged(m, stages=tc.STAGES)
        rref = json.loads(str(ref[f"{name}_row"]))
        p_ref = ref[f"{name}_p"]
        key = lambda a: np.round(a / 1e-7).astype(np.int64)
        wn = {tuple(k): i for i, k in enumerate(key(st.nodes))}
        idx = np.array([wn[tuple(k)] for k in key(p_ref)])
        r = st.run(tc.THETA_BASE, need=("M025",))
        uw, us = r["u"]["M025"][idx], ref[f"{name}_u4"]
        ptp = r["stages"]["M025"]["ptp"]
        row = dict(tv=name, dofs=st.dofs, warp_ptp=ptp, skfem_ptp=rref["S4_ptp"], rel_ptp=(ptp - rref["S4_ptp"]) / rref["S4_ptp"],
                   warp_W=r["W"], skfem_W=-rref["S4_corner_minus_centre"],
                   max_du_um=float(np.abs(uw - us).max() * 1e3), max_u_um=float(np.abs(us).max() * 1e3))
        res["rows"].append(row)
        print(f"{name}: ptp warp {ptp:.6f} skfem {rref['S4_ptp']:.6f} rel {row['rel_ptp']:+.2e}; W warp {r['W']:.6f} skfem "
              f"{row['skfem_W']:.6f}; max |du| {row['max_du_um']:.2e} um of {row['max_u_um']:.1f}", flush=True)
    worst = max(abs(r["rel_ptp"]) for r in res["rows"])
    res["worst"] = worst; res["pass"] = bool(worst <= res["accept"])
    json.dump(res, open(out, "w"), indent=1)
    print(f"CROSSCHECK worst rel ptp {worst:.2e} (accept {res['accept']:.0e}) -> {'PASS' if res['pass'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
