"""Step 1: cross-code check of the warp staged model against the scikit-fem one at the same mesh.

Needs results/03/skfem-ref-n<N>.npz from scripts/cheng_skfem_reference.py (scikit-fem, physicsnemo venv).
Runs the warp model in 'compat' mode (uniform n x n quarter grid, die rounded to cells as scikit-fem does,
one Q2 element per slab) twice:
  'trapz': material tables computed exactly as cheng2023_staged.py does (np.interp + 2001-point trapezoid),
           injected into the warp model (isolates the FEM port);
  'exact': the warp material kernel (exact integral of the piecewise-linear CTE curves), as used later.
Compares every stage's warpage and all vertex displacements.
Usage: python scripts/cheng_crosscheck.py N REF.npz OUT.json
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_warp as cw


def trapz_tables(theta=cw.THETA0, stages=cw.STAGES):
    """cheng2023_staged.py modulus() and strain(), evaluated per stage and part."""
    def modulus(name, T):
        if name in cw.E_CONST:
            return cw.E_CONST[name]
        return float(np.interp(T, *cw.E_T[name])) * 1e3

    def strain(name, t_ref, T):
        if name in cw.A_CONST:
            return cw.A_CONST[name] * (T - t_ref)
        tt = np.linspace(t_ref, T, 2001)
        return float(np.trapezoid(np.interp(tt, *cw.CTE[name]), tt)) * 1e-6

    tb = theta[6]
    temps = {0: cw.T_ROOM, 1: tb, 2: cw.T_EMC}
    refs = dict(sub=cw.T_SUB, die=tb, emc=cw.T_EMC)
    S, P = len(stages), len(cw.PARTS)
    tabE, tabEps, tabE0 = np.zeros((S, P)), np.zeros((S, P)), np.zeros((S, P))
    for s, (_, tc, _, _) in enumerate(stages):
        T = temps[tc]
        for p, (g, m) in enumerate(cw.PARTS):
            tabE[s, p] = modulus(m, T); tabE0[s, p] = modulus(m, cw.T_ROOM); tabEps[s, p] = strain(m, refs[g], T)
    return dict(tabE=tabE, tabEps=tabEps, tabE0=tabE0)


def main():
    n, ref_path, out_path = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    cw.init_warp()
    ref = np.load(ref_path)
    tt = trapz_tables()
    res = dict(n=n, mode="compat", cases=[])
    for name, tv in cw.TV.items():
        m = cw.build_package(tv, n=n, mode="compat")
        t0 = time.perf_counter()
        st = cw.Staged(m)
        t_setup = time.perf_counter() - t0
        row = dict(tv=name, dofs=st.dofs, cells=st.ncell, die_quarter_mm=m.meta["die_quarter_mm"], setup_s=t_setup)
        rref = json.loads(str(ref[f"{name}_row"]))
        p_ref = ref[f"{name}_p"]
        # map scikit-fem vertices to warp nodes by coordinates
        key = lambda a: np.round(a / 1e-7).astype(np.int64)
        wn = {tuple(k): i for i, k in enumerate(key(st.nodes))}
        idx = np.array([wn[tuple(k)] for k in key(p_ref)])
        for mode in ("trapz", "exact"):
            tm = {}
            r = st.run(cw.THETA0, grad=False, tables_override=tt if mode == "trapz" else None, timing=tm)
            d = {}
            for i in range(5):
                s = f"S{i}"
                uw = r["u"][s][idx]                       # [nvert, 3] warp, mm
                us = ref[f"{name}_u{i}"]                  # scikit-fem, mm
                d[s] = dict(warp_ptp=r["stages"][s]["ptp"], skfem_ptp=rref[f"{s}_ptp"],
                            diff_um=r["stages"][s]["ptp"] - rref[f"{s}_ptp"],
                            rel=(r["stages"][s]["ptp"] - rref[f"{s}_ptp"]) / rref[f"{s}_ptp"],
                            max_abs_u_diff_um=float(np.abs(uw - us).max() * 1e3),
                            max_abs_u_um=float(np.abs(us).max() * 1e3),
                            warp_rel_residual=r["stages"][s]["rel_residual"])
            row[mode] = dict(stages=d, timings=tm)
            print(json.dumps(dict(tv=name, mode=mode, **{s: (round(v["warp_ptp"], 6), round(v["skfem_ptp"], 6), f"{v['rel']:+.2e}",
                                                              f"maxdu {v['max_abs_u_diff_um']:.2e} um") for s, v in d.items()},
                                  total_s=round(tm["total"], 2))), flush=True)
        row["skfem_wall_s"] = rref["wall_s"]
        res["cases"].append(row)
        with open(out_path, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
