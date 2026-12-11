"""Stretch (results/09-protocol-stretch.md): truth FEM with one effect the fitting model lacks, a SECOND shrinkage term:
a post-cure shrinkage eigenstrain s2 of the substrate prepreg (eps_pp -= s2 at every stage, theta[8]). Everything else is
the twin's truth kernel (scripts/twin_core.py, unchanged). This file adds only the kernel and the runs.
Usage: .venv/bin/python scripts/twin_stretch_truth.py OUT.json N MODE [S2]
  MODE 'size': discrepancy W(s2) - W(0) at the protocol truth for a few s2 values, designs 0, 5 and 9 (to size s2; adjoint not needed)
  MODE 'truth': all 10 designs x 3 temperatures at the truth values with the given S2.
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import warp as wp

import twin_core as tc

cw = tc.cw


@wp.kernel
def stretch_tables_kernel(theta: wp.array(dtype=wp.float64), X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64),
                          npts: wp.array(dtype=int), stage_tcode: wp.array(dtype=int), part_mat: wp.array(dtype=int),
                          part_grp: wp.array(dtype=int),
                          tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64),
                          tabE0: wp.array2d(dtype=wp.float64)):
    s, p = wp.tid()
    tb = theta[6]
    tcd = stage_tcode[s]
    Tm = wp.float64(tcd - 100)
    T = wp.where(tcd >= 100, Tm, wp.where(tcd == 0, wp.float64(25.0), wp.where(tcd == 1, tb, wp.float64(175.0))))
    g = part_grp[p]
    tref = wp.where(g == 0, wp.float64(145.0), wp.where(g == 1, tb, wp.float64(175.0)))
    m = part_mat[p]
    k = wp.float64(1000.0)
    E = wp.float64(0.0)
    E0 = wp.float64(0.0)
    eps = wp.float64(0.0)
    if m == 0:
        E = wp.float64(160.0e3)
        E0 = E
        eps = wp.float64(2.8e-6) * (T - tref)
    if m == 1:
        E = wp.float64(121.0e3)
        E0 = E
        eps = wp.float64(16.3e-6) * (T - tref)
    if m == 2:
        E = theta[1] * k * cw.pl_eval(X, Y, npts[0], 0, T)
        E0 = theta[1] * k * cw.pl_eval(X, Y, npts[0], 0, wp.float64(25.0))
        eps = theta[0] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[3], 3, T) - cw.pl_cumint(X, Y, npts[3], 3, tref)) - theta[7]
    if m == 3:
        E = theta[3] * k * cw.pl_eval(X, Y, npts[1], 1, T)
        E0 = theta[3] * k * cw.pl_eval(X, Y, npts[1], 1, wp.float64(25.0))
        eps = theta[2] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[4], 4, T) - cw.pl_cumint(X, Y, npts[4], 4, tref)) - theta[8]
    if m == 4:
        E = k * cw.pl_eval(X, Y, npts[2], 2, T)
        E0 = k * cw.pl_eval(X, Y, npts[2], 2, wp.float64(25.0))
        eps = theta[4] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[5], 5, T) - cw.pl_cumint(X, Y, npts[5], 5, tref))
    tabE[s, p] = E
    tabEps[s, p] = eps
    tabE0[s, p] = E0


def main():
    out, n, mode = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    tc.init(patch=False)
    cw.tables_kernel = stretch_tables_kernel
    th0 = np.append(tc.theta_of(tc.TRUTH), 0.0)
    res = dict(n=n, mode=mode, rows=[])
    if mode == "size":
        for di in (0, 5, 9):
            st = tc.make_solver(tc.ALL_DESIGNS[di], n=n)
            for T in tc.TEMPS:
                base = st.run(th0, need=(tc.MNAME[T],))["W"]
                for s2 in (5e-5, 1e-4, 2e-4):
                    th = th0.copy(); th[8] = s2
                    w = st.run(th, need=(tc.MNAME[T],))["W"]
                    res["rows"].append(dict(design=di, T=T, s2=s2, dW=w - base))
                    print(f"design {di} T={T} s2={s2:.0e}: W {base:+.4f} -> {w:+.4f}  (dW {w - base:+.4f} um)", flush=True)
    else:
        s2 = float(sys.argv[4])
        th = th0.copy(); th[8] = s2
        res.update(s2=s2, theta=th.tolist())
        for di, des in enumerate(tc.ALL_DESIGNS):
            st = tc.make_solver(des, n=n)
            for T in tc.TEMPS:
                r = tc.evaluate(st, T, th)
                res["rows"].append(dict(design=di, T=T, W=r["W"], ptp=r["ptp"]))
                print(f"design {di} T={T}: W={r['W']:+.6f} ptp={r['ptp']:.6f}", flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
