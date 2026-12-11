"""Verification ladder (A): adjoint gradients of the twin model against central finite differences on the four
calibration unknowns (emc_cte, emc_E, T_bond and the new cure shrinkage s), at a check point that is NOT the
protocol's truth. Also logs time per forward / per AD pass (first check runs for the ETA).
Usage: .venv/bin/python scripts/twin_grad_check.py OUT.json N DESIGN_IDX TEMP [TEMP ...]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc

CHECK_POINT = np.array([1.05, 0.95, 208.0, 3.0e-4])     # (emc_cte, emc_E, T_bond, shrink): a check point, not the truth
STEPS = (1e-2, 1e-3)                                      # relative steps (T_bond relative to 217 C, s relative to 5e-4)
SCALE = np.array([1.0, 1.0, 217.0, 5.0e-4])


def main():
    out, n, di = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    temps = [int(t) for t in sys.argv[4:]]
    tc.init()
    t0 = time.perf_counter()
    st = tc.make_solver(tc.ALL_DESIGNS[di], n=n)
    print(f"== design {di} {tc.ALL_DESIGNS[di]} N={n} dofs={st.dofs} setup {time.perf_counter() - t0:.1f} s", flush=True)
    res = dict(n=n, design=tc.ALL_DESIGNS[di], check_point=CHECK_POINT.tolist(), rows=[])
    th0 = tc.theta_of(CHECK_POINT)
    tc.evaluate(st, temps[0], th0, grad=True)   # warm-up (kernels)
    for T in temps:
        tm_ad, tm_fw = {}, {}
        ad = tc.evaluate(st, T, th0, grad=True, timing=tm_ad)
        fw = tc.evaluate(st, T, th0, grad=False, timing=tm_fw)
        g_ad = ad["grad"][tc.UNK]
        fd = {}
        for h in STEPS:
            g = np.zeros(4)
            for i in range(4):
                d = h * SCALE[i]
                up, dn = CHECK_POINT.copy(), CHECK_POINT.copy()
                up[i] += d; dn[i] -= d
                wp_, wm_ = tc.evaluate(st, T, tc.theta_of(up))["W"], tc.evaluate(st, T, tc.theta_of(dn))["W"]
                g[i] = (wp_ - wm_) / (2 * d)
            fd[h] = g
        best = np.min([np.abs((g_ad - fd[h]) / fd[h]) for h in STEPS], axis=0)
        row = dict(T=T, W=ad["W"], W_forward=fw["W"], ptp=ad["ptp"], ad=g_ad.tolist(), fd={str(h): fd[h].tolist() for h in STEPS},
                   rel_diff_best_step=best.tolist(), t_ad=tm_ad["total"], t_fw=tm_fw["total"], rss_gb=tc.peak_rss_gb())
        res["rows"].append(row)
        print(f"-- T={T} W={ad['W']:.6f} (fw {fw['W']:.6f}) ptp={ad['ptp']:.6f}  AD {tm_ad['total']:.1f} s  forward {tm_fw['total']:.1f} s  rss {tc.peak_rss_gb():.2f} GB", flush=True)
        for i, nm in enumerate(tc.UNK_NAMES):
            print(f"   {nm:8s} AD {g_ad[i]:+.8e}  FD1e-2 {fd[1e-2][i]:+.8e}  FD1e-3 {fd[1e-3][i]:+.8e}  best rel diff {best[i]:.1e}", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
