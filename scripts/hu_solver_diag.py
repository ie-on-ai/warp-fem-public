"""Why the thin layers are plane-stress layers: the closed-form staged check (scripts/hu_staged_check.py
case) on the h = 50 mm mesh with three fp64 solvers, for 3-D solid films (THIN_ET = 0: isotropic 3-D
Hooke in every layer) and for the plane-stress thin layers used in the model (THIN_ET = 1).
Solvers: SuperLU symmetric mode (the model's), SuperLU on the Jacobi-scaled matrix, dense Cholesky
(LAPACK) on the Jacobi-scaled matrix. Reports the worst relative curvature error over the 10 solved
stages. Usage: python scripts/hu_solver_diag.py OUT.json
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import scipy.linalg as sl
import scipy.sparse as sp

import hu_foplp as hu
import hu_staged_check as hc


class DenseChol:
    def __init__(self, K):
        self.d = 1 / np.sqrt(K.diagonal())
        A = K.toarray() * self.d[:, None] * self.d[None, :]
        self.c = sl.cho_factor(A, lower=True, overwrite_a=True, check_finite=False)

    def solve(self, b, trans="N"):
        return self.d * sl.cho_solve(self.c, self.d * b, check_finite=False)


ORIG = hu.ScaledLU
SOLVERS = dict(superlu=lambda K: ORIG(K, scale=False), superlu_scaled=lambda K: ORIG(K, scale=True),
               dense_cholesky_scaled=DenseChol)


def main():
    hu.init_warp()
    sc = hu.scenario_process(name="P-check", whole_layer=True, nu_override=0.3)
    cf = hc.closed_form(sc, sc.theta)
    res = []
    orig = hu.ScaledLU
    for et in (0.0, 1.0):
        for sname, mk in SOLVERS.items():
            hu.THIN_ET = et
            hu.ScaledLU = mk
            st = hu.Staged(hu.build_mesh(50.0), sc)
            t0 = time.perf_counter(); r = st.run(); dt = time.perf_counter() - t0
            hu.ScaledLU = orig
            xy = st.nodes[st.bottom_vtx, :2]
            inner = (xy[:, 0] <= hu.LX / 2 + 1e-9) & (xy[:, 1] <= hu.LY / 2 + 1e-9)
            r2 = (xy ** 2).sum(1)
            errs = {}
            for name in [s["name"] for s in sc.stages if not s.get("analytic")]:
                uz = r["u"][name][:, 2]
                w = uz[st.bottom_vtx] - uz[st.centre]
                A = np.stack([np.ones(inner.sum()), -0.5 * r2[inner]], 1)
                coef, *_ = np.linalg.lstsq(A, w[inner], rcond=None)
                errs[name] = float((coef[1] - cf[name][1]) / cf[name][1])
            worst = max(abs(v) for v in errs.values())
            res.append(dict(thin_et=et, solver=sname, worst_kappa_rel_err=worst, step5=errs["step5"], s=dt, errs=errs))
            print(f"thin layers {'3-D solid' if et == 0 else 'plane stress'} | {sname:22s} | worst |kappa rel err| "
                  f"{worst:.2e} | step5 {errs['step5']:+.2e} | {dt:.1f} s", flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
