"""Step 4: dW/dtheta of the final warpage by tape + adjoints through the staged solves, checked by
central finite differences, and ranked by normalised sensitivity. Also the AD vs FD cost (step 6).

W = w(centre) - w(corner) on the substrate bottom after mould cure (S4), um; it equals the bottom
peak-to-valley (the earlier report's definition) whenever the extremes are the centre and the corner,
which is checked at every run. Only the stages W depends on are solved (S1, S3, S4).
Usage: python scripts/cheng_gradients.py OUT.json MODE:N:NZ TV [TV ...]   (env NO_FD=1: AD only, no warm-up)
"""
import json
import os
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_warp as cw

NEED = ("S4",)
STEPS = {"rel": () if os.environ.get("NO_FD") else (1e-2, 1e-3)}  # relative central-difference steps (T_bond: relative to 217 C)


def main():
    out, spec, tvs = sys.argv[1], sys.argv[2], sys.argv[3:]
    mode, n, nz = spec.split(":")
    cw.init_warp()
    res = dict(spec=spec, params=cw.PARAMS, theta0=cw.THETA0.tolist(), steps=STEPS["rel"], tvs=[])
    for tvname in tvs:
        st = cw.Staged(cw.build_package(cw.TV[tvname], n=int(n), mode=mode, nz_per_slab=int(nz)))
        if STEPS["rel"]:
            st.run(cw.THETA0, grad=True, need=NEED)  # warm-up (kernels compiled or loaded)
        tm_ad = {}
        ad = st.run(cw.THETA0, grad=True, need=NEED, timing=tm_ad)
        tm_fw = {}
        fw = st.run(cw.THETA0, grad=False, need=NEED, timing=tm_fw)
        W0 = ad["W"]
        ptp = ad["stages"]["S4"]["ptp"]
        assert abs(ptp - abs(W0)) < 1e-9 * abs(W0), (ptp, W0)
        fd, fd_time = {}, {}
        for h in STEPS["rel"]:
            t0 = time.perf_counter()
            g = np.zeros(len(cw.PARAMS))
            for i, name in enumerate(cw.PARAMS):
                d = h * cw.THETA0[i]
                tp, tmn = cw.THETA0.copy(), cw.THETA0.copy()
                tp[i] += d; tmn[i] -= d
                rp = st.run(tp, need=NEED); rm = st.run(tmn, need=NEED)
                for r_ in (rp, rm):
                    assert abs(r_["stages"]["S4"]["ptp"] - abs(r_["W"])) < 1e-9 * abs(r_["W"])
                g[i] = (rp["W"] - rm["W"]) / (2 * d)
            fd[h] = g.tolist(); fd_time[h] = time.perf_counter() - t0
        th = cw.THETA0
        norm = th / W0 * ad["grad"]
        norm[6] = (th[6] - cw.T_ROOM) / W0 * ad["grad"][6]   # T_bond: per 1 % of the cooling range T_bond - 25 C
        row = dict(tv=tvname, dofs=st.dofs, W=W0, W_forward_only=fw["W"], ptp=ptp, ad=ad["grad"].tolist(),
                   fd={str(k): v for k, v in fd.items()},
                   rel_err_ad_vs_fd={str(h): ((ad["grad"] - np.array(v)) / np.array(v)).tolist() for h, v in fd.items()},
                   normalised=norm.tolist(), normalised_T_bond_per_degC_over_T=float(th[6] / W0 * ad["grad"][6]),
                   timings=dict(ad=tm_ad, forward=tm_fw, fd_7_params_s={str(k): v for k, v in fd_time.items()}))
        res["tvs"].append(row)
        print(f"== {tvname} {spec}: W = {W0:.6f} um (ptp {ptp:.6f}), dofs {st.dofs}; AD total {tm_ad['total']:.1f} s "
              f"(forward only {tm_fw['total']:.1f} s), FD 7 params x 2 runs: " +
              ", ".join(f"h={h:g} {t:.1f} s" for h, t in fd_time.items()), flush=True)
        print(f"   {'param':8s} {'AD dW/dth':>16s} " + " ".join(f"{'FD h=' + format(h, 'g'):>16s} {'rel':>9s}" for h in fd)
              + f" {'S (norm.)':>10s}", flush=True)
        for i, name in enumerate(cw.PARAMS):
            line = f"   {name:8s} {ad['grad'][i]:+16.8e} "
            for h, v in fd.items():
                line += f"{v[i]:+16.8e} {(ad['grad'][i] - v[i]) / v[i]:+9.1e} "
            print(line + f"{norm[i]:+10.4f}", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
