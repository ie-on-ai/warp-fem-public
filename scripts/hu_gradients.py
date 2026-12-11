"""Gradients of the final (step 5) warpage of model P by tape + adjoints through all 10 solved stages,
checked by central finite differences on two inputs (dielectric CTE: load-type; glass modulus:
stiffness-type), and ranked by normalised sensitivity. results/04-protocol.md, "Gradients".

Usage: python scripts/hu_gradients.py OUT.json H [final=step5]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu

SHOW = ["diel_cte", "diel_E", "cu_cte", "cu_E", "wal_cte", "wal_E", "rel_cte", "rel_E", "glass_cte", "glass_E",
        "T_diel", "T_wal", "T_rel", "cov"]
FD = ["diel_cte", "glass_E"]
STEPS = (1e-2, 1e-3)
FD4_STEP = 5e-2


def main():
    out, h = sys.argv[1], float(sys.argv[2])
    final = sys.argv[3].split("=")[1] if len(sys.argv) > 3 else "step5"
    hu.init_warp()
    sc = hu.scenario_process("P")
    st = hu.Staged(hu.build_mesh(h), sc)
    th0 = sc.theta.copy()
    tm_ad = {}
    ad = st.run(th0, grad=True, timing=tm_ad, final=final, keep_fields=False)
    tm_fw = {}
    fw = st.run(th0, timing=tm_fw, final=final, keep_fields=False)
    W0 = {k: ad["stages"][final][k] for k in "LSD"}
    res = dict(h=h, final=final, dofs=st.dofs, W=W0, W_forward=dict((k, fw["stages"][final][k]) for k in "LSD"),
               params=SHOW, theta0={p: float(th0[hu.PI[p]]) for p in SHOW}, ad={}, fd={}, normalised={},
               timings=dict(ad=tm_ad, forward=tm_fw))
    for k in "LSD":
        g = ad["grad"][k]
        res["ad"][k] = {p: float(g[hu.PI[p]]) for p in SHOW}
        res["normalised"][k] = {p: float(((th0[hu.PI[p]] - 25.0) if p.startswith("T_") else th0[hu.PI[p]]) / W0[k] * g[hu.PI[p]])
                                for p in SHOW}
    with open(out, "w") as fh:            # save as we go (the AD part first)
        json.dump(res, fh, indent=1)
    t0 = time.perf_counter()
    for p in FD:
        res["fd"][p] = {}
        for rel in STEPS:
            d = rel * th0[hu.PI[p]]
            tp, tm_ = th0.copy(), th0.copy()
            tp[hu.PI[p]] += d; tm_[hu.PI[p]] -= d
            rp = st.run(tp, final=final, keep_fields=False); rm = st.run(tm_, final=final, keep_fields=False)
            res["fd"][p][str(rel)] = {k: (rp["stages"][final][k] - rm["stages"][final][k]) / (2 * d) for k in "LSD"}
            with open(out, "w") as fh:
                json.dump(res, fh, indent=1)
    # extra (disclosed in the report, not in the protocol): 4th-order central stencil with a larger step,
    # because the fp64 solve has a round-off floor of ~1e-5 relative (closed-form check), which limits
    # two-point differences of stiffness-type inputs to ~1e-3
    res["fd4"] = {}
    for p in FD:
        d = FD4_STEP * th0[hu.PI[p]]
        vals = {}
        for j in (-2, -1, 1, 2):
            t_ = th0.copy(); t_[hu.PI[p]] += j * d
            vals[j] = st.run(t_, final=final, keep_fields=False)["stages"][final]
        res["fd4"][p] = {k: (-vals[2][k] + 8 * vals[1][k] - 8 * vals[-1][k] + vals[-2][k]) / (12 * d) for k in "LSD"}
    res["timings"]["fd_s"] = time.perf_counter() - t0
    print(f"== P h={h} {final}: W = " + ", ".join(f"{k} {W0[k]:+.4f}" for k in "LSD") +
          f" um, dofs {st.dofs}; AD {tm_ad['total']:.1f} s (forward only {tm_fw['total']:.1f} s; backward "
          f"{tm_ad.get('backward_total', 0):.1f} s for 3 outputs); FD {res['timings']['fd_s']:.1f} s for "
          f"{2 * len(FD) * len(STEPS) + 4 * len(FD)} runs", flush=True)
    for p in FD:
        for rel in STEPS:
            f = res["fd"][p][str(rel)]
            print(f"   FD {p:9s} h={rel:g}: " + "  ".join(f"{k} AD {res['ad'][k][p]:+.9e} FD {f[k]:+.9e} rel "
                                                     f"{(res['ad'][k][p] - f[k]) / f[k]:+.1e}" for k in "LSD"), flush=True)
    for p in FD:
        f = res["fd4"][p]
        print(f"   FD4 {p:9s} d={FD4_STEP:g}: " + "  ".join(f"{k} FD4 {f[k]:+.9e} rel {(res['ad'][k][p] - f[k]) / f[k]:+.1e}" for k in "LSD"), flush=True)
    print(f"   {'param':10s} {'theta0':>9s} " + " ".join(f"{'dW_' + k + '/dth':>15s} {'S_' + k:>8s}" for k in "LSD"))
    order = sorted(SHOW, key=lambda p: -abs(res["normalised"]["D"][p]))
    for p in order:
        print(f"   {p:10s} {th0[hu.PI[p]]:9.4g} " + " ".join(f"{res['ad'][k][p]:+15.6e} {res['normalised'][k][p]:+8.4f}" for k in "LSD"))
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
