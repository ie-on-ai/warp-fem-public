"""Render data for the nonlinear Hu panel (results/06): reporting configuration (quarter, h = 10 mm, free
panel, no gravity), w on the glass bottom at every converged temperature step of the process path, the
stage-end states, the linear P shape at step 5 (same mesh, linear mode) and the flat-table state at step 5.
Usage: python scripts/hu_nl_export_render.py OUT.npz [h=10]"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu
import hu_nl_plate as nl
import hu_nl_run as run


def main():
    out = sys.argv[1]
    h = float(sys.argv[2].split("=")[1]) if len(sys.argv) > 2 else 10.0
    sc = hu.scenario_process("P")
    p = nl.Plate(h=h, full=False)
    p.set_fixed(p.bc_symmetry())
    m = nl.Model(p, sc=sc)
    flat = {}

    def on_stage(name, q, T):
        if name == "step5":
            meas, qq = run.supported(m, q, T, "flat-up", 1.0, print)
            flat["w"] = p.node_values(qq, 2, 0).copy()
            flat["meas"] = meas
    res = nl.run_path(m, log=print, eig_at_stages=True, record_w=True, on_stage=on_stage, eig_every_step=True)
    json.dump(dict(path=res["path"], stages=res["stages"], switches=res["switches"]),
              open(out.replace(".npz", "-path.json"), "w"), indent=1)
    names = [x[0] for x in res["wpath"]]
    Ts = np.array([x[1] for x in res["wpath"]])
    W = np.stack([x[2] for x in res["wpath"]])
    meas = [dict(L=r["L"], S=r["S"], D=r["D"], lam=r.get("lam_min")) for r in res["path"]]
    # linear P on the same mesh, step 5
    pl = nl.Plate(h=h, full=False)
    pl.set_fixed(pl.bc_symmetry())
    ml = nl.Model(pl, sc=hu.scenario_process("P"), linear=True)
    rl = nl.run_path(ml, log=lambda s: None, eig_at_stages=False, check_stab=False)
    wl = pl.node_values(rl["states"]["step5"], 2, 0)
    # Cu-region mask on element centres (for colouring the top)
    cx, cy = 0.5 * (p.xs[1:] + p.xs[:-1]), 0.5 * (p.ys[1:] + p.ys[:-1])
    incu = np.zeros((len(cx), len(cy)), bool)
    for (x0, x1), (y0, y1) in hu.REGIONS:
        incu |= ((cx > x0) & (cx < x1))[:, None] & ((cy > y0) & (cy < y1))[None, :]
    np.savez(out, xs=p.xs, ys=p.ys, W=W, T=Ts, seg=np.array(names), incu=incu, w_lin5=wl, w_flat5=flat["w"],
             meas_path=json.dumps(meas), stages=json.dumps({k: {kk: v[kk] for kk in ("T", "L", "S", "D", "w_over_h")}
                                                            for k, v in res["stages"].items()}),
             flat5=json.dumps({k: flat["meas"][k] for k in ("L", "S", "D", "ptp")}),
             lin5=json.dumps({k: rl["stages"]["step5"][k] for k in ("L", "S", "D")}),
             measured=json.dumps(hu.MEAS))
    print(f"saved {out}: {W.shape[0]} path frames; step5 D {res['stages']['step5']['D']:.1f} um, linear {rl['stages']['step5']['D']:.1f} um, "
          f"flat-up {flat['meas']['D']:.1f} um")


if __name__ == "__main__":
    main()
