"""Check (b): the in-plane homogenisation of the die / bump-underfill / EMC layers.

A free 3 x 3 package patch (36 x 36 mm, no symmetry: the die layout of Fig. 1b is not symmetric) with the
full protocol stack and the elastic protocol history (scripts/chen_fowlp.py, history_P), solved twice on the
same in-plane mesh (grid lines on every die edge, Fig. 1b, Table 1):
  resolved     : each column is a die-1 / die-2 / die-3 column (bump-underfill layer of Table 8, then Si,
                 then EMC) or an EMC column;
  homogenised  : every column is the iso-strain (Voigt) mixture used in the wafer model at populated
                 fraction phi = 1.
Quantity: the curvature of the carrier's outer face, least-squares fit of
w = c0 + c1 x + c2 y + (kxx x^2 + kyy y^2) / 2 + kxy x y over the central package (and over the whole patch);
mean curvature (kxx + kyy) / 2. Same free edges in both, so their ratio measures the homogenisation error.
Rigid-body modes: u = 0 at the bottom centre, u_y = u_z = 0 at (36, 18, 0), u_z = 0 at (18, 36, 0).
Usage: python scripts/chen_patch_check.py OUT.json h_mm [ve]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf

L = 3 * cf.PKG


def fixed_patch(nodes):
    def at(x, y):
        d = np.abs(nodes[:, 0] - x) + np.abs(nodes[:, 1] - y) + np.abs(nodes[:, 2])
        i = int(np.argmin(d)); assert d[i] < 1e-9
        return i
    c, a, b = at(L / 2, L / 2), at(L, L / 2), at(L / 2, L)
    return np.array(sorted([3 * c, 3 * c + 1, 3 * c + 2, 3 * a + 1, 3 * a + 2, 3 * b + 2]))


def fit_curv(nodes, uz, box):
    x0, x1, y0, y1 = box
    s = (nodes[:, 0] >= x0 - 1e-9) & (nodes[:, 0] <= x1 + 1e-9) & (nodes[:, 1] >= y0 - 1e-9) & (nodes[:, 1] <= y1 + 1e-9)
    x = nodes[s, 0] - L / 2; y = nodes[s, 1] - L / 2
    A = np.stack([np.ones_like(x), x, y, x * x / 2, y * y / 2, x * y], 1)
    c, *_ = np.linalg.lstsq(A, uz[s], rcond=None)
    return dict(kxx=float(c[3]), kyy=float(c[4]), kxy=float(c[5]), kmean=float(0.5 * (c[3] + c[4])), npts=int(s.sum()))


def main():
    out_path, h = sys.argv[1], float(sys.argv[2])
    use_ve = len(sys.argv) > 3 and sys.argv[3] == "ve"
    cf.init_warp()
    xb, yb = cf.die_breaks()
    xb = sorted(set(xb) | {6.0}); yb = sorted(set(yb) | {6.0})
    xs = np.unique(np.concatenate([np.array(xb) + k * cf.PKG for k in range(3)]))
    ys = np.unique(np.concatenate([np.array(yb) + k * cf.PKG for k in range(3)]))
    xs = cf.graded(list(xs), h); ys = cf.graded(list(ys), h)
    V, Q, meta = cf.rect_grid(xs, ys)
    cen = V[Q].mean(1)
    coltype = cf.die_column_type(cen[:, 0], cen[:, 1])
    p = cf.Params()
    rows = cf.build_stack(p)
    res = dict(h=h, ve=use_ve, nx=len(xs) - 1, ny=len(ys) - 1, area_fraction_dies=float(np.mean(coltype < 3)),
               runs={})
    for mode in ("resolved", "homogenised"):
        if mode == "resolved":
            comp = lambda sub: cf.comp_arrays(sub, coltype=coltype)
        else:
            comp = lambda sub: cf.comp_arrays(sub, phi=np.ones(len(Q)))
        vm = cf.ve_materials(p, cf.materials(p)) if use_ve else None
        t0 = time.perf_counter()
        model = cf.Model(V, Q, rows, comp, p, vm, fixed_patch, meta=meta)
        run = cf.Solver(model).run(cf.history_P(ve=use_ve), keep_fields=True)
        dt = time.perf_counter() - t0
        b = model.bottom
        rec = dict(dofs=model.dofs, seconds=dt, records={})
        for name, x in run["fields"].items():
            uz = x[2::3][b]
            rec["records"][name] = dict(centre_pkg=fit_curv(model.nodes[b], uz, (12, 24, 12, 24)),
                                        whole=fit_curv(model.nodes[b], uz, (0, L, 0, L)),
                                        rel_residual=run["records"][name]["rel_residual"])
        res["runs"][mode] = rec
        print(mode, json.dumps({k: v["centre_pkg"]["kmean"] for k, v in rec["records"].items()}), f"dofs={model.dofs} {dt:.1f}s", flush=True)
        del model
    for name in res["runs"]["resolved"]["records"]:
        for where in ("centre_pkg", "whole"):
            kr = res["runs"]["resolved"]["records"][name][where]["kmean"]
            kh = res["runs"]["homogenised"]["records"][name][where]["kmean"]
            res.setdefault("ratio_homog_over_resolved", {})[f"{name}/{where}"] = kh / kr
    print(json.dumps(res["ratio_homog_over_resolved"]), flush=True)
    json.dump(res, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
