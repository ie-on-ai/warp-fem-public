"""Step 3: mesh study of the staged package model (warp), one TV, baseline inputs.

'aligned' meshes put grid lines on the die edges (x = 4.3, y = 4.1 mm), so the die area is the same
at every level (the scikit-fem 'compat' mesh rounds it to the cells). Each spec is MODE:N:NZ, with N
elements per quarter side (target size 7.5/N) and NZ elements through each of the 12 slabs.
A spec ending in ':w' solves only the stages the final warpage needs (S1, S3, S4).
Usage: python scripts/cheng_mesh_study.py OUT.json TV SPEC [SPEC ...]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import cheng_warp as cw

out, tvname, specs = sys.argv[1], sys.argv[2], sys.argv[3:]
cw.init_warp()
res = dict(tv=tvname, runs=[])
for spec in specs:
    mode, n, nz, *flag = spec.split(":")
    n, nz = int(n), int(nz)
    need = ("S4",) if flag == ["w"] else None
    t0 = time.perf_counter()
    m = cw.build_package(cw.TV[tvname], n=n, mode=mode, nz_per_slab=nz)
    st = cw.Staged(m)
    t_setup = time.perf_counter() - t0
    tm = {}
    r = st.run(cw.THETA0, timing=tm, need=need)
    row = dict(spec=spec, mode=mode, n=n, nz=nz, cells_xy=(m.meta["nx"], m.meta["ny"]), cells=st.ncell, dofs=st.dofs,
               die_quarter_mm=m.meta["die_quarter_mm"], h_max_xy=float(max(abs(m.xs[1:] - m.xs[:-1]).max(), abs(m.ys[1:] - m.ys[:-1]).max())),
               stages={k: v["ptp"] for k, v in r["stages"].items()}, W=r["W"],
               rel_residual={k: v["rel_residual"] for k, v in r["stages"].items()}, setup_s=t_setup, timings=tm)
    res["runs"].append(row)
    print(json.dumps(dict(spec=spec, dofs=st.dofs, W=round(r["W"], 4), stages={k: round(v, 4) for k, v in row["stages"].items()},
                          s=round(tm["total"], 1), factor_s=round(tm["factor"], 1))), flush=True)
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
