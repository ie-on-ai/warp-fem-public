"""Forward runs of the staged model (final warpage only: stages S1, S3, S4) at a given mesh, for the
baseline inputs or the fitted values of a calibration result (step 5 check on a finer mesh).
Usage: python scripts/cheng_forward.py OUT.json MODE:N:NZ [CALIB.json|-] TV [TV ...]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import cheng_warp as cw

out, spec, calib, tvs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
mode, n, nz = spec.split(":")
th = cw.THETA0.copy()
src = "baseline"
if calib != "-":
    c = json.load(open(calib))
    for p, v in zip(c["params"], c["fitted"]):
        th[cw.PARAMS.index(p)] = v
    src = calib
cw.init_warp()
res = dict(spec=spec, theta=th.tolist(), source=src, runs=[])
for tv in tvs:
    st = cw.Staged(cw.build_package(cw.TV[tv], n=int(n), mode=mode, nz_per_slab=int(nz)))
    tm = {}
    r = st.run(th, need=("S4",), timing=tm)
    res["runs"].append(dict(tv=tv, W=r["W"], ptp=r["stages"]["S4"]["ptp"], dofs=st.dofs, timings=tm))
    print(json.dumps(dict(tv=tv, W=round(r["W"], 4), dofs=st.dofs, s=round(tm["total"], 1))), flush=True)
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
