"""Step 1 add-on: how much do the stage values move when only the sparse direct solver's ordering and
pivoting change? (warp model, compat n=12, TV1.) Usage: python scripts/cheng_solver_roundoff.py N"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import cheng_warp as cw

cw.init_warp()
n = int(sys.argv[1])
st = cw.Staged(cw.build_package(cw.TV["TV1"], n=n, mode="compat"))
a = st.run(cw.THETA0, ksolver="splu")
b = st.run(cw.THETA0, ksolver="default")
for s in a["stages"]:
    pa, pb = a["stages"][s]["ptp"], b["stages"][s]["ptp"]
    print(json.dumps(dict(stage=s, symmetric_mmd=pa, default_colamd=pb, rel=(pa - pb) / pb,
                          rel_residual=(a["stages"][s]["rel_residual"], b["stages"][s]["rel_residual"]))))
