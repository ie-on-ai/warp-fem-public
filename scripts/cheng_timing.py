"""Step 6: clean single-run timings with nothing else running: forward only, AD (forward + adjoint,
all 7 gradients), and central FD for the 7 parameters at one step (14 forward runs).
Usage: python scripts/cheng_timing.py OUT.json MODE:N:NZ TV"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import cheng_warp as cw

out, spec, tv = sys.argv[1:4]
mode, n, nz = spec.split(":")
t0 = time.perf_counter()
cw.init_warp()
st = cw.Staged(cw.build_package(cw.TV[tv], n=int(n), mode=mode, nz_per_slab=int(nz)))
t_setup = time.perf_counter() - t0
t0 = time.perf_counter()
st.run(cw.THETA0, grad=True, need=("S4",))
t_warm = time.perf_counter() - t0
res = dict(spec=spec, tv=tv, dofs=st.dofs, setup_s=t_setup, warmup_ad_s=t_warm)
tm = {}; st.run(cw.THETA0, need=("S4",), timing=tm); res["forward"] = tm
tm = {}; r = st.run(cw.THETA0, grad=True, need=("S4",), timing=tm); res["ad"] = {k: v for k, v in tm.items() if not k.startswith("adj_rhs")}
t0 = time.perf_counter()
for i in range(7):
    for sgn in (1, -1):
        th = cw.THETA0.copy(); th[i] += sgn * 1e-3 * th[i]
        st.run(th, need=("S4",))
res["fd_7_params_s"] = time.perf_counter() - t0
res["fd_over_ad"] = res["fd_7_params_s"] / res["ad"]["total"]
print(json.dumps(res, indent=1))
json.dump(res, open(out, "w"), indent=1)
