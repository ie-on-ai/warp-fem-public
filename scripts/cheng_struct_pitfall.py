"""The warp.fem cached-struct pitfall, reproduced (coarse mesh, TV1, final warpage W).

fem.integrate refills one cached struct instance per integrand kernel with the field and value
arguments of each call, and the tape keeps a reference to it. With three taped residual integrates of
the same integrand (stages S1, S3, S4), the backward of the earlier ones reads the last call's
arguments. The very first call in a process uses its own struct, so the first AD run is partly right.
cheng_warp.snapshot_struct_args() copies the struct arguments after each taped integrate.
Usage: python scripts/cheng_struct_pitfall.py
"""
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_warp as cw

cw.init_warp()
st = cw.Staged(cw.build_package(cw.TV["TV1"], n=4, mode="aligned"))
fd = []
for i in range(7):
    d = 1e-3 * cw.THETA0[i]
    tp, tm = cw.THETA0.copy(), cw.THETA0.copy()
    tp[i] += d; tm[i] -= d
    fd.append((st.run(tp, need=("S4",))["W"] - st.run(tm, need=("S4",))["W"]) / (2 * d))
fd = np.array(fd)
print("FD h=1e-3        " + " ".join(f"{p}={v:+.5e}" for p, v in zip(cw.PARAMS, fd)))
for snap in (False, True):
    st.snapshot = snap
    for k in range(2):
        g = st.run(cw.THETA0, grad=True, need=("S4",))["grad"]
        print(f"snapshot={snap!s:5s} run {k}: max |AD-FD|/|FD| = {np.max(np.abs((g - fd) / fd)):.1e}  "
              + " ".join(f"{p}={(a - b) / b:+.1e}" for p, a, b in zip(cw.PARAMS, g, fd)), flush=True)
