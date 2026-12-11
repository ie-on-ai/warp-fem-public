"""scikit-fem side of the shrinkage cross-code check (physicsnemo's scikit-fem model, READ ONLY; its files are not edited).
The eigenstrain is added by wrapping the model's strain() function in this process: eps_EMC -= s.
Run with the physicsnemo venv python, from warp-fem:  PYTHONDONTWRITEBYTECODE=1 <physicsnemo>/.venv/bin/python scripts/twin_skfem_ref.py N PHI S TV OUT.json
"""
import json
import sys
import time

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
PN = str(_REPO.parent / "physicsnemo")
sys.path.insert(0, f"{PN}/stage1")
sys.path.insert(0, f"{PN}/validation")
import cheng2023_fccsp as base  # noqa: E402
import cheng2023_staged as st  # noqa: E402

n, phi, s, tvname, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
_orig = st.strain


def strain(name, t_ref, T):
    v = _orig(name, t_ref, T)
    return v - s if name == "emc" else v


st.strain = strain
keep = {}
t0 = time.perf_counter()
rounded = st.staged(base.TV[tvname], n, phi, keep=keep)
p = keep["p"]
bot = np.isclose(p[:, 2], 0.0)
uz = keep["u4"][bot, 2] * 1e3
corner = np.flatnonzero(bot & np.isclose(p[:, 0], keep["lx"]) & np.isclose(p[:, 1], keep["lx"]))[0]
centre = np.flatnonzero(bot & np.isclose(p[:, 0], 0) & np.isclose(p[:, 1], 0))[0]
res = dict(n=n, phi=phi, s=s, tv=tvname, ptp=float(np.ptp(uz)), W=float((keep["u4"][centre, 2] - keep["u4"][corner, 2]) * 1e3),
           wall_s=time.perf_counter() - t0)
np.savez(out.replace(".json", ".npz"), p=p, u4=keep["u4"])
json.dump(res, open(out, "w"))
print(json.dumps(res), flush=True)
