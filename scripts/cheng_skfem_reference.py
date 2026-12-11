"""Re-run the scikit-fem staged Cheng 2023 model (another session's code, READ ONLY) to get unrounded
stage values and the bottom-surface vertex displacements, for the warp cross-code check.

Run with the physicsnemo venv, without writing bytecode into that tree:
  PYTHONDONTWRITEBYTECODE=1 ../physicsnemo/.venv/bin/python scripts/cheng_skfem_reference.py N PHI OUT.npz
Nothing under ../physicsnemo is written; the output goes to OUT.npz (this repo).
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

n, phi, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
res = {}
for name, tv in base.TV.items():
    keep = {}
    t0 = time.perf_counter()
    rounded = st.staged(tv, n, phi, keep=keep)
    dt = time.perf_counter() - t0
    p = keep["p"]
    bot = np.isclose(p[:, 2], 0.0)
    row = dict(tv=name, rounded=rounded, wall_s=dt)
    for i in range(5):
        uz = keep[f"u{i}"][bot, 2] * 1e3  # um
        row[f"S{i}_ptp"] = float(np.ptp(uz))
        corner = np.flatnonzero(bot & np.isclose(p[:, 0], keep["lx"]) & np.isclose(p[:, 1], keep["lx"]))[0]
        centre = np.flatnonzero(bot & np.isclose(p[:, 0], 0) & np.isclose(p[:, 1], 0))[0]
        row[f"S{i}_corner_minus_centre"] = float((keep[f"u{i}"][corner, 2] - keep[f"u{i}"][centre, 2]) * 1e3)
        res[f"{name}_u{i}"] = keep[f"u{i}"]
    res[f"{name}_p"] = p
    print(json.dumps(row), flush=True)
    res[f"{name}_row"] = json.dumps(row)
np.savez(out, **res)
