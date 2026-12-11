"""08 diagnosis, plate side: which mode is 07's "lowest eigenvalue (the double cos 2 theta mode)"?

Reruns 07's free elastic plate (h = 7.5, 1-um imperfection, as results/07/runs/nl-el-h7.5) with scripts/
chen_nl_plate.py and scripts/chen_nl_run.py's settings, imported and not edited. At every record it adds the six
lowest eigenpairs of K phi = lambda M phi and classifies each mode by the symmetry of its w on the node grid:
  tilt-type   odd about x = 0 or y = 0 (cos theta / sin theta family)
  cos2        even about both axes, antisymmetric under x <-> y
  sin2        odd about both axes (xy)
  round       even about both axes, symmetric under x <-> y (axisymmetric or cos 4 theta)
Written before the run. Prediction: 07's free plate fixes w, w_x, w_y at the centre node (bc_free), so the
two rigid tilts become an elastic degenerate pair of a centre-clamped plate (about 16 D / (R^4 ln(R/h)),
5.8e-5 at step 1); the pair 4.7e-5 is tilt-type, not cos 2 theta.

Usage: python scripts/chen_nls_diag_plate.py
"""
import json
import sys
import time
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf
import chen_nl_plate as nl

OUT = _REPO / "results/08/diag"


def classify(p, vec):
    w = p.node_values(vec, 2, 0)                      # (nx+1, ny+1), grid symmetric about 0
    nrm = np.linalg.norm(w)
    ex = np.linalg.norm(w + w[::-1, :]) / 2 / nrm      # share even about x = 0
    ey = np.linalg.norm(w + w[:, ::-1]) / 2 / nrm
    sw = np.linalg.norm(w + w.T) / 2 / nrm if w.shape[0] == w.shape[1] else float("nan")
    inpl = np.linalg.norm(np.r_[p.node_values(vec, 0, 0).ravel(), p.node_values(vec, 1, 0).ravel()])
    if ex > 0.9 and ey > 0.9:
        kind = "round" if sw > 0.9 else ("cos2" if sw < 0.1 else "mixed")
    elif ex < 0.1 and ey < 0.1:
        kind = "sin2"
    elif min(ex, ey) < 0.1:
        kind = "tilt-type"
    else:
        kind = "mixed"
    return dict(kind=kind, even_x=float(ex), even_y=float(ey), swap_sym=float(sw), inplane_over_w=float(inpl / nrm))


def main():
    w = nl.Wafer(h=7.5, ngauss=6)
    w.set_fixed(w.bc_free())
    w0 = w.imperfection(0.001)
    p = cf.Params()
    m = nl.Model(w, p, ve=False, w0=w0)
    ev = cf.history_P(ve=False, n_cool=60)
    out = {}

    def on_record(name, q, model):
        _, K, _, _ = model.assemble(q, model.T)
        vals, vecs = model.lowest_eig(K, k=6)
        cls = [classify(w, vecs[:, i]) for i in range(vecs.shape[1])]
        out[name] = dict(eig=vals.tolist(), modes=cls)
        print(f"   DIAG {name}: " + "  ".join(f"{v:.3e} {c['kind']}" for v, c in zip(vals, cls)), flush=True)
    t0 = time.perf_counter()
    res = nl.run_events(m, ev, log=lambda s: print(s, flush=True), dTmax=5.0, stab_every=1, on_record=on_record)
    ref = json.load(open(str(_REPO / "results/07/runs/nl-el-h7.5.json")))["records"]
    for k in out:
        out[k]["W"] = res["records"][k]["W"]
        out[k]["W_07"] = ref[k]["W"]
        out[k]["eig_07"] = ref[k].get("eig")
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(dict(tag="diag-plate-el-h7.5", run_s=time.perf_counter() - t0, records=out),
              open(OUT / "plate-el-h7.5.json", "w"), indent=1)
    print("done", {k: (round(v["W"], 6), round(v["W_07"], 6)) for k, v in out.items()}, flush=True)


if __name__ == "__main__":
    main()
