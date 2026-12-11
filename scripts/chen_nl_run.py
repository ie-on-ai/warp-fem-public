"""One run of the nonlinear wafer plate (scripts/chen_nl_plate.py) along model P's staged history (05).

Usage: python scripts/chen_nl_run.py TAG key=value ...
  mode=el|ve      elastic (Table 7 moduli) or viscoelastic EMC and PI (05's Prony/WLF)      [el]
  h=7.5           element size (mm), full wafer                                              [7.5]
  linear=0|1      small-deflection plate (no von Karman terms): verification (b)              [0]
  alpha=1         scale on every CTE: verification (a)                                       [1]
  imp=0.001       amplitude (mm) of the symmetry-breaking stress-free imperfection; 0 = none   [0.001]
  ncool=60        VE time steps per 3-h cooling (heating: 6)                                 [60]
  supports=0|1    at step1/2/3: gravity on the assumed supports (chuck, pins, chuck_flip)      [0]
  kc=10           chuck penalty (N/mm^3); kpin=1e5 (N/mm)
  stab=1          inertia check every stab-th converged step (VE default 5)
  dTmax=5         elastic temperature substep (degC)
  save=1          save q at every record (npz) for the visuals
Writes results/07/runs/TAG.json (+ .npz).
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

OUT = _REPO / "results/07/runs"


def main():
    tag = sys.argv[1]
    o = dict(mode="el", h="7.5", linear="0", alpha="1", imp="0.001", ncool="60", supports="0", kc="10", kpin="1e5",
             stab="", dTmax="5", save="0", ngauss="6")
    for a in sys.argv[2:]:
        k, v = a.split("=", 1)
        assert k in o, k
        o[k] = v
    ve = o["mode"] == "ve"
    h, linear, alpha, imp = float(o["h"]), o["linear"] == "1", float(o["alpha"]), float(o["imp"])
    stab = int(o["stab"]) if o["stab"] else (5 if ve else 1)
    OUT.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)
    t_all = time.perf_counter()
    w = nl.Wafer(h=h, ngauss=int(o["ngauss"]))
    w.set_fixed(w.bc_free())
    w0 = w.imperfection(imp) if imp > 0 else None
    p = cf.Params()
    m = nl.Model(w, p, ve=ve, linear=linear, alpha_scale=alpha, w0=w0)
    log(f"{tag}: mode={o['mode']} h={h} linear={linear} alpha={alpha} imp={imp} ndof={w.ndof} free={w.meta['free_dofs']} "
        f"cells={w.meta['cells_used']} gp_inside={w.meta['inside_gp']}")
    ev = cf.history_P(ve=ve, n_cool=int(o["ncool"]))
    sup = {}
    saved = {}

    def on_record(name, q, model):
        if o["save"] == "1":
            saved[name] = q.copy()
        if o["supports"] == "1" and name in ("step1", "step2", "step3"):
            sup[name] = {}
            for case in ("chuck", "pins", "chuck_flip"):
                try:
                    meas, qs = nl.supported(model, q, case, kc=float(o["kc"]), kpin=float(o["kpin"]), log=log)
                    sup[name][case] = meas
                    if o["save"] == "1":
                        saved[f"{name}_{case}"] = qs.copy()
                except Exception as ex:  # noqa: BLE001
                    sup[name][case] = dict(error=str(ex))
                    log(f"    support {case}: FAILED {ex}")
    t0 = time.perf_counter()
    res = nl.run_events(m, ev, log=log, dTmax=float(o["dTmax"]), stab_every=stab, on_record=on_record)
    t_run = time.perf_counter() - t0
    out = dict(tag=tag, options=o, meta=w.meta, records=res["records"], switches=res["switches"], supports=sup,
               path=res["path"], stats=m.stats, run_s=t_run, total_s=time.perf_counter() - t_all, log=lines)
    json.dump(out, open(OUT / f"{tag}.json", "w"), indent=1, default=float)
    if o["save"] == "1":
        np.savez_compressed(OUT / f"{tag}.npz", h=h, ngauss=int(o["ngauss"]), imp=imp, **{f"q_{k}": v for k, v in saved.items()})
    rr = res["records"]
    log(f"{tag} done ({t_run:.0f} s): " + " ".join(f"{k}: W={rr[k]['W']:+.4f}" for k in ("step1", "step2", "step3") if k in rr))


if __name__ == "__main__":
    main()
