"""One wafer run of the Chen et al. 2022 model (scripts/chen_fowlp.py); writes results/05/runs/<tag>.json.

Usage: python scripts/chen_run.py TAG key=value ...
  mode=el|ve        elastic or viscoelastic (EMC and PI)           [ve]
  n=16              O-grid elements along the inner square side     [16]
  ncool=120         steps per 3-h cooling (ve)                      [120]
  hist=P|full|paper-pi|paper-mould|debond                           [P]
  stack=P|r16|r16ox|r12ox   paper-replica film stacks (no Cu; with / without SiO2; 16 or 12 um PI)
  films, f_cu, grind_h, mould_h, a_emc1, a_emc2, die_t_scale, emc_shift, emc_slope, emc_Escale, pi_shift,
  pi_slope, E_emc, t_c2, carrier2, a_glass   -> chen_fowlp.Params
  ox_T, cu_T        birth temperature of SiO2 / Cu (default 25 C)
  cool_emc          duration of the cooling after moulding, s (default 3 h)
  nel_c1, nel_mould, nz_gauss, a_frac        discretisation
  uniform_phi       laterally uniform laminate (checks only)
  keep=1            also save the displacement fields of every record (npz)
"""
import json
import sys
import time
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf

OUT = _REPO / "results/05/runs"
PFIELDS = {f for f in cf.Params.__dataclass_fields__}


def parse(argv):
    kv = {}
    for a in argv:
        k, v = a.split("=", 1)
        kv[k] = v
    return kv


def conv(k, v):
    if k in ("films", "carrier2"):
        return v
    if k in ("with_sio2", "with_cu"):
        return v in ("1", "true", "True")
    return float(v)


def history_debond(t_c2_bond=180.0):
    """Sec. 4.3: carrier 2 bonded on the ground wafer at 180 C, cooled to 25 C in 10 min, carrier 1 released.
    Built on a mesh without the ground-off mould (elastic only: an elastic part removed at 25 C leaves the
    same state as if it had never been there; checked by step 3 against the full mesh)."""
    E = cf.Event
    ev = [E("birth", ("c1",), T=cf.T_ROOM), E("birth", ("ox", "cu")),
          E("ramp", T=120.0), E("birth", ("pi",)), E("ramp", T=cf.T_ROOM), E("record", name="step1"),
          E("ramp", T=125.0), E("birth", ("mlow",)), E("ramp", T=cf.T_ROOM), E("record", name="step3"),
          E("ramp", T=t_c2_bond), E("birth", ("c2",)), E("ramp", T=cf.T_ROOM), E("record", name="bonded"),
          E("remove", ("c1",)), E("ramp", T=cf.T_ROOM, dt=0.0), E("record", name="debond")]
    return ev


def main():
    tag = sys.argv[1]
    kv = parse(sys.argv[2:])
    mode = kv.pop("mode", "ve")
    n = int(kv.pop("n", 16))
    ncool = int(kv.pop("ncool", 120))
    hist = kv.pop("hist", "P")
    stack = kv.pop("stack", "P")
    keep = kv.pop("keep", "0") == "1"
    ox_T = float(kv.pop("ox_T")) if "ox_T" in kv else None
    cu_T = float(kv.pop("cu_T")) if "cu_T" in kv else None
    cool_emc = float(kv.pop("cool_emc")) if "cool_emc" in kv else None
    disc = dict(nel_c1=int(kv.pop("nel_c1", 1)), nel_mould=int(kv.pop("nel_mould", 1)), nz_gauss=int(kv.pop("nz_gauss", 2)),
                a_frac=float(kv.pop("a_frac", 0.55)))
    uphi = float(kv.pop("uniform_phi")) if "uniform_phi" in kv else None
    pkw = {k: conv(k, v) for k, v in kv.items() if k in PFIELDS}
    unknown = set(kv) - PFIELDS
    assert not unknown, unknown
    if stack != "P":
        pkw.update(with_cu=False, with_sio2=stack in ("r16ox", "r12ox"), films="embedded" if stack == "r12ox" else "stacked")
    if hist == "debond":
        pkw.setdefault("carrier2", "si")
        pkw["mould_h"] = pkw.get("grind_h", cf.GRIND_H)
    p = cf.Params(**pkw)
    ve = mode == "ve"
    cf.init_warp()
    t0 = time.perf_counter()
    model, phi = cf.wafer_model(p, n=n, ve=ve, uniform_phi=uphi, **disc)
    if hist == "debond":
        # measure on the outer face of carrier 2 (carrier 1 is removed at the end)
        ztop = model.meta["zb"][-1]
        model, phi = None, None
        V, Q, meta = cf.quarter_disk(n, a_frac=disc["a_frac"])
        ph = cf.populated_fraction(V, Q)
        rows = cf.build_stack(p, nel_c1=disc["nel_c1"], nel_mould=disc["nel_mould"])
        meta = dict(meta, meas_z=ztop)
        model = cf.Model(V, Q, rows, lambda sub: cf.comp_arrays(sub, phi=ph), p, None, cf.fixed_quarter,
                         nz_gauss=disc["nz_gauss"], meta=meta)
    t_setup = time.perf_counter() - t0
    if hist == "P":
        ev = cf.history_P(ve=ve, n_cool=ncool, ox_T=ox_T, cu_T=cu_T, cool_emc=cool_emc)
    elif hist == "full":
        ev = cf.history_P(ve=ve, n_cool=ncool, full_cure=True, ox_T=ox_T, cu_T=cu_T)
    elif hist == "paper-pi":
        ev = cf.history_paper("pi", ve=ve, n_cool=ncool)
    elif hist == "paper-mould":
        ev = cf.history_paper("mould", ve=ve, n_cool=ncool)
    elif hist == "debond":
        ev = history_debond()
    else:
        raise ValueError(hist)
    sol = cf.Solver(model)
    t0 = time.perf_counter()
    run = sol.run(ev, keep_fields=keep)
    t_run = time.perf_counter() - t0
    res = dict(tag=tag, mode=mode, n=n, ncool=ncool, hist=hist, stack=stack, params=p.__dict__, ox_T=ox_T, cu_T=cu_T,
               cool_emc=cool_emc, disc=disc, uniform_phi=uphi, records=run["records"], timings=run["timings"],
               counts=run["counts"], meta={k: v for k, v in model.meta.items() if k != "zb"}, zb=model.meta["zb"],
               setup_s=t_setup, run_s=t_run)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(OUT / f"{tag}.json", "w"), indent=1)
    if keep:
        np.savez_compressed(OUT / f"{tag}-fields.npz", nodes=model.nodes, **{f"x_{k}": v for k, v in run["fields"].items()})
    line = " ".join(f"{k}: W={v['W']:+.4f} ptp={v['ptp']:.4f}" for k, v in run["records"].items() if k.startswith("step") or k in ("debond", "bonded"))
    print(f"{tag} [{mode} n={n} dofs={model.dofs} {t_run:.0f}s] {line}", flush=True)


if __name__ == "__main__":
    main()
