"""Campaign 15A: wrapper around the 05 model (scripts/chen_fowlp.py, imported, not edited) and the 07 plate (read only).

05's inputs are Python module constants and a Params dataclass, so no kernel is copied: before every run the constants
are reset to their stored literals and the inputs that differ from their nominal value are patched (module-level
MAT0, DIES, T_*, PKG, T_ROOM, the PI Prony series, the default radius of quarter_disk). Wherever an input is at its
nominal value the original literal is kept (campaign 14's lesson: fp64 solves react to last-digit changes), so a nominal
run is exactly a run of 05. Process inputs are passed to history_P only when they differ from nominal.

Quantities: signed peak-to-valley W of the outer face of carrier 1 after PI 2 cure, moulding, grinding (step1..3), mm,
sign as 05: + when the edge lies above the centre (copysign(ptp, W_edge), 05's `Ws`). Viscoelastic primary model VE-P.
"""
from __future__ import annotations

import copy
import math
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf
from uq15a_inputs import chen_inputs

SPECS = {s.name: s for s in chen_inputs()}
NOMINAL = {n: s.nominal for n, s in SPECS.items()}
ORIG = dict(MAT0=copy.deepcopy(cf.MAT0), DIES=copy.deepcopy(cf.DIES), T=(cf.T_C1, cf.T_SIO2, cf.T_RDL1, cf.T_PI1, cf.T_RDL2, cf.T_PI2),
            PKG=cf.PKG, T_ROOM=cf.T_ROOM, PI_EI=cf.PI_EI.copy(), PI_EINF=cf.PI_EINF, E0_PI=cf.E0_PI, QD=cf.quarter_disk.__defaults__)


def vector(x: dict | None) -> dict:
    v = dict(NOMINAL)
    if x:
        unknown = set(x) - set(v)
        assert not unknown, unknown
        v.update(x)
    return v


def apply(v: dict):
    """Reset 05's module constants to the stored literals, then patch every input that is not nominal. Returns (Params kwargs, history kwargs)."""
    nom = lambda n: v[n] == NOMINAL[n]
    cf.MAT0.clear(); cf.MAT0.update(copy.deepcopy(ORIG["MAT0"]))
    for i, d in enumerate(ORIG["DIES"]):
        cf.DIES[i].clear(); cf.DIES[i].update(d)
    cf.T_C1, cf.T_SIO2, cf.T_RDL1, cf.T_PI1, cf.T_RDL2, cf.T_PI2 = ORIG["T"]
    cf.PKG, cf.T_ROOM = ORIG["PKG"], ORIG["T_ROOM"]
    cf.PI_EI, cf.PI_EINF, cf.E0_PI = ORIG["PI_EI"].copy(), ORIG["PI_EINF"], ORIG["E0_PI"]
    cf.quarter_disk.__defaults__ = ORIG["QD"]
    M = cf.MAT0
    for m, lab in (("si", "si"), ("cu", "cu"), ("sio2", "sio2")):
        if not nom(f"{m}_E"): M[m]["E"] = v[f"{m}_E"] * 1e3
        if not nom(f"{m}_nu"): M[m]["nu"] = v[f"{m}_nu"]
        if not nom(f"{m}_a"): M[m]["a"] = v[f"{m}_a"] * 1e-6
    if not nom("pi_nu"): M["pi"]["nu"] = v["pi_nu"]
    if not nom("pi_a"): M["pi"]["a"] = v["pi_a"] * 1e-6
    if not nom("emc_nu"): M["emc"]["nu"] = v["emc_nu"]
    for j in (1, 2, 3):
        u = M[f"uf{j}"]
        if not nom("uf_Exy"): u["E"] = ORIG["MAT0"][f"uf{j}"]["E"] * v["uf_Exy"]
        if not nom("uf_Ez"): u["Ez"] = ORIG["MAT0"][f"uf{j}"]["Ez"] * v["uf_Ez"]
        if not nom("uf_Gz"): u["Gz"] = ORIG["MAT0"][f"uf{j}"]["Gz"] * v["uf_Gz"]
        if not nom("uf_nu"): u["nu"] = ORIG["MAT0"][f"uf{j}"]["nu"] * v["uf_nu"]
        if not nom("uf_a"): u["a"] = ORIG["MAT0"][f"uf{j}"]["a"] * v["uf_a"]
    # PI Prony series: one factor on E_inf and every E_i (VE-P takes the PI modulus from it)
    if not nom("pi_Efac"):
        cf.PI_EI = ORIG["PI_EI"] * v["pi_Efac"]
        cf.PI_EINF = ORIG["PI_EINF"] * v["pi_Efac"]
        cf.E0_PI = cf.PI_EINF + cf.PI_EI.sum()
    # geometry (um -> mm)
    keys = ("T_c1", "T_sio2", "T_rdl1", "T_pi1", "T_rdl2", "T_pi2")
    cur = list(ORIG["T"])
    for i, k in enumerate(keys):
        if not nom(k):
            cur[i] = v[k] * 1e-3
    cf.T_C1, cf.T_SIO2, cf.T_RDL1, cf.T_PI1, cf.T_RDL2, cf.T_PI2 = cur
    for j in (1, 2, 3):
        d = cf.DIES[j - 1]
        if not nom(f"die{j}_sx"): d["sx"] = v[f"die{j}_sx"]
        if not nom(f"die{j}_sy"): d["sy"] = v[f"die{j}_sy"]
        if not nom(f"die{j}_t"): d["t"] = v[f"die{j}_t"] * 1e-3
        if not nom(f"die{j}_hb"): d["bump_h"] = v[f"die{j}_hb"] * 1e-3
    if not nom("pkg"): cf.PKG = v["pkg"]
    if not nom("T_room"): cf.T_ROOM = v["T_room"]
    if not nom("R_wafer"):
        qd = list(ORIG["QD"]); qd[0] = v["R_wafer"]; cf.quarter_disk.__defaults__ = tuple(qd)
    pk = {}
    if not nom("emc_a1"): pk["a_emc1"] = v["emc_a1"] * 1e-6
    if not nom("emc_a2"): pk["a_emc2"] = v["emc_a2"] * 1e-6
    if not nom("emc_Tg"): pk["Tg_emc"] = v["emc_Tg"]
    if not nom("emc_Efac"): pk["emc_Escale"] = v["emc_Efac"]
    if not nom("emc_shift"): pk["emc_shift"] = v["emc_shift"]
    if not nom("pi_shift"): pk["pi_shift"] = v["pi_shift"]
    if not nom("f_cu"): pk["f_cu"] = v["f_cu"]
    if not nom("mould_h"): pk["mould_h"] = v["mould_h"] * 1e-3
    if not nom("grind_h"): pk["grind_h"] = v["grind_h"] * 1e-3
    hk = {}
    if not nom("ox_T"): hk["ox_T"] = v["ox_T"]
    if not nom("cu_T"): hk["cu_T"] = v["cu_T"]
    if not nom("pi_T"): hk["pi_T"] = v["pi_T"]
    if not nom("emc_T"): hk["emc_T"] = v["emc_T"]
    if not nom("t_heat"): hk["t_heat"] = v["t_heat"]
    if not nom("t_cool"): hk["t_cool"] = v["t_cool"]
    return pk, hk


def signed_ptp(rec: dict) -> float:
    return math.copysign(rec["ptp"], rec["W"])


def run(x: dict | None, n: int = 12, ncool: int = 120) -> dict:
    """One VE-P forward run (05's `chen_run.py` path) for the inputs x (overrides of NOMINAL)."""
    v = vector(x)
    pk, hk = apply(v)
    t0 = time.perf_counter()
    p = cf.Params(**pk)
    model, _ = cf.wafer_model(p, n=n, ve=True)
    ev = cf.history_P(ve=True, n_cool=ncool, **hk)
    r = cf.Solver(model).run(ev)
    rec = r["records"]
    return dict(n=n, ncool=ncool, dofs=model.dofs, s=time.perf_counter() - t0,
                steps={k: dict(W=signed_ptp(rec[k]), W_edge=rec[k]["W"], ptp=rec[k]["ptp"], rel_residual=rec[k]["rel_residual"]) for k in ("step1", "step2", "step3")})


def run_nl(x: dict | None, h: float = 7.5, ncool: int = 60, imp: float = 0.001) -> dict:
    """07's nonlinear (von Karman) viscoelastic plate with the same inputs (07's defaults: h = 7.5 mm, 60 steps per cooling,
    1-um imperfection), as scripts/chen_nl_run.py without the supports. The plate builds its stack from the same module constants."""
    import chen_nl_plate as nl
    v = vector(x)
    pk, hk = apply(v)
    t0 = time.perf_counter()
    w = nl.Wafer(h=h, ngauss=6, R=cf.quarter_disk.__defaults__[0])
    w.set_fixed(w.bc_free())
    w0 = w.imperfection(imp) if imp > 0 else None
    p = cf.Params(**pk)
    m = nl.Model(w, p, ve=True, linear=False, alpha_scale=1.0, w0=w0)
    ev = cf.history_P(ve=True, n_cool=ncool, **hk)
    res = nl.run_events(m, ev, log=lambda s: None, dTmax=5.0, stab_every=5, on_record=lambda name, q, model: None)
    return dict(h=h, ncool=ncool, s=time.perf_counter() - t0, steps={k: dict(W=res["records"][k]["W"]) for k in ("step1", "step2", "step3")})


def init():
    cf.init_warp()
