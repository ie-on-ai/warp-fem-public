"""Campaign 12: the joint-variation designs (no model, no outcome channel).

Design A: all 2^6 corners of Rp, Rtop, L, flow scale, lam_scr, dT_room at their campaign-11 range ends (L one-sided: 95, 103 m);
          the other assumed inputs at the primary.  ids A000..A063; bit k of the index = 1 means the high end of factor k.
Design B: 64-point scrambled Sobol (scipy.stats.qmc.Sobol, d=12, seed SEED, random_base2(6)) over the 12 assumed inputs of 11.
          Two-sided ranges: uniform between the ends; one-sided (Rbot, zc_rel, L): between the primary and the variant end;
          delay on if its coordinate >= 0.5.  ids B000..B063.  Diagnostics (diag-*) are not part of it.
Primary: id P.   Import only; `python scripts/joint12_design.py` prints the design and asserts its ranges.
"""
import itertools
import os
import sys

import numpy as np
from scipy.stats import qmc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc  # noqa: E402

SEED = 1212
# campaign 11's ranges (results/11-protocol.md sec. 5; floor_compare.VARIANTS): name -> (key, lo, hi)  ('P' key = in P; '_' = extra)
RANGES = {
    "Rtop": ("Rtop", 0.085, 0.12), "Rbot": ("Rbot", 0.17, 0.13), "zc": ("zc_rel", 0.010, 0.013),
    "Rp": ("Rp", 0.115, 0.245), "L": ("L", 95.0, 103.0), "lev": ("th_lev", 0.004, 0.029),
    "lamscr": ("lam_scr", 1.2, 1.6), "cell": ("dT_cell", -0.5, 0.5), "room": ("dT_room", -0.22, 0.21),
    "delay": ("delay", None, None), "fscale": ("_fscale", 0.95, 1.05), "dtsup": ("_dtsup", -0.1, 0.1),
}
ORDER_B = ["Rtop", "Rbot", "zc", "Rp", "L", "lev", "lamscr", "cell", "room", "delay", "fscale", "dtsup"]   # Sobol column order
FACTORS_A = ["Rp", "Rtop", "L", "fscale", "lamscr", "room"]                                                # bit order of A's index


def _pack(vals):
    """vals: {name: value (delay: bool)} -> (P overrides, extra)."""
    P, extra = {}, dict(fscale=1.0, dtsup=0.0)
    for nm, v in vals.items():
        key = RANGES[nm][0]
        if key == "_fscale":
            extra["fscale"] = float(v)
        elif key == "_dtsup":
            extra["dtsup"] = float(v)
        elif key == "delay":
            P["delay"] = bool(v)
        else:
            P[key] = float(v)
    return P, extra


def design_A():
    out = {}
    for i in range(64):
        vals = {nm: RANGES[nm][2 if (i >> k) & 1 else 1] for k, nm in enumerate(FACTORS_A)}
        out["A%03d" % i] = dict(coords={nm: int((i >> k) & 1) for k, nm in enumerate(FACTORS_A)}, vals=vals)
    return out


def design_B():
    u = qmc.Sobol(d=12, scramble=True, seed=SEED).random_base2(6)
    out = {}
    for i in range(64):
        vals = {}
        for j, nm in enumerate(ORDER_B):
            if nm == "delay":
                vals[nm] = bool(u[i, j] >= 0.5)
            else:
                _, a, b = RANGES[nm]
                vals[nm] = a + u[i, j] * (b - a)     # lo/hi order as listed; for one-sided inputs a = primary, b = variant end
        out["B%03d" % i] = dict(u=u[i].tolist(), vals=vals)
    return out


def all_settings():
    s = {"P": dict(vals={})}
    s.update(design_A())
    s.update(design_B())
    return s


def settings_P(sid):
    """(P dict, extra dict) for a setting id, from the model defaults."""
    P = dict(fc.DEFAULTS)
    ov, extra = _pack(all_settings()[sid]["vals"])
    P.update(ov)
    return P, extra


def check_ranges(sid, P, extra):
    """Assert every assumed input of a setting lies inside campaign 11's range and every other input is at the default."""
    d = fc.DEFAULTS
    for nm, (key, a, b) in RANGES.items():
        if key == "delay":
            continue
        if key == "_fscale":
            v = extra["fscale"]
        elif key == "_dtsup":
            v = extra["dtsup"]
        else:
            v = P[key]
        lo, hi = min(a, b), max(a, b)
        assert lo - 1e-12 <= v <= hi + 1e-12, (sid, nm, v, lo, hi)
    allowed = {RANGES[n][0] for n in RANGES if not RANGES[n][0].startswith("_")}
    for k in P:
        if k not in allowed:
            assert P[k] == d[k], (sid, k, P[k], d[k])


if __name__ == "__main__":
    S = all_settings()
    for sid in S:
        P, extra = settings_P(sid)
        check_ranges(sid, P, extra)
    print("settings", len(S), "(primary + 64 A + 64 B), all inside the ranges of 11")
    a = design_A()
    assert len({tuple(sorted(v["coords"].items())) for v in a.values()}) == 64
    b = design_B()
    print("B delay on:", sum(v["vals"]["delay"] for v in b.values()), "of 64; seed", SEED)
    for sid in ("A000", "A063", "B000", "B001"):
        print(sid, S[sid]["vals"])
