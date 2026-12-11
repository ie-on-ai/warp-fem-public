"""Campaign 15 part C: the input inventory of campaign 11 (Annex 71 floor model) and its mapping onto 11's model parameters.

Every input carries a nominal value, an interval and a rule (results/15C-protocol.md, rules R1 to R4, as in campaign 14):
  R1 the source states a tolerance, accuracy, range, resolution or sample count: use it (never scaled by k).
  R2 read from a figure (none here).
  R3 printed value, no uncertainty stated: a cited public source for the variability of that property class (estimated).
  R4 assumed: a range with a written reason (physical bound, the source's text, or 11's own hashed ranges, results/11-protocol.md sec. 5).
The interval of an input at factor k:  [x0 - e1_lo - k e_lo,  x0 + e1_hi + k e_hi], clipped to the physical bounds.
e1 is the R1 part (never scaled), e is the R3/R4 part (scaled by k). All inputs are epistemic: the value is fixed but unknown for this house.

The model is 11's (scripts/floor_core.py, floor_compare.py: imported, never edited). `to_run` maps an input vector (a dict name -> value; names
not given are at nominal) onto 11's parameter dict P and the two extras (fscale, dtsup) of floor_compare.run_model.
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc  # noqa: E402

SPEC = "specification v1.0, PDF page"
CHAN = "Measurement Channel List.xlsx, sheet MainExperiment_Blind, row"
SHEET = "01_Constructions_TwinHouses.xlsx, sheet `floor`, row"
H11 = "results/11-protocol.md sec. 5"


@dataclass
class Inp15:
    name: str
    nominal: float
    unit: str
    rule: str                  # R1 | R3 | R4 | R1+R4
    flag: str                  # stated | estimated | assumed
    source: str
    reason: str
    cls: str = "epistemic"
    e1_lo: float = 0.0         # R1 half-width below (never scaled)
    e1_hi: float = 0.0
    e_lo: float = 0.0          # R3/R4 half-width below (scaled by k)
    e_hi: float = 0.0
    bound_lo: float = -1e300
    bound_hi: float = 1e300

    def interval(self, k: float = 1.0):
        lo = max(self.nominal - self.e1_lo - k * self.e_lo, self.bound_lo)
        hi = min(self.nominal + self.e1_hi + k * self.e_hi, self.bound_hi)
        return lo, hi


LAYERS = [  # key, name, thickness m, lambda, rho, c, sheet row, thickness rule
    ("conc", "concrete ceiling", 0.220, 2.1, 2400.0, 1000.0, 14),
    ("lev", "levelling fill", 0.024, 0.06, 80.0, 840.0, 13),
    ("pur1", "PUR board", 0.030, 0.025, 80.0, 840.0, 12),
    ("pur2", "bonded PUR panel", 0.033, 0.023, 80.0, 840.0, 11),
    ("scr", "screed", 0.065, 1.4, 2000.0, 1000.0, 10),
]
GENERIC = ("11's hashed +-15 % of the screed conductivity (a 'stated physical spread of screed conductivity', results/11-protocol.md sec. 5), "
           "applied to this printed sheet value with no stated uncertainty")


def inputs() -> list[Inp15]:
    L: list[Inp15] = []
    # ---- pipe and installation
    L.append(Inp15("Rp", 0.15, "mK/W", "R4", "assumed", f"11's primary (wall lambda 0.40 W/mK + water side at Re about 3700), {H11}",
                   "11's hashed range 0.115 to 0.245: wall lambda 0.45 + turbulent water side (low end), wall lambda 0.35 + laminar (high end); PE-RT conductivity is not in the documents",
                   e_lo=0.035, e_hi=0.095, bound_lo=0.05, bound_hi=0.40))
    L.append(Inp15("d_o", 0.017, "m", "R4", "assumed", f"{SPEC} 34 (sec. 3.13): 'Logafix PE-RT 17 x 2.0 mm'",
                   "rounding of the printed integer (+-0.5 mm); the pipe standard's tolerance is not in the documents. The 21 mm reading (the specification's 'internal diameter 17 mm') is a scenario, not an interval",
                   e_lo=0.0005, e_hi=0.0005, bound_lo=0.015, bound_hi=0.020))
    L.append(Inp15("zc_rel", 0.010, "m", "R4", "assumed", f"11's primary: pipe axis above the PUR panel, 1.5 mm mesh clearance, {H11}",
                   "11's hashed one-sided range 10 to 13 mm (pipe clipped on the panel; lifted 3 mm on a clip or rail gives 43.5 mm cover, about the EN 1264-4 minimum); the position is in no file",
                   e_hi=0.003, bound_lo=0.0095, bound_hi=0.0325))
    L.append(Inp15("L", 95.0, "m", "R4", "assumed", f"{SPEC} 35 (Table 15): living 3 circuits, 309 m of pipe of which 24 m through the corridor: (309 - 24) / 3 = 95 m",
                   "11's hashed one-sided range 95 to 103 m (103 = all 309 m / 3)", e_hi=8.0, bound_lo=80.0, bound_hi=110.0))
    L.append(Inp15("p", 0.100, "m", "R4", "assumed", f"{SPEC} 34 (sec. 3.13): 'spacing of 10 cm'",
                   "rounding of the printed value (+-0.5 cm). The area-per-length reading 118 mm (33.6 m2 / 285 m, removed from 11's rule as not a pipe spacing) is a scenario",
                   e_lo=0.005, e_hi=0.005, bound_lo=0.08, bound_hi=0.12))
    # ---- layers (sheet 01_Constructions, `floor`)
    for key, nm, th, lam, rho, c, row in LAYERS:
        if key == "lev":
            L.append(Inp15("th_lev", th, "m", "R1", "stated", f"{SHEET} {row}: 'Levelling Fill' 24 mm, note 'Thickness between 4-29 mm'",
                           "the source states the range itself (4 to 29 mm); 11's hashed range", cls="epistemic", e1_lo=0.020, e1_hi=0.005, bound_lo=0.004, bound_hi=0.040))
        else:
            L.append(Inp15(f"th_{key}", th, "m", "R4", "assumed", f"{SHEET} {row}: {nm} {th*1000:g} mm (printed)",
                           "rounding of the printed integer (+-0.5 mm); the true tolerance (screed thickness especially) is not stated and is probably larger, k* reports the multiple needed",
                           e_lo=0.0005, e_hi=0.0005, bound_lo=0.001, bound_hi=1.0))
    for key, nm, th, lam, rho, c, row in LAYERS:
        if key == "scr":
            L.append(Inp15("lam_scr", lam, "W/mK", "R4", "assumed", f"{SHEET} {row}: screed lambda 1.4 (printed)",
                           "11's hashed range 1.2 to 1.6 (+-15 % stated physical spread of screed conductivity)", e_lo=0.2, e_hi=0.2, bound_lo=0.3, bound_hi=3.0))
        else:
            L.append(Inp15(f"lam_{key}", lam, "W/mK", "R4", "assumed", f"{SHEET} {row}: {nm} lambda {lam:g} (printed)", GENERIC,
                           e_lo=0.15 * lam, e_hi=0.15 * lam, bound_lo=0.5 * lam, bound_hi=2.0 * lam))
    for key, nm, th, lam, rho, c, row in LAYERS:
        L.append(Inp15(f"rho_{key}", rho, "kg/m3", "R4", "assumed", f"{SHEET} {row}: {nm} density {rho:g} (printed)",
                       "11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty",
                       e_lo=0.15 * rho, e_hi=0.15 * rho, bound_lo=0.5 * rho, bound_hi=2.0 * rho))
    for key, nm, th, lam, rho, c, row in LAYERS:
        L.append(Inp15(f"c_{key}", c, "J/kgK", "R4", "assumed", f"{SHEET} {row}: {nm} heat capacity {c:g} (printed)",
                       "11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty",
                       e_lo=0.15 * c, e_hi=0.15 * c, bound_lo=0.5 * c, bound_hi=2.0 * c))
    # ---- surfaces
    L.append(Inp15("Rtop", 0.10, "m2K/W", "R4", "assumed", f"11's primary (ISO 6946 upward flow 0.10), {H11}",
                   "11's hashed range 0.085 to 0.12 from EN 1264-2 (coefficient 8.92 x dT^0.1 over dT 0.5 to 15 K); the sheet's 0.17 is the downward value",
                   e_lo=0.015, e_hi=0.02, bound_lo=0.04, bound_hi=0.17))
    L.append(Inp15("Rbot", 0.17, "m2K/W", "R4", "assumed", f"11's primary (ISO 6946 downward flow 0.17), {H11}",
                   "11's hashed one-sided range 0.13 to 0.17 (0.13 = the horizontal-flow value); the sheet's Rse 0.04 is an outdoor value",
                   e_lo=0.04, bound_lo=0.04, bound_hi=0.17))
    # ---- measured inputs (sensors and meters): offsets are fixed calibration offsets, epistemic
    L.append(Inp15("Tsup_off", 0.0, "K", "R1", "stated", f"{CHAN} 166 (UFH_GF_Tsup): PT100, sensor '±0.015K', acquisition '0.1 K'",
                   "stated accuracies added linearly (0.015 + 0.1 = 0.115 K) as one fixed offset; random noise averaged over the period is a separate item (aleatory, not propagated)",
                   e1_lo=0.115, e1_hi=0.115))
    L.append(Inp15("room_sens", 0.0, "K", "R1", "stated", f"{CHAN} 93 (aroom_living_110_AT): PT100, sensor '±0.015K (±1.5K under full sol. irradiation)', acquisition '0.1 K'",
                   "stated accuracy outside full solar irradiation, 0.015 + 0.1 = 0.115 K; the +-1.5 K under full irradiation is a scenario, not an interval (winter, mostly night heating)",
                   e1_lo=0.115, e1_hi=0.115))
    L.append(Inp15("room_ref", 0.0, "K", "R4", "assumed", f"11's measured profile (full2 file, input columns, check period flow-on means), {H11}",
                   "11's hashed range -0.22 to +0.21 K: floor-level air 0.22 K colder, globe 0.21 K warmer than the 110 cm air; reference temperature of the floor surface minus the 110 cm air",
                   e_lo=0.22, e_hi=0.21))
    L.append(Inp15("cell_sens", 0.0, "K", "R1", "stated", f"{CHAN} 107-108 (cellar_285_AT, _AT2): PT100, sensor '±0.015K', acquisition '0.1 K'",
                   "stated accuracies added linearly (0.115 K), one fixed offset applied to the mean of the two sensors", e1_lo=0.115, e1_hi=0.115))
    L.append(Inp15("cell_strat", 0.0, "K", "R4", "assumed", f"11's range, {H11}",
                   "11's hashed +-0.5 K: the two co-located cellar sensors differ by 0.13 K on average and 0.60 K at most (input channels); stratification under the ceiling assumed of the same size",
                   e_lo=0.5, e_hi=0.5))
    L.append(Inp15("flow_gain", 1.0, "-", "R4", "assumed", f"{CHAN} 147-180 (UFH_*_VFR): IFM type 6000, '±2,5 l/min', resolution '0,08 l/min'; 11's working value +-5 %",
                   "the stated '±2,5 l/min' is as large as the circuit flow itself (110 l/h = 1.8 l/min) and the flow channel reads exactly 0 at zero flow, so it is not used as stated; "
                   "11's hashed +-5 % of the reading as a gain error, assumed. The literal reading is a scenario for the measured side",
                   e_lo=0.05, e_hi=0.05, bound_lo=0.5, bound_hi=1.5))
    L.append(Inp15("rhoc", 1.0, "-", "R3", "estimated", "11's constant rho c = 995 x 4180 J/m3K (floor_core.py), water at 30 C",
                   "R3: Wagner and Pruss, J. Phys. Chem. Ref. Data 31(2), 387-535, 2002, doi:10.1063/1.1461829 (IAPWS-95): rho c of liquid water between 20 and 40 C lies within 0.4 % of the value used; +-0.5 % taken",
                   e_lo=0.005, e_hi=0.005, bound_lo=0.9, bound_hi=1.1))
    return L


def specs() -> dict:
    return {sp.name: sp for sp in inputs()}


# the five widest in relative terms are listed by the analysis; the inventory table is written by uq15c_analyze.py inventory

def to_run(x: dict | None = None):
    """Input vector -> (P, extra) for floor_compare.run_model. Names absent from x are nominal."""
    sp = specs()
    v = {n: s.nominal for n, s in sp.items()}
    for n, val in (x or {}).items():
        if n not in sp:
            raise KeyError("unknown input " + n)
        v[n] = float(val)
    P = dict(fc.DEFAULTS)
    for k in ("Rp", "d_o", "zc_rel", "L", "p", "Rtop", "Rbot"):
        P[k] = v[k]
    for key, nm, th, lam, rho, c, row in LAYERS:
        P["th_" + key] = v["th_" + key]
        P["lam_" + key] = v["lam_" + key]
        P["rc_" + key] = v["rho_" + key] * v["c_" + key]
    P["dT_room"] = v["room_sens"] + v["room_ref"]
    P["dT_cell"] = v["cell_sens"] + v["cell_strat"]
    extra = dict(fscale=v["flow_gain"] * v["rhoc"], dtsup=v["Tsup_off"])
    # keep 11's literal values wherever an input is at its nominal (bit-identical to 11's primary)
    for k, d in fc.DEFAULTS.items():
        if k in P and not isinstance(d, (bool, str)) and abs(P[k] - d) <= 1e-15 * max(1.0, abs(d)):
            P[k] = d
    assert P["N"] == 64 and P["dt_min"] == 2.5 and not P["shift"] and not P["delay"] and P["pipes"]
    return P, extra


# discrete reading choices of 11 (scenarios: run beside the primary, never intervals); id -> overrides of P / extra
SCENARIOS = {
    "sc-delay": dict(P=dict(delay=True)),
    "sc-shift": dict(P=dict(shift=True)),
    "sc-do21": dict(P=dict(d_o=0.021, zc_rel=0.012)),
    "sc-pitch118": dict(P=dict(p=0.118)),
}


def scenario_run(sid: str):
    P, extra = to_run({})
    for k, val in SCENARIOS[sid]["P"].items():
        P[k] = val
    return P, extra


if __name__ == "__main__":
    lst = inputs()
    cnt = {}
    for s in lst:
        cnt[s.rule] = cnt.get(s.rule, 0) + 1
    print(len(lst), "inputs", cnt)
    P, extra = to_run({})
    d = {k: (v, fc.DEFAULTS[k]) for k, v in P.items() if v != fc.DEFAULTS[k]}
    assert not d, d
    assert extra == dict(fscale=1.0, dtsup=0.0), extra
    print("nominal vector reproduces 11's primary parameters")
