"""Campaign 14: the input and measured-value inventory of campaigns 03 (Cheng FCCSP) and 04 (Hu panel).

Every input carries a nominal value, an interval and a rule (results/14-protocol.md, rules R1 to R4):
  R1 the paper states a tolerance, scatter, resolution or sample count: use it.
  R2 read from a figure: half the difference of an independent second reading (scripts/uq14_digitize.py),
     at least half the smallest readable step (1 px).
  R3 printed value, no uncertainty stated: a cited public source for the property class, flagged estimated.
  R4 assumed: a range with a written reason (physical bound, the source's text, or 03's hashed +-30 %).
The interval of an input at factor k is  nominal - (e2 + k*e34_lo) ... nominal + (e2 + k*e34_hi), clipped to
the physical bounds [bound_lo, bound_hi]. e2 is the R2 part (never scaled), e34 the R3/R4 part (scaled by k).
All inputs are epistemic: the value is fixed but unknown for these test vehicles. Unit-to-unit scatter of the
physical vehicles (aleatory) is carried by the measured values, not by the inputs. No distribution is given.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
R2C = json.load(open(ROOT / "results/14/r2-cheng-fig6.json"))["curves"]
R2H = json.load(open(ROOT / "results/14/r2-hu-fig5.json"))


@dataclass
class Inp:
    name: str
    nominal: float
    unit: str
    rule: str                  # 'R2+R4', 'R3', 'R4' ...
    flag: str                  # stated | estimated | assumed
    source: str                # where the value comes from (page, table or figure)
    reason: str                # reason for the range
    e2: float = 0.0            # R2 half-width (absolute, same unit), not scaled by k
    e_lo: float = 0.0          # R3/R4 extent below the nominal (absolute)
    e_hi: float = 0.0          # R3/R4 extent above the nominal (absolute)
    bound_lo: float = -1e300
    bound_hi: float = 1e300
    vehicle: str | None = None  # None = shared by all vehicles
    kind: str = "theta"        # theta | nu | geom
    cls: str = "epistemic"

    def interval(self, k: float = 1.0):
        lo = max(self.nominal - self.e2 - k * self.e_lo, self.bound_lo)
        hi = min(self.nominal + self.e2 + k * self.e_hi, self.bound_hi)
        return lo, hi


def rel(name, nom, unit, source, reason, frac=0.30, rule="R4", flag="assumed", e2=0.0, **kw):
    return Inp(name, nom, unit, rule, flag, source, reason, e2=e2, e_lo=frac * nom, e_hi=frac * nom, **kw)


# ------------------------------------------------------------------------------------------------ 03
RULE30 = "03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty"
CH_FIG6 = "Cheng 2023 Fig. 6"
CH_TXT = "Cheng 2023 text, Sec. 4 (process modeling)"
CH_T1 = "Cheng 2023 Table 1 (printed to the unit shown)"


def cheng_inputs() -> list[Inp]:
    r2 = lambda key: R2C[key]["R2_half_width_scale"]
    L: list[Inp] = []
    for nm, key, what, src in (("emc_cte", "emc_cte", "EMC CTE curve, scale on thermal strain 175 to 25 C", "Fig. 6a"),
                               ("emc_E", "emc_E", "EMC modulus curve, scale", "Fig. 6a"),
                               ("pp_cte", "pp_cte", "prepreg CTE curve, scale on thermal strain from 145 C", "Fig. 6b"),
                               ("pp_E", "pp_E", "prepreg modulus curve, scale", "Fig. 6b"),
                               ("sm_cte", "sm_cte", "solder-mask CTE curve, scale on thermal strain from 145 C", "Fig. 6d"),
                               ("sm_E", "sm_E", "solder-mask modulus curve, scale (not a parameter of 03; added by uq14)", "Fig. 6d")):
        L.append(Inp(nm, 1.0, "scale", "R2+R4", "assumed",
                     f"Cheng 2023 {src} ({what}); the curve was read by eye in 03",
                     f"R2: {100*r2(key):.2f} % from the second reading (pixel digitising, window {R2C[key]['window_C'][0]:.0f} to "
                     f"{R2C[key]['window_C'][1]:.0f} C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; "
                     f"{RULE30}", e2=r2(key), e_lo=0.30, e_hi=0.30, bound_lo=0.0))
    L.append(Inp("phi", 0.15, "-", "R4", "assumed", "assumed in 03 (bump layer 40 um under the die smeared as phi Cu + (1-phi) EMC)",
                 "physical bounds: no Cu (0) to a full array of the 30 x 60 um pillar footprint of Table 1 (CPB 0.03 x 0.06 mm) at 80 um pitch (0.28), rounded to 0.30; "
                 "bump count and pitch are not given", e_lo=0.15, e_hi=0.15, bound_lo=0.0, bound_hi=1.0))
    L.append(Inp("T_bond", 217.0, "C", "R4", "assumed", "assumed in 03 (effective stress-free temperature of die and bumps); the paper states a 260 C die-bonding temperature (text) and a solder modulus that falls to ~0 near 215 C (Fig. 6c)",
                 "the source's own text: upper bound 260 C (stated bonding temperature); lower end 200 C, where the Fig. 6c solder modulus has not yet reached zero",
                 e_lo=17.0, e_hi=43.0, bound_lo=25.0, bound_hi=260.0))
    L.append(Inp("E_si", 160.0, "GPa", "R3", "estimated", "Cheng 2023 text (Si 160 GPa, printed without uncertainty)",
                 "R3: Hopcroft, Nix, Kenny, J. Microelectromech. Syst. 19(2), 229-238, 2010, doi:10.1109/JMEMS.2009.2039697, abstract: for silicon 'the correct value of E for analyzing two different designs ... may differ by up to 45 %' "
                 "(crystal orientation); half of 45 % taken as the half-width (22.5 %). Orientation and wafer cut are not stated by the paper",
                 e_lo=36.0, e_hi=36.0, bound_lo=1.0))
    L.append(rel("E_cu", 121.0, "GPa", "Cheng 2023 text (Cu 121 GPa)", RULE30, bound_lo=1.0))
    L.append(rel("cte_si", 2.8, "ppm/K", "Cheng 2023 text (Si 2.8 ppm/K, used as a constant)", RULE30, bound_lo=0.1))
    L.append(rel("cte_cu", 16.3, "ppm/K", "Cheng 2023 text (Cu 16.3 ppm/K, used as a constant)", RULE30, bound_lo=0.1))
    L.append(Inp("T_sub", 145.0, "C", "R4", "assumed", "Cheng 2023 Sec. 5.1: 'the stress-free temperature of the substrate is set 145 C to model the initial warpage of the substrate, i.e., about 67 um +- 15 um'",
                 "the source's own text: the paper sets 145 C to reproduce an initial substrate warpage of 67 +- 15 um (+-22 %); warpage taken proportional to (T - 25 C) = 120 K, so +-0.224 x 120 K = +-26.9 K",
                 e_lo=26.9, e_hi=26.9, bound_lo=25.0, bound_hi=260.0))
    L.append(Inp("T_emc", 175.0, "C", "R4", "assumed", "Cheng 2023 text (mold cure temperature 175 C); used as the EMC stress-free temperature",
                 "physical bound: the EMC cannot be stress-free above its cure temperature (175 C, upper bound); lower end 150 C, where the reading in use of the Fig. 6a modulus has fallen to half of its 25 C value (the glass-transition region)",
                 e_lo=25.0, e_hi=0.0, bound_lo=25.0, bound_hi=175.0))
    L.append(Inp("T_room", 25.0, "C", "R4", "assumed", "assumed in 03 (the paper says 'room temperature' for the moire measurement)",
                 "assumed: 20 to 30 C spans conventional laboratory ambient; the paper gives no number", e_lo=5.0, e_hi=5.0, bound_lo=10.0, bound_hi=40.0))
    L.append(Inp("rho_cu", 1.0, "-", "R4", "assumed", "Cheng 2023 Table 1 lists each metal layer at the full 15.0 x 15.0 mm; trace density is not given (03: full copper sheets)",
                 "physical bound 1 (a full sheet) as upper end; lower end 0.70 = 03's hashed -30 %; the remaining fraction is taken as prepreg-like dielectric (assumed)",
                 e_lo=0.30, e_hi=0.0, bound_lo=0.0, bound_hi=1.0))
    for nm, v, src in (("nu_si", 0.28, "assumed in 03"), ("nu_cu", 0.34, "assumed in 03"), ("nu_emc", 0.30, "assumed in 03"),
                       ("nu_pp", 0.20, "assumed in 03"), ("nu_sm", 0.35, "assumed in 03")):
        L.append(Inp(nm, v, "-", "R4", "assumed", f"{src} (the paper gives no Poisson ratio)",
                     f"{RULE30}; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49)", e_lo=0.30 * v, e_hi=0.30 * v,
                     bound_lo=0.0, bound_hi=0.49, kind="nu"))
    G = dict(kind="geom")
    L.append(Inp("pkg", 15.0, "mm", "R4", "assumed", CH_T1 + " 15.0", "rounding of the printed digit (+-0.05 mm); the true tolerance is not stated, k* reports the multiple needed",
                 e_lo=0.05, e_hi=0.05, bound_lo=1.0, **G))
    L.append(Inp("die_x", 8.6, "mm", "R4", "assumed", "Cheng 2023 text and Table 1 (8.6)", "rounding of the printed digit (+-0.05 mm)", e_lo=0.05, e_hi=0.05, bound_lo=1.0, **G))
    L.append(Inp("die_y", 8.2, "mm", "R4", "assumed", "Cheng 2023 text and Table 1 (8.2)", "rounding of the printed digit (+-0.05 mm)", e_lo=0.05, e_hi=0.05, bound_lo=1.0, **G))
    L.append(Inp("bump", 40.0, "um", "R4", "assumed", CH_T1 + " (CPB 40)", "rounding of the printed integer (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=1.0, **G))
    for i, (mat, t, lab) in enumerate((("sm", 16, "solder mask 2 (bottom)"), ("cu", 16, "metal layer 3"), ("pp", 45, "prepreg 2"), ("cu", 18, "metal layer 2"),
                                       ("pp", 45, "prepreg 1"), ("cu", 18, "metal layer 1"), ("sm", 10, "solder mask 1 (top)"))):
        L.append(Inp(f"sub{i}", float(t), "um", "R4", "assumed", f"{CH_T1}: {lab} {t}; the text gives the substrate total as 168 um (sum of the seven layers = 168)",
                     "rounding of the printed integer (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=1.0, **G))
    for tv, emc, die in (("TV1", 430, 200), ("TV2", 450, 200), ("TV3", 450, 175)):
        L.append(Inp(f"emc_{tv}", float(emc), "um", "R4", "assumed", f"{CH_T1}: EMC {emc} ({tv}); EMC thickness taken as the mould cap above the substrate (assumed in 03)",
                     "rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles", e_lo=0.5, e_hi=0.5, bound_lo=100.0, vehicle=tv, **G))
        L.append(Inp(f"die_{tv}", float(die), "um", "R4", "assumed", f"{CH_T1}: die {die} ({tv})",
                     "rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles", e_lo=0.5, e_hi=0.5, bound_lo=50.0, vehicle=tv, **G))
    return L


# measured values of 03 (Cheng 2023 Table 4): average and the stated 'Warpage range'
CHENG_MEAS = dict(TV1=dict(mean=49.4, lo=42.0, hi=58.0), TV2=dict(mean=41.2, lo=35.0, hi=49.0), TV3=dict(mean=38.0, lo=34.0, hi=42.0))
CHENG_PRINT_RES = 0.05  # printed to 0.1 um


# ------------------------------------------------------------------------------------------------ 04
HU3 = "Hu 2026 Table 3 (printed value)"
HU_PAPER = "the paper gives no uncertainty for its material properties"


VARIANT = os.environ.get("UQ14_VARIANT", "hashed")   # 'hashed' = protocol text; 'A1' = amendment A1 (04 T_diel, T_rel)


def hu_inputs() -> list[Inp]:
    L: list[Inp] = []
    L.append(Inp("diel_cte", 65.0, "ppm/K", "R4", "assumed", HU3 + " 65", "the source's own text: the Table 3 RM equivalents imply a dielectric CTE of 40 ppm/K (04 report, Sec. 1), lower end 40; upper end +30 % (04's hashed physical range 45.5 to 84.5, upper limit used)",
                 e_lo=25.0, e_hi=19.5, bound_lo=1.0))
    L.append(rel("diel_E", 3.5, "GPa", HU3 + " 3.5", f"{HU_PAPER}; {RULE30} (the equivalents imply 3.09 GPa, inside the range)", bound_lo=0.05))
    L.append(rel("cu_cte", 17.0, "ppm/K", HU3 + " 17", f"{HU_PAPER}; {RULE30}", bound_lo=0.1))
    L.append(rel("cu_E", 120.0, "GPa", HU3 + " 120", f"{HU_PAPER}; {RULE30}", bound_lo=1.0))
    L.append(rel("wal_cte", 2.9, "ppm/K", HU3 + " 2.9", f"{HU_PAPER}; {RULE30}", bound_lo=0.1))
    L.append(rel("wal_E", 112.0, "GPa", HU3 + " 112", f"{HU_PAPER}; {RULE30}", bound_lo=1.0))
    L.append(rel("rel_cte", 3.78, "ppm/K", HU3 + " 3.78", f"{HU_PAPER}; {RULE30}", bound_lo=0.1))
    L.append(rel("rel_E", 3.54, "GPa", HU3 + " 3.54", f"{HU_PAPER}; {RULE30}", bound_lo=0.05))
    L.append(rel("glass_cte", 3.8, "ppm/K", "Hu 2026 Table 3 and text ('verified CTE of 3.8 ppm/C')", f"no uncertainty stated for the verification; {RULE30}", bound_lo=0.1))
    L.append(Inp("glass_E", 77.0, "GPa", "R4", "assumed", HU3 + " 77 (Glass_1)", "the source's own text: Table 3 lists glass carriers with 70 and 77 GPa; the 7 GPa span is taken as the half-width",
                 e_lo=7.0, e_hi=7.0, bound_lo=1.0))
    L.append(Inp("T_diel", 230.0, "C", "R4", "assumed", "Hu 2026 text (dielectric cured at 230 C); used as the dielectric stress-free temperature of every RDL step",
                 "the source's own text: 230 C is the actual process temperature (upper bound); Table 4 lists reference temperatures down to 68.03 C for the same layers (lower end) and the text says the actual temperature 'may introduce discrepancies'",
                 e_lo=161.97, e_hi=0.0, bound_lo=25.0, bound_hi=230.0))
    L.append(Inp("T_rel", 230.0, "C", "R4", "assumed", "Hu 2026 text (release layer applied at 230 C)", "same rule as T_diel (Table 4 lower end 68.03 C, upper bound 230 C)",
                 e_lo=161.97, e_hi=0.0, bound_lo=25.0, bound_hi=230.0))
    L.append(Inp("T_wal", 360.0, "C", "R4", "assumed", "Hu 2026 text (WAL deposited at 360 C)", "the source's own text: 360 C is the deposition temperature (upper bound); lower end 230 C, the next stated process temperature (release layer)",
                 e_lo=130.0, e_hi=0.0, bound_lo=25.0, bound_hi=360.0))
    L.append(Inp("T_room", 25.0, "C", "R4", "assumed", "Hu 2026 Fig. 8 (profiles end at 25 C); the measurement temperature is not stated",
                 "assumed: 20 to 30 C spans conventional laboratory ambient", e_lo=5.0, e_hi=5.0, bound_lo=10.0, bound_hi=40.0))
    L.append(Inp("cov", 1.0, "scale", "R4", "assumed", "Hu 2026 Table 1 (Cu area ratio RM1 26.6, RM2 10.43, RM3 5.39 %), one common scale on the three values",
                 f"{RULE30}; the paper gives no tolerance", e_lo=0.30, e_hi=0.30, bound_lo=0.0, bound_hi=3.7))
    for nm, v in (("nu_glass", 0.22), ("nu_wal", 0.24), ("nu_rel", 0.23), ("nu_diel", 0.30), ("nu_cu", 0.36)):
        L.append(Inp(nm, v, "-", "R4", "assumed", HU3 + f" {v}", f"{HU_PAPER}; {RULE30}; physical bound 0 <= nu < 0.5 (clipped at 0.49)",
                     e_lo=0.30 * v, e_hi=0.30 * v, bound_lo=0.0, bound_hi=0.49, kind="nu"))
    G = dict(kind="geom")
    FIG6 = "Hu 2026 Fig. 6 label (um)"
    for nm, v, res in (("t_glass", 1100.0, 0.5), ("t_wal", 0.91, 0.005), ("t_rel", 1.56, 0.005), ("t_rp1", 9.1, 0.05), ("t_rm1", 9.1, 0.05), ("t_rp2", 3.9, 0.05),
                       ("t_rm2", 5.2, 0.05), ("t_rp3", 3.9, 0.05), ("t_rm3", 5.2, 0.05), ("t_rp4", 3.9, 0.05)):
        L.append(Inp(nm, v, "um", "R4", "assumed", f"{FIG6} {v:g}", f"rounding of the printed digits (+-{res:g} um); the true thickness tolerance is not stated, k* reports the multiple needed",
                     e_lo=res, e_hi=res, bound_lo=0.01, **G))
    L.append(Inp("panel_x", 600.0, "mm", "R4", "assumed", "Hu 2026 Fig. 5 label 600.0", "rounding of the printed digit (+-0.05 mm)", e_lo=0.05, e_hi=0.05, bound_lo=100.0, **G))
    L.append(Inp("panel_y", 700.0, "mm", "R4", "assumed", "Hu 2026 Fig. 5 label 700.0", "rounding of the printed digit (+-0.05 mm)", e_lo=0.05, e_hi=0.05, bound_lo=100.0, **G))
    for nm, v in (("d_30p9", 30.9), ("d_139p4", 139.4), ("d_170p5", 170.5), ("d_25p3", 25.3), ("d_64p7", 64.7), ("d_78p5", 78.5), ("d_341p6", 341.6)):
        L.append(Inp(nm, v, "mm", "R4", "assumed", f"Hu 2026 Fig. 5 dimension label {v}", "rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed", e_lo=0.05, e_hi=0.05, bound_lo=0.5, **G))
    L.append(Inp("gap", 31.1, "mm", "R2", "assumed", "Hu 2026 Fig. 5: gap between the two middle top Cu strips, not dimensioned; 31.1 mm assumed in 04 (= 170.5 - 139.4)",
                 f"R2: second reading by pixel scaling of Fig. 5 gives {R2H['second_reading_mm']:.2f} mm (three scales: frame 600.0, label 170.5, label 139.4); half difference {R2H['half_diff_mm']:.3f} mm, "
                 f"floor half a pixel = {R2H['floor_mm']:.3f} mm", e2=R2H["R2_half_width_mm"], bound_lo=1.0, **G))
    if VARIANT == "A1":
        for sp in L:
            if sp.name in ("T_diel", "T_rel"):
                sp.e_lo = 0.30 * (230.0 - 25.0)
                sp.reason = ("A1: generic rule of Sec. 4.1 on the (T - 25 C) scale: +-30 % of 205 K = 61.5 K, so [168.5, 230] C; upper end the physical bound 230 C (stated process temperature). "
                             "Table 4's 68.03 C is the equivalent reference temperature of the RM mixture (Eq. 24, weighted mean of dielectric 230 C and Cu 25 C), which model P carries separately, so it is not a lower end for the dielectric itself"
                             + ("; the release layer is not part of that mixture" if sp.name == "T_rel" else ""))
    return L


# measured values of 04 (Fig. 12 data labels; step 5 also Table 5); the paper states no uncertainty and no sample count
HU_MEAS = dict(L=[30.9, 26.2, 39.8, 213.9, 434.2], S=[47.8, 30.9, 28.3, 98.1, 251.3], D=[45.41, 41.83, 30.36, 161.73, 459.75])
HU_PRINT_RES = dict(L=0.05, S=0.05, D=0.005)

if __name__ == "__main__":
    for title, lst in (("03", cheng_inputs()), ("04", hu_inputs())):
        print(f"== {title}: {len(lst)} inputs")
        for i in lst:
            lo, hi = i.interval()
            print(f"{i.name:10s} {i.nominal:10.4g} {i.unit:6s} {i.rule:6s} [{lo:10.4g}, {hi:10.4g}]  {i.flag}")
