"""Campaign 15A: the input and measured-value inventory of campaign 05 (Chen et al. 2022 multi-die FOWLP wafer, VE-P).

Same method as campaign 14 (results/14-protocol.md). Every input carries a nominal value, an interval and a rule:
  R1 the paper states a tolerance, scatter, resolution or sample count. R2 read from a figure (second reading).
  R3 printed value, a cited public source states the variability of the property class (flagged estimated).
  R4 assumed, with a written reason (physical bound, the source's own text, or 05's own hashed bounds or settings).
The interval at factor k on the R3/R4 extents is [x0 - e2 - k e_lo, x0 + e2 + k e_hi] clipped at the physical bounds.
All inputs are epistemic (fixed but unknown for this wafer); no distribution is given. Model form is not propagated.
Units in this file: GPa, ppm/K, um, mm, degC, s, decades of log10 a_T; the wrapper (uq15a_chen.py) converts.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass
class Inp:
    name: str
    nominal: float
    unit: str
    rule: str
    flag: str
    source: str
    reason: str
    e2: float = 0.0
    e_lo: float = 0.0
    e_hi: float = 0.0
    bound_lo: float = -1e300
    bound_hi: float = 1e300
    kind: str = "material"
    cls: str = "epistemic"

    def interval(self, k: float = 1.0):
        lo = max(self.nominal - self.e2 - k * self.e_lo, self.bound_lo)
        hi = min(self.nominal + self.e2 + k * self.e_hi, self.bound_hi)
        return lo, hi


G30 = "generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty"
T7 = "Chen 2022 Table 7 (printed value)"
T8 = "Chen 2022 Table 8 (printed, computed by the paper's authors)"
ROUND = "rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed"


def rel(name, nom, unit, source, reason=G30, frac=0.30, **kw):
    return Inp(name, nom, unit, "R4", "assumed", source, reason, e_lo=frac * nom, e_hi=frac * nom, **kw)


def chen_inputs() -> list[Inp]:
    L: list[Inp] = []
    for m, E, nu, a, lab in (("si", 131.0, 0.28, 2.8, "Si"), ("cu", 125.0, 0.34, 17.0, "Cu"), ("sio2", 73.0, 0.30, 0.5, "SiO2")):
        L.append(rel(f"{m}_E", E, "GPa", f"{T7}: {lab} modulus", bound_lo=1.0))
        L.append(rel(f"{m}_nu", nu, "-", f"{T7}: {lab} Poisson ratio", reason=G30 + "; physical bound 0 <= nu < 0.5 (clipped at 0.49)", bound_lo=0.0, bound_hi=0.49))
        L.append(rel(f"{m}_a", a, "ppm/K", f"{T7}: {lab} CTE", bound_lo=0.01))
    L.append(rel("pi_nu", 0.30, "-", f"{T7}: PI Poisson ratio", reason=G30 + "; physical bound 0 <= nu < 0.5 (clipped at 0.49)", bound_lo=0.0, bound_hi=0.49))
    L.append(rel("pi_a", 54.0, "ppm/K", f"{T7}: PI CTE", bound_lo=1.0))
    L.append(rel("emc_nu", 0.26, "-", f"{T7}: EMC Poisson ratio", reason=G30 + "; physical bound 0 <= nu < 0.5 (clipped at 0.49)", bound_lo=0.0, bound_hi=0.49))
    L.append(rel("emc_a1", 7.0, "ppm/K", f"{T7}: EMC CTE below Tg", bound_lo=0.1))
    L.append(rel("emc_a2", 22.0, "ppm/K", f"{T7}: EMC CTE above Tg", bound_lo=0.1))
    L.append(Inp("emc_Tg", 143.0, "C", "R4", "assumed", "Chen 2022 sec. 3.2 (tan delta peak at 1 Hz, DMA)",
                 "assumed +-10 K: the printed 143 C is the tan-delta peak, whose temperature depends on definition and frequency; the printed digit supports only +-0.5 K, so this is wider than the source supports and k* reports the multiple",
                 e_lo=10.0, e_hi=10.0, bound_lo=60.0))
    L.append(Inp("emc_Efac", 1.0, "factor", "R4", "assumed", "Chen 2022 Table 4 (25-term Prony series, E_inf 1.1 GPa); one factor on E_inf and every E_i",
                 f"the paper gives the DMA fit without an uncertainty; {G30}; one factor per material (brief)", e_lo=0.30, e_hi=0.30, bound_lo=0.05))
    L.append(Inp("emc_shift", 0.0, "decade", "R4", "assumed", "Chen 2022 Fig. 5a, WLF constants C1, C2 at 140 C; one shift of log a_T for all relaxation times",
                 "assumed +-0.5 decade (= 3.8 K of the EMC shift factor): twice 05's sensitivity step of 0.25 decade; the paper gives no uncertainty of its master curve", e_lo=0.5, e_hi=0.5))
    L.append(Inp("pi_Efac", 1.0, "factor", "R4", "assumed", "Chen 2022 Table 6 (16-term Prony series, E_inf 700 MPa); one factor on E_inf and every E_i",
                 f"as emc_Efac: {G30}", e_lo=0.30, e_hi=0.30, bound_lo=0.05))
    L.append(Inp("pi_shift", 0.0, "decade", "R4", "assumed", "Chen 2022 Eq. (10) WLF shift at 195 C; one shift of log a_T",
                 "assumed +-0.5 decade (= 7 K of the PI shift factor), as emc_shift", e_lo=0.5, e_hi=0.5))
    for nm, v, lab in (("uf_Exy", 1.0, "in-plane modulus (E_xy 7.683 / 7.897 / 7.976 GPa)"), ("uf_Ez", 1.0, "through-thickness modulus (E_z 10.892 / 12.145 / 12.591 GPa)"),
                       ("uf_Gz", 1.0, "shear modulus G_xz (2.953 / 3.035 / 3.065 GPa)"), ("uf_nu", 1.0, "in-plane Poisson ratio (0.365 / 0.373 / 0.376)"),
                       ("uf_a", 1.0, "in-plane CTE (45.109 / 45.220 / 45.206 ppm/K)")):
        L.append(Inp(nm, v, "factor", "R4", "assumed", f"{T8}: bump + underfill layer, {lab}",
                     f"{G30}; one common factor for the three dies' layers (one equivalent-property calculation); physical bound nu < 0.5 for uf_nu" if nm == "uf_nu" else f"{G30}; one common factor for the three dies' layers (one equivalent-property calculation)",
                     e_lo=0.30, e_hi=0.30, bound_lo=0.05, bound_hi=(0.49 / 0.373 if nm == "uf_nu" else 1e300)))
    # process and unstated inputs (05's own hashed bounds and settings where they exist)
    L.append(Inp("f_cu", 0.30, "-", "R4", "assumed", "assumed in 05 (RDL Cu area fraction, not given)", "05's own bounds 0 and 0.6 (results/05-protocol.md, secondary run 3); physical bounds 0 and 1",
                 e_lo=0.30, e_hi=0.30, bound_lo=0.0, bound_hi=1.0, kind="process"))
    L.append(Inp("ox_T", 25.0, "C", "R4", "assumed", "assumed in 05 (SiO2 stress-free at 25 C, not stated)", "05's own bound: stress-free at 300 C (typical of PECVD, assumed there); upper end 300 C, nominal is the lower end",
                 e_hi=275.0, bound_lo=25.0, bound_hi=300.0, kind="process"))
    L.append(Inp("cu_T", 25.0, "C", "R4", "assumed", "assumed in 05 (Cu stress-free at 25 C, not stated)", "05's own bound: stress-free at 120 C (born with the PI); upper end 120 C, nominal is the lower end",
                 e_hi=95.0, bound_lo=25.0, bound_hi=120.0, kind="process"))
    L.append(Inp("pi_T", 120.0, "C", "R4", "assumed", "Chen 2022 sec. 3.3 ('the curing temperature of PI', 120 C, reference temperature of the paper's own run)",
                 "the source's own text: Table 5 cure schedule 100 C 5 min, 120 C 5 min, 200 C 60 min; 120 C is the lower end, 200 C the final cure (upper end)", e_hi=80.0, bound_lo=25.0, bound_hi=200.0, kind="process"))
    L.append(Inp("emc_T", 125.0, "C", "R4", "assumed", "Chen 2022 sec. 3.3 ('the curing temperature of EMC', 125 C) and Table 3",
                 "the source's own text: Table 3 cure 125 C 10 min then 150 C 60 min; 125 C is the lower end, 150 C the post-cure (upper end)", e_hi=25.0, bound_lo=25.0, bound_hi=150.0, kind="process"))
    L.append(Inp("t_heat", 600.0, "s", "R4", "assumed", "assumed in 05 (10-min heating ramps, not stated)", "assumed: a factor 2 each way (300 to 1200 s); the ramp is short against the 3-h cooling; no source",
                 e_lo=300.0, e_hi=600.0, bound_lo=60.0, kind="process"))
    L.append(Inp("t_cool", 10800.0, "s", "R4", "assumed", "Chen 2022 sec. 3.3 ('cooled to 25 C for 3 h'), read in 05 as a linear 3-h cooling, both coolings",
                 "05's own bound: the moulding cooling in 10 min (600 s) instead of 3 h, applied to both coolings; upper end the 3 h", e_lo=10200.0, bound_lo=60.0, kind="process"))
    L.append(Inp("T_room", 25.0, "C", "R4", "assumed", "assumed in 05 (measurement and reference temperature 25 C; the paper says 'cooled to 25 C')",
                 "assumed: 20 to 30 C spans conventional laboratory ambient", e_lo=5.0, e_hi=5.0, bound_lo=10.0, bound_hi=40.0, kind="process"))
    # geometry
    G = dict(kind="geom")
    L.append(Inp("R_wafer", 150.0, "mm", "R4", "assumed", "assumed in 05 (300-mm wafer); the paper says only '12 inch'",
                 "the source's own text: 12 inch = 304.8 mm (radius 152.4 mm, upper end); 150 mm is the lower end", e_hi=2.4, bound_lo=100.0, **G))
    L.append(Inp("T_c1", 775.0, "um", "R4", "assumed", "Chen 2022 sec. 3.3 (0.775 mm)", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=100.0, **G))
    for nm, v, lab in (("T_sio2", 3.0, "SiO2"), ("T_rdl1", 2.0, "RDL 1"), ("T_pi1", 5.0, "PI 1"), ("T_rdl2", 4.0, "RDL 2"), ("T_pi2", 7.0, "PI 2")):
        L.append(Inp(nm, v, "um", "R4", "assumed", f"Chen 2022 Table 2: {lab} {v:g} um", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=0.5, **G))
    for j, (sx, sy, t, hb) in enumerate(((4.0, 8.0, 250.0, 75.0), (4.0, 4.0, 350.0, 25.0), (2.0, 2.0, 200.0, 47.0)), 1):
        L.append(Inp(f"die{j}_sx", sx, "mm", "R4", "assumed", f"Chen 2022 Table 1: die {j} size {sx:g} x {sy:g} mm", ROUND + " (+-0.5 mm; a large relative floor, the sizes are probably exact design values)", e_lo=0.5, e_hi=0.5, bound_lo=0.5, **G))
        L.append(Inp(f"die{j}_sy", sy, "mm", "R4", "assumed", f"Chen 2022 Table 1: die {j} size {sx:g} x {sy:g} mm", ROUND + " (+-0.5 mm)", e_lo=0.5, e_hi=0.5, bound_lo=0.5, **G))
        L.append(Inp(f"die{j}_t", t, "um", "R4", "assumed", f"Chen 2022 Table 1: die {j} thickness {t:g} um", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=10.0, **G))
        L.append(Inp(f"die{j}_hb", hb, "um", "R4", "assumed", f"Chen 2022 Table 1: die {j} bump height {hb:g} um", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=1.0, **G))
    L.append(Inp("pkg", 12.0, "mm", "R4", "assumed", "Chen 2022 sec. 2.1 (package 12 x 12 mm)", ROUND + " (+-0.5 mm); changes the die area fractions and the package-map cells", e_lo=0.5, e_hi=0.5, bound_lo=1.0, **G))
    L.append(Inp("mould_h", 500.0, "um", "R4", "assumed", "Chen 2022 sec. 2.2 and Table 3 (500 um)", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=100.0, **G))
    L.append(Inp("grind_h", 250.0, "um", "R4", "assumed", "Chen 2022 sec. 2.2 (ground to 250 um)", ROUND + " (+-0.5 um)", e_lo=0.5, e_hi=0.5, bound_lo=10.0, **G))
    return L


# discrete reading choices (scenarios, not intervals): the verdict is under 05's reading; 05's own stored runs are shown beside it
SCENARIOS = dict(
    films_embedded="PI 2 measured from PI 1 (15 um of films): 05 run B-ve-embedded (n = 12)",
    grind_375="grinding as 'EMC removed down to the top of the tallest die' (375 um): 05 run B-ve-grind375 (n = 12)",
    package_map="Fig. 7 package map: 'outer corner within r <= 142 mm' reproduces the read map for any value in [140.5, 144.5): no effect, not an interval",
)

# measured values (Chen 2022 Fig. 11 data labels, sec. 3.3, 4.1), mm; the paper states no uncertainty, no sample count
MEAS = dict(step1=0.160, step2=0.887, step3=0.620)
PRINT_RES = 0.0005          # printed to 0.001 mm (the labels of Fig. 11, read again from the figure: 0.160 / 0.887 / 0.620)
# second printed reading of steps 1 and 2: the contour ranges of Figs. 8c and 10c, 159.5 and 886.7 um (0.1 um resolution)
FIG_RANGE = dict(step1=0.1595, step2=0.8867)
