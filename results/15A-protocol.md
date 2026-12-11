# 15A protocol: input and referent uncertainty for 05 (Chen multi-die FOWLP wafer, viscoelastic model P)

Written 2026-12-01 (KST, time in `results/15A/protocol.sha256`), **before any propagation run**. Not changed after the hash; any later change is an amendment
(`results/15A-protocol-A1.md` ...), hashed before its first run, and the verdict stays under this text. Public paper only: Chen et al. [1] (CC BY 4.0). Claude only; no
company data. Method of campaign 14 (`results/14-protocol.md`, `results/14-uncertainty-03-04.md`); brief `physicsnemo/.dispatch/CAMPAIGN-15-UNCERTAINTY.md`, part 15A.

## 1. Question
05's viscoelastic model P misses the measured warpage after moulding and grinding by 1.68x and 1.62x and its report blames model form (w/t about 1, no cure shrinkage,
homogenised dies). Do the measured values lie inside the model's interval once every input and every measured value carries an uncertainty estimated from the sources?
Inside: the misses are not shown to be model form. Outside even with doubled ranges: the diagnosis stands on firmer ground. The answer also bears on DP, IP and UC of 05
(NASA-STD-7009B [2], E.3.4).

## 2. What was known (not blind)
- Every baseline value of 05 (VE-P: 0.128 / 1.493 / 1.006 mm at n = 16), every measured value (0.160 / 0.887 / 0.620 mm), 05's sensitivities, its bound runs
  (f_Cu 0 and 0.6, SiO2 at 300 C, Cu at 120 C, cooling in 10 min, films embedded, grinding to 375 um) and 07's nonlinear results were known.
- The verification ladder (Sec. 9) and a coarse-mesh plumbing check were run before this protocol: check runs of stored values, declared not blind.
- No range-end, random-vertex or corner run at the propagation setting (n = 12, 120 steps) has been made. The linearity report comes from the range-end runs in phase 2.
- Ranges follow rules R1 to R4 only, never their effect on the result; every range and discrete scenario is written below.

## 3. Quantities
05's `W`: max minus min of the vertical displacement w of the outer face of carrier 1 (radius 150 mm, quarter model), at 25 C after each step, signed + when the edge lies above the centre
(05's `Ws` = copysign(ptp, W_edge)), in mm: **step 1** after PI 2 cure, **step 2** after moulding, **step 3** after grinding. Viscoelastic EMC and PI (05's primary verdict, model VE-P).
One input vector is shared by the three steps (they come from one run). Signs and definitions are 05's; its verdict is not changed. Comparison is signed (the measured values are positive).

## 4. Inventory
### 4.1 Rules, classes, handling of curves and readings
- **R1** the source states a tolerance, accuracy, scatter, resolution or sample count: use it. **R2** read from a figure: half the difference of a second independent reading, at least half
  the smallest readable step. **R3** printed value without uncertainty: a cited public source for the property class, flagged estimated; otherwise **R4**: assumed, with a written reason
  (physical bound, the source's own text, or 05's own hashed bounds and settings where they exist), flagged assumed.
- The interval of an input at factor k on its R3/R4 extents is [x0 - e2 - k e_lo, x0 + e2 + k e_hi], clipped at the physical bounds of the table. All inputs are **epistemic** (fixed but unknown for this
  wafer); no distribution is given. Aleatory scatter of the physical wafer is not an input; the paper states none.
- **All 54 inputs are R4, flagged assumed.** The paper gives no tolerance, accuracy, scatter or sample count for any input, and no figure was read for an input of this model (the Prony series and WLF
  constants are printed in Tables 4 and 6, Eq. 10). No cited public source for the variability of these properties was verified, so R3 is not used. The consequence is stated plainly: **the intervals
  rest on generic +-30 % ranges, on rounding floors of printed digits, and on 05's own bounds and the source's own text; they are not measured uncertainties.** k* reports by what factor the
  ranges would have to change.
- **Generic +-30 %** is campaign 14's rule (itself 03's hashed bound), applied to every printed property without an uncertainty (Si, Cu, SiO2, PI, EMC constants, the Table 8 equivalents, the Prony moduli).
  Geometry printed in whole units gets the rounding bound of the last digit, the smallest range the source supports. For the dies' sizes this is +-0.5 mm on 2 to 8 mm (12 to 25 %), a large relative floor
  for what are probably exact design values.
- **Curves (brief):** the EMC and the PI each get **one modulus factor** (on E_inf and every E_i of the Prony series, +-30 %) and **one shift of log10 a_T** (+-0.5 decade, all relaxation times together).
  The WLF slope is not an input (no source for more than one shift); 05's sensitivity step of 0.25 decade is not an uncertainty, the 0.5 decade is assumed and says so. The Table 8 bump and underfill layers
  get one common factor per property (E_xy, E_z, G_xz, nu_xy, CTE_xy) for the three dies.
- **Discrete reading choices are scenarios, not intervals**; the verdict is under 05's reading, the others are shown beside it from 05's stored runs (n = 12, VE): films "embedded" (PI 2 measured from PI 1,
  15 um): 0.0932 / 1.4830 / 0.9857 mm (`B-ve-embedded`); grinding read as EMC removed down to the tallest die (375 um): step 3 1.101 mm (`B-ve-grind375`); the package map of Fig. 7 (any radius in
  [140.5, 144.5) mm gives the read map, so no effect inside that interval, not an input). The elastic EMC and PI moduli of Table 7 are not inputs of VE-P (the Prony series replace them).
- **Not run in the interval propagation (stated):** the paper's own single-reference-temperature models; the debond and EMC-variant studies (not part of the 05 primary verdict).

### 4.2 Measured values
Fig. 11 data labels (re-read from the figure image): 0.160 / 0.887 / 0.620 mm, printed to 0.001 mm: **R1, resolution +-0.0005 mm**. A second printed reading of steps 1 and 2, the contour ranges of Figs. 8c and
10c (159.5 and 886.7 um), differs from the labels by 0.5 and 0.3 um, i.e. half differences of 0.25 and 0.15 um, below the print resolution; the print resolution is used. The paper gives no measurement uncertainty,
no sample count (one wafer per step, as far as stated), no support, edge exclusion or temperature, so **U_m = 0 for the verdicts and U_m\* is reported**. Measured interval: value +- 0.0005 mm.

### 4.3 Table (every input; nominal, range, rule, class, reason)
| # | input | nominal | unit | R2 half-width | R3/R4 extent (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 05-1 | `si_E` | 131 | GPa | 0 | 39.3 / 39.3 | [91.7, 170.3] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Si modulus | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-2 | `si_nu` | 0.28 | - | 0 | 0.084 / 0.084 | [0.196, 0.364] | [0, 0.49] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Si Poisson ratio | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 05-3 | `si_a` | 2.8 | ppm/K | 0 | 0.84 / 0.84 | [1.96, 3.64] | [0.01, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Si CTE | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-4 | `cu_E` | 125 | GPa | 0 | 37.5 / 37.5 | [87.5, 162.5] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Cu modulus | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-5 | `cu_nu` | 0.34 | - | 0 | 0.102 / 0.102 | [0.238, 0.442] | [0, 0.49] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Cu Poisson ratio | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 05-6 | `cu_a` | 17 | ppm/K | 0 | 5.1 / 5.1 | [11.9, 22.1] | [0.01, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): Cu CTE | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-7 | `sio2_E` | 73 | GPa | 0 | 21.9 / 21.9 | [51.1, 94.9] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): SiO2 modulus | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-8 | `sio2_nu` | 0.3 | - | 0 | 0.09 / 0.09 | [0.21, 0.39] | [0, 0.49] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): SiO2 Poisson ratio | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 05-9 | `sio2_a` | 0.5 | ppm/K | 0 | 0.15 / 0.15 | [0.35, 0.65] | [0.01, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): SiO2 CTE | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-10 | `pi_nu` | 0.3 | - | 0 | 0.09 / 0.09 | [0.21, 0.39] | [0, 0.49] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): PI Poisson ratio | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 05-11 | `pi_a` | 54 | ppm/K | 0 | 16.2 / 16.2 | [37.8, 70.2] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): PI CTE | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-12 | `emc_nu` | 0.26 | - | 0 | 0.078 / 0.078 | [0.182, 0.338] | [0, 0.49] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): EMC Poisson ratio | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 05-13 | `emc_a1` | 7 | ppm/K | 0 | 2.1 / 2.1 | [4.9, 9.1] | [0.1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): EMC CTE below Tg | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-14 | `emc_a2` | 22 | ppm/K | 0 | 6.6 / 6.6 | [15.4, 28.6] | [0.1, -] | R4 | assumed | epistemic | Chen 2022 Table 7 (printed value): EMC CTE above Tg | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-15 | `emc_Tg` | 143 | C | 0 | 10 / 10 | [133, 153] | [60, -] | R4 | assumed | epistemic | Chen 2022 sec. 3.2 (tan delta peak at 1 Hz, DMA) | assumed +-10 K: the printed 143 C is the tan-delta peak, whose temperature depends on definition and frequency; the printed digit supports only +-0.5 K, so this is wider than the source supports and k* reports the multiple |
| 05-16 | `emc_Efac` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 4 (25-term Prony series, E_inf 1.1 GPa); one factor on E_inf and every E_i | the paper gives the DMA fit without an uncertainty; generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one factor per material (brief) |
| 05-17 | `emc_shift` | 0 | decade | 0 | 0.5 / 0.5 | [-0.5, 0.5] | [-, -] | R4 | assumed | epistemic | Chen 2022 Fig. 5a, WLF constants C1, C2 at 140 C; one shift of log a_T for all relaxation times | assumed +-0.5 decade (= 3.8 K of the EMC shift factor): twice 05's sensitivity step of 0.25 decade; the paper gives no uncertainty of its master curve |
| 05-18 | `pi_Efac` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 6 (16-term Prony series, E_inf 700 MPa); one factor on E_inf and every E_i | as emc_Efac: generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty |
| 05-19 | `pi_shift` | 0 | decade | 0 | 0.5 / 0.5 | [-0.5, 0.5] | [-, -] | R4 | assumed | epistemic | Chen 2022 Eq. (10) WLF shift at 195 C; one shift of log a_T | assumed +-0.5 decade (= 7 K of the PI shift factor), as emc_shift |
| 05-20 | `uf_Exy` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 8 (printed, computed by the paper's authors): bump + underfill layer, in-plane modulus (E_xy 7.683 / 7.897 / 7.976 GPa) | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one common factor for the three dies' layers (one equivalent-property calculation) |
| 05-21 | `uf_Ez` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 8 (printed, computed by the paper's authors): bump + underfill layer, through-thickness modulus (E_z 10.892 / 12.145 / 12.591 GPa) | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one common factor for the three dies' layers (one equivalent-property calculation) |
| 05-22 | `uf_Gz` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 8 (printed, computed by the paper's authors): bump + underfill layer, shear modulus G_xz (2.953 / 3.035 / 3.065 GPa) | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one common factor for the three dies' layers (one equivalent-property calculation) |
| 05-23 | `uf_nu` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, 1.31367] | R4 | assumed | epistemic | Chen 2022 Table 8 (printed, computed by the paper's authors): bump + underfill layer, in-plane Poisson ratio (0.365 / 0.373 / 0.376) | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one common factor for the three dies' layers (one equivalent-property calculation); physical bound nu < 0.5 for uf_nu |
| 05-24 | `uf_a` | 1 | factor | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0.05, -] | R4 | assumed | epistemic | Chen 2022 Table 8 (printed, computed by the paper's authors): bump + underfill layer, in-plane CTE (45.109 / 45.220 / 45.206 ppm/K) | generic +-30 % (campaign 14's rule, itself 03's hashed bound), applied to a printed value with no stated uncertainty; one common factor for the three dies' layers (one equivalent-property calculation) |
| 05-25 | `f_cu` | 0.3 | - | 0 | 0.3 / 0.3 | [0, 0.6] | [0, 1] | R4 | assumed | epistemic | assumed in 05 (RDL Cu area fraction, not given) | 05's own bounds 0 and 0.6 (results/05-protocol.md, secondary run 3); physical bounds 0 and 1 |
| 05-26 | `ox_T` | 25 | C | 0 | 0 / 275 | [25, 300] | [25, 300] | R4 | assumed | epistemic | assumed in 05 (SiO2 stress-free at 25 C, not stated) | 05's own bound: stress-free at 300 C (typical of PECVD, assumed there); upper end 300 C, nominal is the lower end |
| 05-27 | `cu_T` | 25 | C | 0 | 0 / 95 | [25, 120] | [25, 120] | R4 | assumed | epistemic | assumed in 05 (Cu stress-free at 25 C, not stated) | 05's own bound: stress-free at 120 C (born with the PI); upper end 120 C, nominal is the lower end |
| 05-28 | `pi_T` | 120 | C | 0 | 0 / 80 | [120, 200] | [25, 200] | R4 | assumed | epistemic | Chen 2022 sec. 3.3 ('the curing temperature of PI', 120 C, reference temperature of the paper's own run) | the source's own text: Table 5 cure schedule 100 C 5 min, 120 C 5 min, 200 C 60 min; 120 C is the lower end, 200 C the final cure (upper end) |
| 05-29 | `emc_T` | 125 | C | 0 | 0 / 25 | [125, 150] | [25, 150] | R4 | assumed | epistemic | Chen 2022 sec. 3.3 ('the curing temperature of EMC', 125 C) and Table 3 | the source's own text: Table 3 cure 125 C 10 min then 150 C 60 min; 125 C is the lower end, 150 C the post-cure (upper end) |
| 05-30 | `t_heat` | 600 | s | 0 | 300 / 600 | [300, 1200] | [60, -] | R4 | assumed | epistemic | assumed in 05 (10-min heating ramps, not stated) | assumed: a factor 2 each way (300 to 1200 s); the ramp is short against the 3-h cooling; no source |
| 05-31 | `t_cool` | 10800 | s | 0 | 1.02e+04 / 0 | [600, 10800] | [60, -] | R4 | assumed | epistemic | Chen 2022 sec. 3.3 ('cooled to 25 C for 3 h'), read in 05 as a linear 3-h cooling, both coolings | 05's own bound: the moulding cooling in 10 min (600 s) instead of 3 h, applied to both coolings; upper end the 3 h |
| 05-32 | `T_room` | 25 | C | 0 | 5 / 5 | [20, 30] | [10, 40] | R4 | assumed | epistemic | assumed in 05 (measurement and reference temperature 25 C; the paper says 'cooled to 25 C') | assumed: 20 to 30 C spans conventional laboratory ambient |
| 05-33 | `R_wafer` | 150 | mm | 0 | 0 / 2.4 | [150, 152.4] | [100, -] | R4 | assumed | epistemic | assumed in 05 (300-mm wafer); the paper says only '12 inch' | the source's own text: 12 inch = 304.8 mm (radius 152.4 mm, upper end); 150 mm is the lower end |
| 05-34 | `T_c1` | 775 | um | 0 | 0.5 / 0.5 | [774.5, 775.5] | [100, -] | R4 | assumed | epistemic | Chen 2022 sec. 3.3 (0.775 mm) | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-35 | `T_sio2` | 3 | um | 0 | 0.5 / 0.5 | [2.5, 3.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 2: SiO2 3 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-36 | `T_rdl1` | 2 | um | 0 | 0.5 / 0.5 | [1.5, 2.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 2: RDL 1 2 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-37 | `T_pi1` | 5 | um | 0 | 0.5 / 0.5 | [4.5, 5.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 2: PI 1 5 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-38 | `T_rdl2` | 4 | um | 0 | 0.5 / 0.5 | [3.5, 4.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 2: RDL 2 4 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-39 | `T_pi2` | 7 | um | 0 | 0.5 / 0.5 | [6.5, 7.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 2: PI 2 7 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-40 | `die1_sx` | 4 | mm | 0 | 0.5 / 0.5 | [3.5, 4.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 1 size 4 x 8 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm; a large relative floor, the sizes are probably exact design values) |
| 05-41 | `die1_sy` | 8 | mm | 0 | 0.5 / 0.5 | [7.5, 8.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 1 size 4 x 8 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm) |
| 05-42 | `die1_t` | 250 | um | 0 | 0.5 / 0.5 | [249.5, 250.5] | [10, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 1 thickness 250 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-43 | `die1_hb` | 75 | um | 0 | 0.5 / 0.5 | [74.5, 75.5] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 1 bump height 75 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-44 | `die2_sx` | 4 | mm | 0 | 0.5 / 0.5 | [3.5, 4.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 2 size 4 x 4 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm; a large relative floor, the sizes are probably exact design values) |
| 05-45 | `die2_sy` | 4 | mm | 0 | 0.5 / 0.5 | [3.5, 4.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 2 size 4 x 4 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm) |
| 05-46 | `die2_t` | 350 | um | 0 | 0.5 / 0.5 | [349.5, 350.5] | [10, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 2 thickness 350 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-47 | `die2_hb` | 25 | um | 0 | 0.5 / 0.5 | [24.5, 25.5] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 2 bump height 25 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-48 | `die3_sx` | 2 | mm | 0 | 0.5 / 0.5 | [1.5, 2.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 3 size 2 x 2 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm; a large relative floor, the sizes are probably exact design values) |
| 05-49 | `die3_sy` | 2 | mm | 0 | 0.5 / 0.5 | [1.5, 2.5] | [0.5, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 3 size 2 x 2 mm | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm) |
| 05-50 | `die3_t` | 200 | um | 0 | 0.5 / 0.5 | [199.5, 200.5] | [10, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 3 thickness 200 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-51 | `die3_hb` | 47 | um | 0 | 0.5 / 0.5 | [46.5, 47.5] | [1, -] | R4 | assumed | epistemic | Chen 2022 Table 1: die 3 bump height 47 um | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-52 | `pkg` | 12 | mm | 0 | 0.5 / 0.5 | [11.5, 12.5] | [1, -] | R4 | assumed | epistemic | Chen 2022 sec. 2.1 (package 12 x 12 mm) | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 mm); changes the die area fractions and the package-map cells |
| 05-53 | `mould_h` | 500 | um | 0 | 0.5 / 0.5 | [499.5, 500.5] | [100, -] | R4 | assumed | epistemic | Chen 2022 sec. 2.2 and Table 3 (500 um) | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |
| 05-54 | `grind_h` | 250 | um | 0 | 0.5 / 0.5 | [249.5, 250.5] | [10, -] | R4 | assumed | epistemic | Chen 2022 sec. 2.2 (ground to 250 um) | rounding of the last printed digit; the true tolerance is not stated, k* reports the multiple needed (+-0.5 um) |


## 5. Not propagated (model form), listed beside the intervals
05's report items: the die homogenisation (Voigt mixing lowers the curvature by 4.7 % elastic, 6 to 7 % viscoelastic against resolved dies; 05's W_hc is 1.609 / 1.074 mm for steps 2 and 3); the linear
kinematics at w/t = 1.15 (moulding) and 0.96 (grinding), far outside the small-deflection range, so **the interval is the linear model's interval, not a prediction of the wafer**; the relaxation split (one tensile
Prony series on the whole in-plane tensor, constant Poisson ratio); no cure shrinkage; Cu elastic; PI 1 and PI 2 as one cure event; the EMC Prony table as printed (two decades skipped); the paper's own PI model
relaxing less than ours (05 Sec. 6.2); gravity and support; unknown measurement method. 07's nonlinear plate (free, VE, h = 7.5 mm, 1-um imperfection, 60 steps per cooling) takes the same inputs through the same
module constants: it is run at the two extreme corners of steps 2 and 3 (4 runs) and the values are reported with **no verdict**.

## 6. Propagation
- **Slopes:** central differences, there is no adjoint for the viscoelastic history. One forward run (VE-P, **n = 12**, 120 steps per cooling, 3-D wafer) at each end of the k = 1 interval of every input that differs from
  nominal (the other inputs nominal) gives the one-sided slopes s-, s+ and the secant; asymmetry |s+ - s-| / max(|s+|, |s-|) is reported per input; above 10 % the linear corner is approximate there.
- **Interval by the linear corner** (secant slopes) and the one-sided corner, at factor k; the model interval at k is their union (plus u_num), widened at k = 1 to every end, vertex and corner run. For k > 1 it contains
  the k = 1 interval.
- **Corner runs:** for each of the three quantities one run at the predicted minimum corner and one at the maximum (6 runs, k = 1 ends). **Plus 16 random vertices** of the k = 1 box (`numpy.random.default_rng(15)`, each input at
  its lower or upper end with equal probability, one run each, the three steps from the same run). Any run exceeding the predicted linear corner widens the interval and is reported.
- **Mesh:** propagation at n = 12 (about 176 s and 2.1 GB per run) instead of the reporting mesh n = 16 (316 s, 3.9 GB), for cost. Numerical uncertainty added on both sides of each interval (`uq15a_analyze.numerics`):
  u_mesh = |W(n = 24) - W(n = 12)| and u_time = |W(240 steps) - W(120 steps)| at n = 12, both from 05's stored VE-P runs (signed ptp) added; step 1 has u_mesh = 0 (0.128437 mm at every level).
  The nominal at n = 12 differs from the n = 16 value used in 05's verdict by this order (3e-4 mm).
- **Verdict per quantity, U_m = 0:** **inconsistent** if the model and measured intervals do not overlap at the protocol ranges (k = 1, widened) and still do not with every R3/R4 half-width doubled (k = 2, clipped at the physical bounds
  of the table); **consistent** if they overlap at k = 1 and still do with every half-width halved; otherwise **not decidable under the protocol**. **k\*** the smallest factor on all R3/R4 half-widths at which they overlap
  (0 if they overlap without any R3/R4 width; inf if never within the bounds); **U_m\*** the smallest half-width added to the measured interval for overlap at k = 1 (the gap), campaign value the maximum. Also reported, per step:
  **whether an actual run reaches the measured interval**: (a) a run value lies inside it; (b) the runs bracket it (minimum below and maximum above its ends; by continuity of the response over the box the model then reaches it, but no single run did);
  the nearest run value is given.
- **Wrapper and variant checks (campaign 14's A2 lesson):** every job carries the label `15A-hashed`; the worker asserts the label and that every input value is one of the two ends of that input's k = 1 interval
  in `scripts/uq15a_inputs.py`, and that an end job `15A-<input>-lo|hi` matches its end; a failed assertion is recorded and makes the worker and the pool exit non-zero so the `&&` chain stops. The corner and nonlinear-corner
  jobs are generated from the end runs and carry the same assertions. At nominal values the original module literals of `chen_fowlp.py` are kept (no recomputation), so a nominal run is exactly a run of 05.

## 7. Memory and run rules
Guard (36 GB, pattern `(scripts/(uq15[abc]|chen|sun|floor|joint12)_|warp-fem/\.venv/bin/python)`, until 2026-12-02 16:15 KST) is running from the main session; none is started here. Per-solve budget 8 GB, 16 GB in flight for 15A, at most 3 workers
x 4 threads, `memory_pressure | tail -1` >= 45 % free before every start (polled 30 s), a run estimated above 8 GB would run alone. Peak resident size in the ladder (`/usr/bin/time -l`): VE-P n = 16 4.48 GB; n = 12 runs 3.13 GB
(three at a time in the ladder); 07's plate 3.29 GB. Estimates for phase 2: 3.3 GB per 3-D run (ladder peaks 2.5 to 3.1 GB, +30 % margin; three workers 9.9 GB), 4.5 GB per plate run (measured 3.3 GB at nominal; three workers 13.5 GB). Log `results/15A/run.log` (`HH:MM:SS start <id> free=<n>% :: <args>`,
`HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>`); results are appended to `results/15A/runs/*.jsonl` after every run. After a crash or reboot nothing is relaunched. Other agents run parts 15B and 15C at the same time; this part keeps to its share.

**Run plan (`scripts/uq15a_phase2.sh`, after "go"):** 1 nominal + 102 range-end runs, 16 random vertices, 6 corner runs, 4 nonlinear-plate corner runs. About 125 runs of 3 min on three workers, then 4 plate runs of about 7.5 min: an estimated 2.5 hours.

## 8. Amendments
An amendment file with its reason, its changed scripts and its own hash, written before its first run. The verdict stays under this hashed text.

## 9. Verification ladder (check runs, declared not blind; `results/15A/ladder/`)
| step | check | n | worst relative difference | tolerance | result |
|---|---|---|---|---|---|
| nom16 | VE-P at the reporting mesh n = 16 through the wrapper against `results/05/runs/P-ve-n16.json` (signed ptp, 3 steps) | 3 | 0.00e+00 | 1e-06 | pass |
| a | n = 12 nominal (`P-ve-n12`), EMC modulus factor +-5 % (`S-Escale+/-`) and the central difference of the two against 05's stored sensitivity | 11 | 0.00e+00 | 1e-06 | pass |
| b | stored setting runs `S-pishift+/-`, `S-a1+/-` (EMC CTE +-5 %), `S-diet+` (dies x 1.01) | 15 | 6.95e-08 | 1e-06 | pass |
| c | stored bound runs `B-ve-fcu0.6`, `B-ve-fcu0`, `B-ve-ox300`, `B-ve-cu120` | 12 | 0.00e+00 | 1e-06 | pass |
| nl | 07's nonlinear VE plate at the nominal inputs against `results/07/runs/nl-ve-h7.5.json` | 3 | 0.00e+00 | 1e-06 | pass |

- Every stored value is reproduced to at most 1e-6 through the `uq15a_` wrapper, so the patched inputs reproduce 05's own setting runs (EMC modulus factor, PI shift, EMC CTE, die thickness, f_Cu, SiO2 and Cu stress-free
  temperatures); the central difference of the EMC modulus factor equals 05's stored sensitivity.
- **Plumbing check** (`scripts/uq15a_plumb.py`, n = 4, 24 steps, `results/15A/ladder/plumb.json`): every input set to an end of its interval changes W, except `emc_a2`, `emc_Tg`: the CTE above Tg and the glass-transition temperature
  do not act in a history that stays below Tg (cooling from 125 C; Tg 143 C), as expected. Their one-at-a-time slopes will be zero, which is a result of the model, not a wrapper failure. They act when the EMC is born above 143 C, i.e. in the emc_T upper end (150 C) and in the vertex runs; that interaction is not in the linear corner and is covered only by the end run of emc_T, the corner and the vertex runs.
- 07's nonlinear plate path through the wrapper is reproduced at the nominal inputs (step `nl`).

## References
[1] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.

[2] NASA, "Standard for Models and Simulations," NASA-STD-7009B, Office of the NASA Chief Engineer, Washington, DC, USA, Mar. 5, 2024.
