# 14 protocol: input and referent uncertainty for 03 (Cheng FCCSP) and 04 (Hu panel)

Written 2026-11-30 (KST, time in `results/14/protocol.sha256`), **before any propagation run**. It is not changed after the hash is taken; any later change
is an amendment and the verdict stays under this text. Its SHA-256 and the SHA-256 of every `scripts/uq14_*.py` are in `results/14/protocol.sha256`. Public papers only:
Cheng et al. [1] and Hu et al. [2] (both CC BY 4.0). Claude only; no company data. The brief is `physicsnemo/.dispatch/CAMPAIGN-14-UNCERTAINTY.md`.

## 1. Question

03 and 04 failed against their measurements and their reports blame model form. Could the uncertainty of the inputs and of the measurements, estimated from the sources,
explain the misses instead? If the measured values (and 03's measured thickness trends) lie outside the model's uncertainty interval even with generous ranges, the
model-form diagnosis stands on firmer ground; if they lie inside, the reports' diagnosis is not established and has to be corrected. The answer also bears on the DP, IP
and UC levels of 03 and 04 in the credibility report (NASA-STD-7009B [3], E.3.4: overlap of uncertainty intervals).

## 2. What was known when this was written (this protocol is not blind)

- Every baseline model value (03: 92.756 / 78.987 / 66.990 um at N = 12 aligned; 04: the step values of model P), every measured value and the adjoint gradients of 03 (seven
  inputs, three vehicles) and 04 (14 inputs, step 5) were known and are in the reports of 03 and 04. 03's calibration result (EMC modulus at the +30 % bound) and 04's
  failure (0 of 15 values within 25 %) were known.
- The verification ladder (Sec. 9) was run before this protocol; those are check runs of baselines and gradients, declared "not blind".
- The second reading of Fig. 6 (rule R2) was made by pixel extraction after the reading in use was known. The extraction does not depend on how the first reading was made, but
  the author of both was not blind to it.
- No range-end run, no corner run and no random-vertex run has been made. The linearity report (asymmetry of the one-sided slopes, brief "Verification ladder") is computed
  from the range-end runs, which are propagation runs, so it is produced in phase 2 and reported with the propagation.
- Ranges follow rules R1 to R4 only, never their effect on the result. Every range is written below, before the first propagation run.

## 3. Quantities (as defined in 03 and 04; their own verdicts are not changed)

- **03:** W = w(centre) - w(corner) on the substrate bottom after mould cure (stage S4, 25 C), um; quarter model, aligned mesh N = 12, one element per slab, Q2 hexahedra
  (`scripts/cheng_warp.py`); vehicles TV1, TV2, TV3; trends dW_EMC = W(TV1) - W(TV2) (20 um more EMC) and dW_die = W(TV2) - W(TV3) (25 um less die). The inputs of a run are one
  vector shared by the vehicles (materials, process temperatures, substrate stack, package and die size, bump layer); only the EMC and die thickness belong to one vehicle each,
  and these are separate inputs per vehicle. The trends are formed per run, never from independent intervals. The paper defines warpage as maximum minus minimum of the
  z displacement [1]; W equals the bottom peak-to-valley at the baseline (03), and |ptp - W| is logged for every run and reported.
- **04:** L = w(+-300, 0) - w(0, 0), S = w(0, +-350) - w(0, 0), D = w(+-300, +-350) - w(0, 0) on the glass bottom after cooling at the end of each of the 5 process steps
  (15 quantities), signed as in 04 (`scripts/hu_foplp.py`, model P, Q2 hexahedra, plane-stress thin layers). The comparison is on magnitudes |L|, |S|, |D| as in 04: the model
  interval of the signed value is mapped to an interval of |.| (it starts at 0 if it contains 0).

## 4. Inventory of inputs and measured values

### 4.1 Rules (in order), classification

- **R1** the paper states a tolerance, scatter, resolution or sample count: use it. **R2** read from a figure: digitising uncertainty = half the difference of an independent
  second reading against the reading in use, at least half the smallest readable step (one pixel of the downloaded figure). **R3** printed value, no uncertainty stated: a cited public
  source for the variability of that property class, flagged "estimated"; otherwise R4. **R4** assumed: a range with a written reason (physical bound, the source's own text,
  or 03's hashed +-30 % bounds, `results/03-protocol.md`, where they apply), flagged "assumed".
- The interval of an input at factor k on its R3/R4 extents is [x0 - e2 - k e_lo, x0 + e2 + k e_hi], clipped at the physical bounds of the table; e2 is the R2 part and is never
  scaled. All inputs are **epistemic**: the value is fixed but unknown for these test vehicles, and it is propagated as an interval. No distribution is given or assumed. The unit-to-unit
  scatter of the physical vehicles (aleatory) is not an input: it is carried by the measured values (Sec. 5).
- 03's +-30 % was fixed for the EMC CTE and modulus scales. It is applied here to every value that is read or printed without a stated uncertainty because no source gives a
  narrower, supportable figure; this is a choice, written here, and k* (Sec. 8) reports by what factor the ranges would have to change. Geometry with only printed digits gets the
  rounding bound of the last printed digit: the smallest range the source supports. The true tolerances are not stated, are probably larger, and are not invented.
- Count by rule: **03, 38 inputs:** R2+R4 6 (the six curve scales), R3 1 (Si modulus), R4 31. **04, 40 inputs:** R4 39, R2 1 (the gap). **Measured:** 03, R1 for all three vehicles
  (stated 'Warpage range' and printed digits); 04, R1 (printed digits) for all 15 values, no scatter or sample count stated.
- Solder (Fig. 6c) is not in the model of 03 (bumps are smeared as Cu + EMC); nothing was digitised for it.

### 4.2 R2: second reading of Cheng Fig. 6 and of Hu Fig. 5

Pixel extraction (`scripts/uq14_digitize.py`; the downloaded figure images are in `results/14/private/`, git-ignored): axes from the frame and tick pixels, black curve = E, dashed red = CTE.
The scale of a curve is judged by the integral over the window of the quantity it acts on (EMC 25 to 175 C; prepreg and solder mask 25 to 217 C). Results are in
`results/14/r2-cheng-fig6.json` (SHA-256 `701e75bb5a4dd872890a4d8e9e41dabd71e08702cd44c27da1e353a30175c277`) with the point-by-point table.

| curve | window (C) | integral, reading in use | integral, second reading | difference (%) | half difference (%) | floor, half a pixel (%) | R2 half-width of the scale (%) |
|---|---|---|---|---|---|---|---|
| `emc_E` | 25 to 175 | 2445.2 | 2519.9 | +3.05 | 1.53 | 0.56 | **1.53** |
| `emc_cte` | 25 to 175 | 2941.2 | 2996.2 | +1.87 | 0.93 | 0.92 | **0.93** |
| `pp_E` | 25 to 217 | 3857.9 | 3932.2 | +1.93 | 0.96 | 0.54 | **0.96** |
| `pp_cte` | 25 to 217 | 2296.2 | 2313.0 | +0.73 | 0.37 | 0.75 | **0.75** |
| `sm_E` | 25 to 217 | 398.5 | 407.9 | +2.35 | 1.17 | 0.87 | **1.17** |
| `sm_cte` | 25 to 217 | 15187.9 | 15170.9 | -0.11 | 0.06 | 0.69 | **0.69** |

Hu Fig. 5, gap between the two middle top strips (31.1 mm assumed in 04): the gap is 42.5 px; with the 600.0 mm frame, the 170.5 mm and the 139.4 mm labelled
dimensions as scales it reads 31.17, 31.51, 30.70 mm (mean 31.13 mm); half difference 0.013 mm, floor half a pixel
0.366 mm, so R2 = **0.366 mm** (`results/14/r2-hu-fig5.json`, SHA-256 `86d4c4624e27a32d4435604b840b5706647f60d9d23938878fa4a48db5f07c30`).
The 15 measured values of 04 were also re-read from the Fig. 12 data labels (image) and agree with the 15 values used in 04 (printed to 0.1 um for L and S, 0.01 um for D).

### 4.3 The inventory (every input, nominal, range, rule, class, reason)

Each curve scale in 03 is a scale on the whole curve read from Fig. 6, so it cannot represent a change of shape (glass-transition region); this is model form and is not propagated.

| # | input | nominal | unit | R2 half-width | R3/R4 extent (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| | **03** | | | | | | | | | | | |
| 03-1 | `emc_cte` | 1 | scale | 0.009335 | 0.3 / 0.3 | [0.69067, 1.3093] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6a (EMC CTE curve, scale on thermal strain 175 to 25 C); the curve was read by eye in 03 | R2: 0.93 % from the second reading (pixel digitising, window 25 to 175 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-2 | `emc_E` | 1 | scale | 0.01526 | 0.3 / 0.3 | [0.68474, 1.3153] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6a (EMC modulus curve, scale); the curve was read by eye in 03 | R2: 1.53 % from the second reading (pixel digitising, window 25 to 175 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-3 | `pp_cte` | 1 | scale | 0.00752 | 0.3 / 0.3 | [0.69248, 1.3075] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6b (prepreg CTE curve, scale on thermal strain from 145 C); the curve was read by eye in 03 | R2: 0.75 % from the second reading (pixel digitising, window 25 to 217 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-4 | `pp_E` | 1 | scale | 0.009634 | 0.3 / 0.3 | [0.69037, 1.3096] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6b (prepreg modulus curve, scale); the curve was read by eye in 03 | R2: 0.96 % from the second reading (pixel digitising, window 25 to 217 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-5 | `sm_cte` | 1 | scale | 0.00687 | 0.3 / 0.3 | [0.69313, 1.3069] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6d (solder-mask CTE curve, scale on thermal strain from 145 C); the curve was read by eye in 03 | R2: 0.69 % from the second reading (pixel digitising, window 25 to 217 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-6 | `sm_E` | 1 | scale | 0.01173 | 0.3 / 0.3 | [0.68827, 1.3117] | [0, -] | R2+R4 | assumed | epistemic | Cheng 2023 Fig. 6d (solder-mask modulus curve, scale (not a parameter of 03; added by uq14)); the curve was read by eye in 03 | R2: 1.17 % from the second reading (pixel digitising, window 25 to 217 C). R4: the paper gives the TMA/DMA curves without any measurement uncertainty; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-7 | `phi` | 0.15 | - | 0 | 0.15 / 0.15 | [0, 0.3] | [0, 1] | R4 | assumed | epistemic | assumed in 03 (bump layer 40 um under the die smeared as phi Cu + (1-phi) EMC) | physical bounds: no Cu (0) to a full array of the 30 x 60 um pillar footprint of Table 1 (CPB 0.03 x 0.06 mm) at 80 um pitch (0.28), rounded to 0.30; bump count and pitch are not given |
| 03-8 | `T_bond` | 217 | C | 0 | 17 / 43 | [200, 260] | [25, 260] | R4 | assumed | epistemic | assumed in 03 (effective stress-free temperature of die and bumps); the paper states a 260 C die-bonding temperature (text) and a solder modulus that falls to ~0 near 215 C (Fig. 6c) | the source's own text: upper bound 260 C (stated bonding temperature); lower end 200 C, where the Fig. 6c solder modulus has not yet reached zero |
| 03-9 | `E_si` | 160 | GPa | 0 | 36 / 36 | [124, 196] | [1, -] | R3 | estimated | epistemic | Cheng 2023 text (Si 160 GPa, printed without uncertainty) | R3: Hopcroft, Nix, Kenny, J. Microelectromech. Syst. 19(2), 229-238, 2010, doi:10.1109/JMEMS.2009.2039697, abstract: for silicon 'the correct value of E for analyzing two different designs ... may differ by up to 45 %' (crystal orientation); half of 45 % taken as the half-width (22.5 %). Orientation and wafer cut are not stated by the paper |
| 03-10 | `E_cu` | 121 | GPa | 0 | 36.3 / 36.3 | [84.7, 157.3] | [1, -] | R4 | assumed | epistemic | Cheng 2023 text (Cu 121 GPa) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-11 | `cte_si` | 2.8 | ppm/K | 0 | 0.84 / 0.84 | [1.96, 3.64] | [0.1, -] | R4 | assumed | epistemic | Cheng 2023 text (Si 2.8 ppm/K, used as a constant) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-12 | `cte_cu` | 16.3 | ppm/K | 0 | 4.89 / 4.89 | [11.41, 21.19] | [0.1, -] | R4 | assumed | epistemic | Cheng 2023 text (Cu 16.3 ppm/K, used as a constant) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 03-13 | `T_sub` | 145 | C | 0 | 26.9 / 26.9 | [118.1, 171.9] | [25, 260] | R4 | assumed | epistemic | Cheng 2023 Sec. 5.1: 'the stress-free temperature of the substrate is set 145 C to model the initial warpage of the substrate, i.e., about 67 um +- 15 um' | the source's own text: the paper sets 145 C to reproduce an initial substrate warpage of 67 +- 15 um (+-22 %); warpage taken proportional to (T - 25 C) = 120 K, so +-0.224 x 120 K = +-26.9 K |
| 03-14 | `T_emc` | 175 | C | 0 | 25 / 0 | [150, 175] | [25, 175] | R4 | assumed | epistemic | Cheng 2023 text (mold cure temperature 175 C); used as the EMC stress-free temperature | physical bound: the EMC cannot be stress-free above its cure temperature (175 C, upper bound); lower end 150 C, where the reading in use of the Fig. 6a modulus has fallen to half of its 25 C value (the glass-transition region) |
| 03-15 | `T_room` | 25 | C | 0 | 5 / 5 | [20, 30] | [10, 40] | R4 | assumed | epistemic | assumed in 03 (the paper says 'room temperature' for the moire measurement) | assumed: 20 to 30 C spans conventional laboratory ambient; the paper gives no number |
| 03-16 | `rho_cu` | 1 | - | 0 | 0.3 / 0 | [0.7, 1] | [0, 1] | R4 | assumed | epistemic | Cheng 2023 Table 1 lists each metal layer at the full 15.0 x 15.0 mm; trace density is not given (03: full copper sheets) | physical bound 1 (a full sheet) as upper end; lower end 0.70 = 03's hashed -30 %; the remaining fraction is taken as prepreg-like dielectric (assumed) |
| 03-17 | `nu_si` | 0.28 | - | 0 | 0.084 / 0.084 | [0.196, 0.364] | [0, 0.49] | R4 | assumed | epistemic | assumed in 03 (the paper gives no Poisson ratio) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49) |
| 03-18 | `nu_cu` | 0.34 | - | 0 | 0.102 / 0.102 | [0.238, 0.442] | [0, 0.49] | R4 | assumed | epistemic | assumed in 03 (the paper gives no Poisson ratio) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49) |
| 03-19 | `nu_emc` | 0.3 | - | 0 | 0.09 / 0.09 | [0.21, 0.39] | [0, 0.49] | R4 | assumed | epistemic | assumed in 03 (the paper gives no Poisson ratio) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49) |
| 03-20 | `nu_pp` | 0.2 | - | 0 | 0.06 / 0.06 | [0.14, 0.26] | [0, 0.49] | R4 | assumed | epistemic | assumed in 03 (the paper gives no Poisson ratio) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49) |
| 03-21 | `nu_sm` | 0.35 | - | 0 | 0.105 / 0.105 | [0.245, 0.455] | [0, 0.49] | R4 | assumed | epistemic | assumed in 03 (the paper gives no Poisson ratio) | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 for an isotropic solid (clipped at 0.49) |
| 03-22 | `pkg` | 15 | mm | 0 | 0.05 / 0.05 | [14.95, 15.05] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown) 15.0 | rounding of the printed digit (+-0.05 mm); the true tolerance is not stated, k* reports the multiple needed |
| 03-23 | `die_x` | 8.6 | mm | 0 | 0.05 / 0.05 | [8.55, 8.65] | [1, -] | R4 | assumed | epistemic | Cheng 2023 text and Table 1 (8.6) | rounding of the printed digit (+-0.05 mm) |
| 03-24 | `die_y` | 8.2 | mm | 0 | 0.05 / 0.05 | [8.15, 8.25] | [1, -] | R4 | assumed | epistemic | Cheng 2023 text and Table 1 (8.2) | rounding of the printed digit (+-0.05 mm) |
| 03-25 | `bump` | 40 | um | 0 | 0.5 / 0.5 | [39.5, 40.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown) (CPB 40) | rounding of the printed integer (+-0.5 um) |
| 03-26 | `sub0` | 16 | um | 0 | 0.5 / 0.5 | [15.5, 16.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): solder mask 2 (bottom) 16; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-27 | `sub1` | 16 | um | 0 | 0.5 / 0.5 | [15.5, 16.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): metal layer 3 16; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-28 | `sub2` | 45 | um | 0 | 0.5 / 0.5 | [44.5, 45.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): prepreg 2 45; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-29 | `sub3` | 18 | um | 0 | 0.5 / 0.5 | [17.5, 18.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): metal layer 2 18; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-30 | `sub4` | 45 | um | 0 | 0.5 / 0.5 | [44.5, 45.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): prepreg 1 45; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-31 | `sub5` | 18 | um | 0 | 0.5 / 0.5 | [17.5, 18.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): metal layer 1 18; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-32 | `sub6` | 10 | um | 0 | 0.5 / 0.5 | [9.5, 10.5] | [1, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): solder mask 1 (top) 10; the text gives the substrate total as 168 um (sum of the seven layers = 168) | rounding of the printed integer (+-0.5 um) |
| 03-33 | `emc_TV1` (TV1) | 430 | um | 0 | 0.5 / 0.5 | [429.5, 430.5] | [100, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): EMC 430 (TV1); EMC thickness taken as the mould cap above the substrate (assumed in 03) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| 03-34 | `die_TV1` (TV1) | 200 | um | 0 | 0.5 / 0.5 | [199.5, 200.5] | [50, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): die 200 (TV1) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| 03-35 | `emc_TV2` (TV2) | 450 | um | 0 | 0.5 / 0.5 | [449.5, 450.5] | [100, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): EMC 450 (TV2); EMC thickness taken as the mould cap above the substrate (assumed in 03) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| 03-36 | `die_TV2` (TV2) | 200 | um | 0 | 0.5 / 0.5 | [199.5, 200.5] | [50, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): die 200 (TV2) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| 03-37 | `emc_TV3` (TV3) | 450 | um | 0 | 0.5 / 0.5 | [449.5, 450.5] | [100, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): EMC 450 (TV3); EMC thickness taken as the mould cap above the substrate (assumed in 03) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| 03-38 | `die_TV3` (TV3) | 175 | um | 0 | 0.5 / 0.5 | [174.5, 175.5] | [50, -] | R4 | assumed | epistemic | Cheng 2023 Table 1 (printed to the unit shown): die 175 (TV3) | rounding of the printed integer (+-0.5 um); one value per vehicle, independent between vehicles |
| | **04** | | | | | | | | | | | |
| 04-1 | `diel_cte` | 65 | ppm/K | 0 | 25 / 19.5 | [40, 84.5] | [1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 65 | the source's own text: the Table 3 RM equivalents imply a dielectric CTE of 40 ppm/K (04 report, Sec. 1), lower end 40; upper end +30 % (04's hashed physical range 45.5 to 84.5, upper limit used) |
| 04-2 | `diel_E` | 3.5 | GPa | 0 | 1.05 / 1.05 | [2.45, 4.55] | [0.05, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 3.5 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty (the equivalents imply 3.09 GPa, inside the range) |
| 04-3 | `cu_cte` | 17 | ppm/K | 0 | 5.1 / 5.1 | [11.9, 22.1] | [0.1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 17 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-4 | `cu_E` | 120 | GPa | 0 | 36 / 36 | [84, 156] | [1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 120 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-5 | `wal_cte` | 2.9 | ppm/K | 0 | 0.87 / 0.87 | [2.03, 3.77] | [0.1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 2.9 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-6 | `wal_E` | 112 | GPa | 0 | 33.6 / 33.6 | [78.4, 145.6] | [1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 112 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-7 | `rel_cte` | 3.78 | ppm/K | 0 | 1.134 / 1.134 | [2.646, 4.914] | [0.1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 3.78 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-8 | `rel_E` | 3.54 | GPa | 0 | 1.062 / 1.062 | [2.478, 4.602] | [0.05, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 3.54 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-9 | `glass_cte` | 3.8 | ppm/K | 0 | 1.14 / 1.14 | [2.66, 4.94] | [0.1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 and text ('verified CTE of 3.8 ppm/C') | no uncertainty stated for the verification; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty |
| 04-10 | `glass_E` | 77 | GPa | 0 | 7 / 7 | [70, 84] | [1, -] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 77 (Glass_1) | the source's own text: Table 3 lists glass carriers with 70 and 77 GPa; the 7 GPa span is taken as the half-width |
| 04-11 | `T_diel` | 230 | C | 0 | 162 / 0 | [68.03, 230] | [25, 230] | R4 | assumed | epistemic | Hu 2026 text (dielectric cured at 230 C); used as the dielectric stress-free temperature of every RDL step | the source's own text: 230 C is the actual process temperature (upper bound); Table 4 lists reference temperatures down to 68.03 C for the same layers (lower end) and the text says the actual temperature 'may introduce discrepancies' |
| 04-12 | `T_rel` | 230 | C | 0 | 162 / 0 | [68.03, 230] | [25, 230] | R4 | assumed | epistemic | Hu 2026 text (release layer applied at 230 C) | same rule as T_diel (Table 4 lower end 68.03 C, upper bound 230 C) |
| 04-13 | `T_wal` | 360 | C | 0 | 130 / 0 | [230, 360] | [25, 360] | R4 | assumed | epistemic | Hu 2026 text (WAL deposited at 360 C) | the source's own text: 360 C is the deposition temperature (upper bound); lower end 230 C, the next stated process temperature (release layer) |
| 04-14 | `T_room` | 25 | C | 0 | 5 / 5 | [20, 30] | [10, 40] | R4 | assumed | epistemic | Hu 2026 Fig. 8 (profiles end at 25 C); the measurement temperature is not stated | assumed: 20 to 30 C spans conventional laboratory ambient |
| 04-15 | `cov` | 1 | scale | 0 | 0.3 / 0.3 | [0.7, 1.3] | [0, 3.7] | R4 | assumed | epistemic | Hu 2026 Table 1 (Cu area ratio RM1 26.6, RM2 10.43, RM3 5.39 %), one common scale on the three values | 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; the paper gives no tolerance |
| 04-16 | `nu_glass` | 0.22 | - | 0 | 0.066 / 0.066 | [0.154, 0.286] | [0, 0.49] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 0.22 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 04-17 | `nu_wal` | 0.24 | - | 0 | 0.072 / 0.072 | [0.168, 0.312] | [0, 0.49] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 0.24 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 04-18 | `nu_rel` | 0.23 | - | 0 | 0.069 / 0.069 | [0.161, 0.299] | [0, 0.49] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 0.23 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 04-19 | `nu_diel` | 0.3 | - | 0 | 0.09 / 0.09 | [0.21, 0.39] | [0, 0.49] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 0.3 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 04-20 | `nu_cu` | 0.36 | - | 0 | 0.108 / 0.108 | [0.252, 0.468] | [0, 0.49] | R4 | assumed | epistemic | Hu 2026 Table 3 (printed value) 0.36 | the paper gives no uncertainty for its material properties; 03's hashed +-30 % bound (results/03-protocol.md), applied to a printed or read value with no stated uncertainty; physical bound 0 <= nu < 0.5 (clipped at 0.49) |
| 04-21 | `t_glass` | 1100 | um | 0 | 0.5 / 0.5 | [1099.5, 1100.5] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 1100 | rounding of the printed digits (+-0.5 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-22 | `t_wal` | 0.91 | um | 0 | 0.005 / 0.005 | [0.905, 0.915] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 0.91 | rounding of the printed digits (+-0.005 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-23 | `t_rel` | 1.56 | um | 0 | 0.005 / 0.005 | [1.555, 1.565] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 1.56 | rounding of the printed digits (+-0.005 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-24 | `t_rp1` | 9.1 | um | 0 | 0.05 / 0.05 | [9.05, 9.15] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 9.1 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-25 | `t_rm1` | 9.1 | um | 0 | 0.05 / 0.05 | [9.05, 9.15] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 9.1 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-26 | `t_rp2` | 3.9 | um | 0 | 0.05 / 0.05 | [3.85, 3.95] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 3.9 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-27 | `t_rm2` | 5.2 | um | 0 | 0.05 / 0.05 | [5.15, 5.25] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 5.2 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-28 | `t_rp3` | 3.9 | um | 0 | 0.05 / 0.05 | [3.85, 3.95] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 3.9 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-29 | `t_rm3` | 5.2 | um | 0 | 0.05 / 0.05 | [5.15, 5.25] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 5.2 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-30 | `t_rp4` | 3.9 | um | 0 | 0.05 / 0.05 | [3.85, 3.95] | [0.01, -] | R4 | assumed | epistemic | Hu 2026 Fig. 6 label (um) 3.9 | rounding of the printed digits (+-0.05 um); the true thickness tolerance is not stated, k* reports the multiple needed |
| 04-31 | `panel_x` | 600 | mm | 0 | 0.05 / 0.05 | [599.95, 600.05] | [100, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 label 600.0 | rounding of the printed digit (+-0.05 mm) |
| 04-32 | `panel_y` | 700 | mm | 0 | 0.05 / 0.05 | [699.95, 700.05] | [100, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 label 700.0 | rounding of the printed digit (+-0.05 mm) |
| 04-33 | `d_30p9` | 30.9 | mm | 0 | 0.05 / 0.05 | [30.85, 30.95] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 30.9 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-34 | `d_139p4` | 139.4 | mm | 0 | 0.05 / 0.05 | [139.35, 139.45] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 139.4 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-35 | `d_170p5` | 170.5 | mm | 0 | 0.05 / 0.05 | [170.45, 170.55] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 170.5 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-36 | `d_25p3` | 25.3 | mm | 0 | 0.05 / 0.05 | [25.25, 25.35] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 25.3 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-37 | `d_64p7` | 64.7 | mm | 0 | 0.05 / 0.05 | [64.65, 64.75] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 64.7 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-38 | `d_78p5` | 78.5 | mm | 0 | 0.05 / 0.05 | [78.45, 78.55] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 78.5 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-39 | `d_341p6` | 341.6 | mm | 0 | 0.05 / 0.05 | [341.55, 341.65] | [0.5, -] | R4 | assumed | epistemic | Hu 2026 Fig. 5 dimension label 341.6 | rounding of the printed digit (+-0.05 mm); labelled dimension, read as printed |
| 04-40 | `gap` | 31.1 | mm | 0.3661 | 0 / 0 | [30.734, 31.466] | [1, -] | R2 | assumed | epistemic | Hu 2026 Fig. 5: gap between the two middle top Cu strips, not dimensioned; 31.1 mm assumed in 04 (= 170.5 - 139.4) | R2: second reading by pixel scaling of Fig. 5 gives 31.13 mm (three scales: frame 600.0, label 170.5, label 139.4); half difference 0.013 mm, floor half a pixel = 0.366 mm |


### 4.4 What is not propagated (model form, stated)

- **03:** the EMC is linear elastic (no viscoelasticity, no cure shrinkage, which the paper's own FEM shows to be a 23 um effect on TV1); perfect bonding; the staged element-birth
  model with an effective die-attach temperature; the smeared bump layer (no solder, no pillar geometry); the EMC thickness taken as the mould cap above the substrate;
  copper layers' non-copper fraction taken as prepreg-like (the fill material is assumed, only its fraction is an input); the Poisson-ratio edge effect of 03 Sec. 3 (+5e-4 to +2e-3);
  W as the quantity (not ptp).
- **04:** linear small-deflection elasticity while w/h = 2.5 to 11 from step 2 (geometric nonlinearity, 04 Sec. 4.4); Cu elastic and plated at room temperature (the Cu-at-230 C variant, x1.51,
  is a model form); the Voigt homogenisation of the RM layers and the interpretation of Table 1 inside the Fig. 5 regions (2.7 %); plane-stress thin layers; no gravity or measuring
  support; the unknown measurement method, reference and temperature; intrinsic film stress (SiN, WAL); the 360/230/230/25 C process-temperature model itself (only the numbers are inputs).
- **So the interval of 04 for steps 2 to 5 is the linear model's interval, not a prediction of the panel.** Only step 1 is inside the linear range (w/h 0.19).

## 5. Measured values and their reading uncertainty

- **03** (Cheng Table 4, shadow moire, bottom of the substrate, room temperature, after mould cure): mean 49.4 / 41.2 / 38.0 um with the stated 'Warpage range' (42.0 to 58.0 / 35.0 to 49.0 /
  34.0 to 42.0 um); the number of units and the nature of the range (scatter or instrument) are not stated. Printed digits give +-0.05 um on each printed value.
  - **Reading A (the verdict reading, R1):** the stated range, widened by the printed-digit resolution: W interval = [low - 0.05, high + 0.05]; trends by interval arithmetic of the two
    ranges, dW_EMC in [low1 - high2 - 0.1, high1 - low2 + 0.1] = [-7.1, 23.1], dW_die in [low2 - high3 - 0.1, high2 - low3 + 0.1] = [-7.1, 15.1] um. **This reading is very wide for the trends**
    (it admits a negative trend); it is the literal application of R1 and is written here so that it cannot be chosen afterwards.
  - **Reading B (reported with its own verdict and k*, U_m*; does not replace A):** the means only, +-0.05 um each (trends +-0.1 um): 49.4 / 41.2 / 38.0, dW_EMC 8.2, dW_die 3.2 um.
- **04** (Hu Fig. 12 data labels, step 5 also Table 5): the 15 printed values, interval = value +- half of the last printed digit (0.05 for L and S, 0.005 for D). The paper states no scatter,
  uncertainty or sample count, so U_m = 0 for the verdicts, and **U_m\*** (below) is reported instead.

## 6. Propagation

Slopes of a quantity q with respect to an input are taken at the k = 1 interval ends. For every input one forward run at each end that differs from the nominal (the other inputs at nominal)
gives the one-sided slopes s- = (q0 - q(lo))/(x0 - lo), s+ = (q(hi) - q0)/(hi - x0) and the secant (q(hi) - q(lo))/(hi - lo). The asymmetry |s+ - s-|/max(|s+|, |s-|) is reported for every input;
above 10 % the linear corner is approximate for that input and the corner runs are relied on.

- **Adjoint gradients** where they exist: 03, all 16 entries of its parameter vector at the nominal inputs, per vehicle (the ladder run `verify-03-ad`; the vector is 03's seven inputs plus
  nine more read by `scripts/uq14_cheng.py`, see below); 04, the 15 entries of its parameter vector (14 of 04 plus the room temperature) for each step 1 to 5 (L, S, D), jobs `04-ad-step1..5` at
  h = 50 mm. Other inputs (Poisson ratios, every thickness and length): secant slopes from the range-end runs.
- **Interval by the linear corner** (slope = adjoint where it exists, secant otherwise; per input the extreme of slope x displacement over the two ends; sum over inputs) and by the
  **one-sided corner** (s- on the lower side, s+ on the upper side), at factor k. The model interval at k is their union (plus u_num, below). At k = 1 it is widened to every observed run value
  (below). For k > 1 it contains the k = 1 interval.
- **Corner runs:** for every quantity (03: W TV1, TV2, TV3, dW_EMC, dW_die; 04: the 15 signed values) one forward run at the linear-corner vertex predicted to give its minimum and one for its
  maximum (`uq14_analyze corners0x`, k = 1 ends; 03 trends: both vehicles with the same vector). **Plus 32 random vertices per 03 vehicle:** 32 random vertices of the k = 1 box (seed 14,
  `numpy.random.default_rng(14)`, each input at its lower or upper end with equal probability), each run for all three vehicles with one input vector. If any corner, vertex or end run exceeds
  the predicted linear corner, the interval is widened to it and the exceedance is reported.
- **Numerical uncertainty added to both sides of the interval:**
  - **03:** from the mesh study of TV1: the Richardson estimate W_inf = 91.281 um (order 1.05, three finest levels), N = 12 is 1.475 um high. Applied to every vehicle and trend as
    u_num = f |W12 - W24|, with f = (W12 - W_inf)/(W12 - W24) of TV1 (= 1.82) and W24 the stored N = 24 value of the vehicle (`results/03/forward-n24-baseline.json`; TV1 from the mesh study);
    for a trend, |(W12,a - W12,b) - (W24,a - W24,b)| the same way. The vehicles' N12/N24 ratios (1.0088 / 1.0102 / 1.0128) differ by 0.4 %, so this is an extrapolation of TV1's factor.
  - **04:** u_num = 4.5e-5 |q|, the largest relative change of any of the 15 values between h = 50 and h = 12.5 mm in 04's mesh study (round-off level; the solves carry a floor of about 2e-5 to 5e-5, Sec. 4.1
    of 04). All propagation runs of 04 are at h = 50 mm (about 1 GB per run, 10 to 20 s); the nominal values at h = 25 and 12.5 mm differ by at most this amount.
- **Parameter vectors and the wrappers.** 03's literals (Si and Cu modulus and CTE, the 145 C, 175 C and 25 C temperatures, the solder-mask modulus scale) and the copper fill of the three
  metal layers are read from a longer parameter vector by copies of two warp kernels (`scripts/uq14_cheng.py`); 04's room temperature likewise (`scripts/uq14_hu.py`). Geometry is patched
  into the modules' constants before the mesh is built; wherever an input is at its nominal value the original literal is kept, so the nominal runs are the runs of 03 and 04 (Sec. 9). 03 and 04
  files are imported, never edited.

## 7. Memory and run rules (brief, verbatim in substance)

The memory guard (36 GB, pattern `(scripts/(uq14|cheng|hu)_|warp-fem/\.venv/bin/python)`) is running from the main session until 23:41; none is started here. All runs start as
`.venv/bin/python scripts/uq14_...` from `warp-fem` with `VIRTUAL_ENV` unset. Per-solve budget 8 GB. Measured peaks (`/usr/bin/time -l`, ladder): 03 forward 3.21 GB, forward + adjoint for three vehicles
3.80 GB; 04 forward h = 25 mm 2.87 GB, adjoint h = 50 mm 2.28 GB, adjoint h = 35.4 mm 4.18 GB. Estimates for the propagation: 03 4.5 GB per worker, 04 2.5 GB per worker, three workers of four threads
(13.5 GB and 7.5 GB, both within 24 GB; every run far below 8 GB; no run is estimated above the budget, so none needs to run alone). `memory_pressure | tail -1` must show >= 45 % free before each start (polled
every 30 s). If a measured peak exceeds its estimate by more than 30 % the estimates are raised before the next start. A guard kill is a failed run: it is logged and the load reduced. After a crash or reboot nothing
is relaunched; what was running is reported. Log: `results/14/run.log`, one line per event (`HH:MM:SS start <id> free=<n>% :: <args>`, `HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>`); results are appended to
`results/14/runs/*.jsonl` after every run. Blender only when none of the solves runs (none is planned). If a permission check refuses a start the runs continue serially and the main session is told.

**Run plan (phase 2, `scripts/uq14_phase2.sh`, after the main session's "go"):** 03: 74 range-end jobs (198 vehicle runs), 32 random vertices (96 runs), 10 corner jobs (14 runs); 04: nominal, 5 adjoint jobs, 77 range-end
jobs, 30 corner jobs. About 310 03 runs of 16 to 25 s and 113 04 jobs of 10 to 20 s on three workers: an estimated 50 to 60 minutes.

## 8. Verdict rules, k*, U_m*

For each quantity, with U_m = 0 (reading uncertainty only; measured interval as in Sec. 5):

- **inconsistent** if the model and measured intervals do not overlap at the protocol ranges (k = 1, widened) and still do not with every R3 and R4 half-width doubled (k = 2, clipped at the physical bounds of the table);
- **consistent** if they overlap at k = 1 and still do with every R3 and R4 half-width halved (k = 0.5);
- otherwise **not decidable under the protocol**.

**k\*** is the smallest factor on all R3/R4 half-widths at which the intervals overlap (0 if they overlap with the R2 parts alone, found by bisection on k in [0, 1000], "inf" if they do not overlap even at the physical
bounds). **U_m\*** is the smallest half-width U_m that must be added to the measured interval for the two intervals to overlap at k = 1, i.e. the gap between them (0 if they overlap); the campaign-wide common value is the
maximum over the quantities. Both are reported for every quantity, and for 03 under both readings A and B. The five largest contributions per quantity (the widest corner contribution of each input) are tabulated.

## 9. Verification ladder (check runs, declared not blind; `results/14/ladder/`)

| step | check | n | worst relative difference | tolerance | result |
|---|---|---|---|---|---|
| 03-ad | 03: TV1 to TV3 at the nominal inputs through the wrapper, N = 12 aligned: W and the seven stored adjoint gradients per vehicle | 27 | 4.76e-07 | 1e-06 | pass |
| 03-fd | 03: finite-difference slopes of TV1 against the stored adjoint (EMC modulus) and the wrapper's own adjoint (E_si, solder-mask modulus, rho_cu) | 5 | 4.07e-04 | 0.0001, 0.002 | pass |
| 04-fwd | 04: all 15 step values (L, S, D, steps 1 to 5) at h = 25 mm against `results/04/runs/P-h25.json`, and the printed step-5 values | 18 | 1.91e-07 | 1e-06 | pass |
| 04-ad | 04: step-5 adjoint at h = 50 mm against the stored h = 25 mm gradients (dielectric CTE and glass modulus, L, S, D, plus five more inputs) | 21 | 2.70e-04 | 0.0001, 0.001 | pass |
| 04-ad35 | 04: the same at h = 35.36 mm (evidence) | 21 | 1.36e-04 | 0.0001, 0.001 | pass |
| 04-fd | 04: finite difference of the dielectric CTE (h = 25 mm, relative step 1e-2) against the stored adjoint | 3 | 5.43e-10 | 1e-06 | pass |

- 03 gradients reproduce the stored adjoint gradients exactly (relative difference 0 at the printed precision of the comparison, tolerance 1e-6); W matches the printed 92.7561 / 78.9873 / 66.9904 um within the rounding of the print (4.8e-7).
  The three finite-difference checks of the new inputs (Si modulus, solder-mask modulus scale, rho_cu) agree with the wrapper's adjoint to 2e-6, 9e-6 and 4e-4 (one-sided step).
- 04's two gradients (dielectric CTE, glass modulus) are checked at h = 50 mm, not h = 25 mm: the adjoint at h = 25 mm needs 9.48 GB (04 report, Sec. 8), above the 8 GB per-solve budget; 04's own mesh
  study (Sec. 4.2) bounds the difference at 4.5e-5 for values; observed worst for the two gradients 9.7e-5.
- **Disclosed first run** (`results/14/ladder/run1/`): the first 04 forward check through the wrapper differed from the stored values by up to 1.04e-6 (tolerance 1e-6, two values failed) because the wrapper recomputed the
  geometry (um x 1e-3, 300 - 30.9) and 04's fp64 solves react to last-digit changes of the geometry at the 1e-6 level. The wrapper was changed to keep the original literals wherever an input is nominal; the repeat passes
  (worst 1.9e-7). The first 04 adjoint check at h = 50 mm then also gave 1.12e-4 for dS/dglass_E against the tolerance 1e-4. A looser tolerance (5e-4) for that input was written into the script after seeing this, and was removed again once the
  same wrapper change gave 9.7e-5; the final runs use the tolerances in the script's docstring (1e-4 for the two gradients of the brief, 1e-3 for the other inputs shown). The optional check 04-ad35 was first run with 1e-4 for every gradient
  instead of 1e-3 for the less sensitive inputs (dS/dcov 1.36e-4, dD/dcov 1.18e-4 failed that stricter test); it was re-run with the intended tolerances (worst 1.4e-4, pass).
- **Harness smoke tests** (`results/14/ladder/smoke/`, ids `smoke*`): the worker and the pool were run on four jobs of coarse meshes (03 N = 4, 04 h = 100 mm) to test the job files, the logging and the memory poll. They carry no information on the
  intervals. The analysis scripts were tested on synthetic data (an analytic stand-in model for 03 and 04, in a scratch directory, not in `results/`); the corner, random-vertex, widening, verdict, k* and U_m* code ran end to end.
- These solves carry a round-off floor of 1e-6 to 5e-5 in 04, so slopes of inputs whose effect is below that floor are noise-limited; their contribution is at most the floor and is included in u_num.

## 10. Amendments

Any change after the hash is written as an amendment file `results/14-protocol-A1.md` (numbered), with its reason and its own hash; the verdict stays under this hashed text and the amendment is reported next to it.

## References

[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.

[2] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.

[3] NASA, "Standard for Models and Simulations," NASA-STD-7009B, Office of the NASA Chief Engineer, Washington, DC, USA, Mar. 5, 2024.

[4] M. A. Hopcroft, W. D. Nix, and T. W. Kenny, "What is the Young's modulus of silicon?," *J. Microelectromech. Syst.*, vol. 19, no. 2, pp. 229-238, Apr. 2010, doi: 10.1109/JMEMS.2009.2039697.
