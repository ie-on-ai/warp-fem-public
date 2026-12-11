# 14: Input and referent uncertainty for 03 (Cheng FCCSP) and 04 (Hu panel)

Date 2026-11-30. Apple M5 Max, CPU. Public papers only: Cheng et al. [1], Hu et al. [2] (CC BY 4.0). No company data. Protocol `results/14-protocol.md` (SHA-256 `e720f3c4…0ef84`, `results/14/protocol.sha256`), amendment A1 `results/14-protocol-A1.md` (`results/14/protocol-A1.sha256`). The protocol was not blind (Sec. 2 there).

The 03 N=24 and N=32 values come from 03's first run, which was not re-run on 2026-12-11 (above the 30 GB limit).

## Answer

- **03: at the protocol's ranges, input uncertainty is not excluded as an explanation.** Every verdict is "consistent": the measured warpage of TV1 to TV3 lies inside the model interval, with k* of only 0.04 to 0.08. The ranges that carry the overlap are largely assumed, not sourced: the largest single contribution is the generic +-30 % on copper's CTE (+-107 um on W), a range no source here supports. Several inputs each reach the measured values alone at a range end (emc_cte +30 %, cte_cu -30 %, phi at 0), and actual runs reach them: the W runs go down to -188 um, dW_EMC to 4.10 um and dW_die to -15.4 um. Under the literal reading of the stated measured range (A) the trend test is uninformative (the measured trend interval [-7.1, 23.1] um admits any model trend). Under the means only (B) the trends are also consistent (k* 0.40 for dW_EMC, 0.26 for dW_die), with the model trends 13.8 and 12.0 um against 8.2 and 3.2 um measured. The model-form diagnosis is therefore not established by the misses alone.
- **04, hashed text: all 15 values "consistent"** (k* 0.19 to 0.50). **04, corrected source (A1): step 1 consistent (k* 0.19 to 0.24); steps 2 to 5 "not decidable under the protocol"** (k* 0.59 to 0.66; overlap at k = 1 and at k = 2, none at k = 0.5). Nothing is "inconsistent" by the rule. **But for steps 3 to 5 the A1 overlap exists only in the independent-corner linear sum:** the forward runs at the predicted minimum corners (and every other A1 run) stay above the measured magnitude, at k = 1: s3 L/S/D 195 / 267 / 473 um (measured 39.8 / 28.3 / 30.4), s4 436 / 596 / 1046 (213.9 / 98.1 / 161.7), s5 687 / 938 / 1641 (434.2 / 251.3 / 459.8), i.e. 1.6x to 16x above (3.6x for s5 D, 16x for s3 D). Steps 1 and 2 do reach the measured values in the corner runs (the signed values pass through 0). Under the hashed text every quantity is reached (s5 D down to -164.7 um). The intervals of steps 2 to 5 are the linear small-deflection model's (w/h 2.5 to 11), not predictions, and the overlap is built from generic +-30 % ranges on many inputs (Sec. 6). The 04 diagnosis (the gap is not an input error) came from hand calculations, not from this test; at generous widths this test does not exclude input uncertainty, and for a regime where the model is invalid it cannot confirm it either.
- U_m\* is 0 for every quantity of both campaigns (the intervals already overlap), so no extra measurement uncertainty is needed.
- **Disclosed defect and amendment A2 (Sec. 4):** the first A1 end runs used 68.03 C instead of 168.5 C; they were rerun under A2 and the A1 analysis redone. The numbers here are the corrected ones.

## 1. What was run

Phase 2 started 18:22 and ended 19:00 KST (`results/14/run.log`; 261 job records at the end of phase 2 and 293 with the A2 reruns, all rc = 0, the three rc = 1 lines are the first ladder runs, Sec. 3). 03: 74 range-end jobs (198 vehicle runs), 32 random vertices (96 runs), 10 corner jobs (14 runs). 04 (h = 50 mm): nominal, 5 step adjoints, 77 range-end jobs, 30 corner jobs, and for A1 30 corner jobs; after amendment A2, 2 end jobs at 168.5 C and 30 A1 corner jobs again (23:45 to 23:50 KST, 0.8 GB each). Three workers of four threads. Peak resident size of any propagation worker 3.86 GB (03; estimate 4.5 GB), 04 at most 0.8 GB per forward job and 2.3 GB for an adjoint job (estimate 2.5 GB); no run near the 8 GB budget, no guard kill, no wait for memory. Sum of job wall times 1.9 h.

## 2. Inventory

38 inputs for 03 (31 R4, 6 R2+R4, 1 R3) and 40 for 04 (39 R4, 1 R2), every one with nominal, range, rule, class and reason in the protocol Sec. 4.3 (copy: `results/14/inventory.md`). All are epistemic. 37 of the 38 inputs of 03 and 39 of 40 of 04 are flagged "assumed"; the sourced ones are the Si modulus (R3, Hopcroft et al. [4], up to 45 % by orientation), the six figure-read curve scales (R2 part 0.7 to 1.5 %, from a pixel second reading, plus the R4 part) and the gap in Hu Fig. 5 (R2, +-0.37 mm). The R2 results are in protocol Sec. 4.2. The Hu measured values were re-read from the figure labels and agree.

**Generic widths.** The R4 ranges that carry most of the intervals are the +-30 % of 03's hashed bound applied to every printed or read value without an uncertainty (curve scales, Cu and Si constants, Poisson ratios, 04's Table 3 values, A1's T_diel/T_rel). Sourced non-generic ranges: T_bond [200, 260] C and T_emc [150, 175] C, T_sub +-26.9 K (from the paper's 67 +- 15 um initial warpage), phi [0, 0.30], 04's dielectric CTE [40, 84.5] ppm/K and glass modulus 70 to 84 GPa. Geometry has only rounding floors.

## 3. Verification

Details and the first-run disclosures are in the protocol Sec. 9 and `results/14/ladder/`. All steps pass: 03 W and 21 gradients (<= 1e-6), 04 15 values (1.9e-7), finite-difference slopes (03 <= 4e-4, 04 5e-10), 04 gradients at h = 50 and 35.4 mm against the stored h = 25 mm (worst 9.7e-5 for the two gradients of the brief). **Disclosed as written:** the first 04 forward check failed by 1.04e-6 (geometry recomputed instead of kept; fixed by keeping the original literals), the first h = 50 mm adjoint gave 1.12e-4 for dS/dglass_E, a looser 5e-4 tolerance was then written into the script and removed again when the fix gave 9.7e-5, and the optional h = 35.4 mm check was first run with a stricter tolerance than intended and re-run with the intended one.

**Linearity** (protocol Sec. 6: asymmetry of the two one-sided slopes, from the range-end runs). Many inputs exceed 10 % in both campaigns (03: phi, T_sub, E_si, nu_sm, E_cu, emc_E, nu_cu, sm_E for TV1; 04: the thicknesses and Fig. 5 edges at steps 1 and 5, where the effect is at the round-off floor, plus the multiplicative dielectric terms). Full lists per quantity are in the last table of Sec. 5 and 6. For 03 the linear corner is therefore approximate, and the runs show it: the linear corner [-287, +491] um (TV1) is exceeded on the upper side by 55 um by the vertex runs (widened), while the lower side is not reached (lowest run -188 um). The one-sided corner is the wider. Because the quantities are products of effects (dielectric force = E x CTE mismatch x temperature), the independent-corner sum overshoots on the low side; the vertex and corner runs show the real extremes (Sec. 5). Under the hashed text the corner runs of 04 reach signed step-5 D from -165 to +32,523 um, so the response over that box is continuous through zero and contains the measured 460 um. Under A1 they do not: the A2 corner runs give step-5 D from 1,641 to 32,530 um (all steps 3 to 5 stay above the measured values, Sec. 6.3); the A1 overlap at steps 3 to 5 exists only in the linear corner sum, which overshoots on the low side for products of effects.

## 4. Amendment A1, the defect and amendment A2

A1 (main session review): the lower end 68.03 C of T_diel and T_rel (Hu Table 4) is the equivalent temperature of the RM mixture (Eq. 24, a weighted mean of 230 C and 25 C), which model P already carries as a separate Cu part; it is not a lower end for the dielectric. A1 uses +-30 % of 205 K: [168.5, 230] C.

**Defect.** `uq14_phase2.sh` called the A1 end-job planner without `UQ14_VARIANT=A1`, so the two A1 end runs `04-A1-T_diel-lo` and `04-A1-T_rel-lo` ran at 68.03 C. Evidence: the step-5 D contribution of T_diel was -10,174 um in both `uq-04.json` and the first `uq-04-A1.json`; the 68.03 C runs also entered the A1 observed set. **A2** (`results/14-protocol-A2.md`, hash `results/14/protocol-A2.sha256`, an implementation fix, no rule change) fixed the planner (it now asserts the variable), gave the A1 end runs new ids `04-A2-*` and made the A1 analysis read them. The two runs were repeated at 168.5 C (`results/14/jobs/04-A2-ends.jsonl`); the 68.03 C records (`runs/04-A1-*`) are kept and not used.

**Checks after A2.** (a) T_diel contribution to step-5 D under A1 is now -3,863 um (linear and one-sided corner agree), and the T_rel lower-end run changes step-5 D by only +0.04 um; the lower ends follow 168.5 C. (b) The A1 corner jobs were recomputed from the corrected slopes: **all 30 predicted corner vectors are identical to the first set** (the corners use the adjoint slope, which the end runs do not enter); the 30 corner runs were nevertheless repeated under new ids `04-A2-corner-*`. (c) End-run check for every input (`results/14/ends-check.txt`): the x of all 74 end jobs of 03 and all 77 hashed-text end jobs of 04 equals the protocol's k = 1 interval end, and the set of jobs equals the set of ends that differ from the nominal (03 `T_emc` hi and `rho_cu` hi, and 04's one-sided temperatures, are correctly absent); the two A2 jobs equal A1's lower end 168.5 C. The hashed-text results are unaffected.

## 5. Propagation, 03

Interval at k = 1: union of the linear and the one-sided corner, widened to every end, vertex and corner run, plus u_num (Richardson factor f = 1.82 of TV1, u_num = 1.48 / 1.46 / 1.55 um for TV1 to TV3 and 0.016 / 0.087 um for the two trends; mesh is not the issue).
**Measured reading A**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| W_TV1 | 92.756 | [-356.1, 572.7] | [-134.7, 336] | [-722, 963.6] | [41.95, 58.05] | consistent | 0.0648 | 0 |
| W_TV2 | 78.987 | [-362, 555] | [-144.5, 320.2] | [-720.2, 942.1] | [34.95, 49.05] | consistent | 0.0551 | 0 |
| W_TV3 | 66.99 | [-392.8, 571.4] | [-166.1, 322.6] | [-762.8, 979.6] | [33.95, 42.05] | consistent | 0.0411 | 0 |
| dW_EMC | 13.769 | [0.06637, 24.76] | [6.868, 19.06] | [-13.41, 34.55] | [-7.1, 23.1] | consistent | 0 | 0 |
| dW_die | 11.997 | [-20.24, 34.58] | [-4.324, 23.45] | [-45.02, 50.06] | [-7.1, 15.1] | consistent | 0 | 0 |

**Measured reading B**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| W_TV1 | 92.756 | [-356.1, 572.7] | [-134.7, 336] | [-722, 963.6] | [49.35, 49.45] | consistent | 0.0842 | 0 |
| W_TV2 | 78.987 | [-362, 555] | [-144.5, 320.2] | [-720.2, 942.1] | [41.15, 41.25] | consistent | 0.073 | 0 |
| W_TV3 | 66.99 | [-392.8, 571.4] | [-166.1, 322.6] | [-762.8, 979.6] | [37.95, 38.05] | consistent | 0.05 | 0 |
| dW_EMC | 13.769 | [0.06637, 24.76] | [6.868, 19.06] | [-13.41, 34.55] | [8.1, 8.3] | consistent | 0.395 | 0 |
| dW_die | 11.997 | [-20.24, 34.58] | [-4.324, 23.45] | [-45.02, 50.06] | [3.1, 3.3] | consistent | 0.261 | 0 |


**Reading A** (verdict, stated range, literal R1): the trends are uninformative as measured intervals ([-7.1, 23.1] and [-7.1, 15.1] um include every value the model can give). **Reading B** (means +-0.05 um): dW_EMC and dW_die are consistent with k* 0.40 and 0.26. At the protocol ranges, the *nominal* trends (13.8, 12.0) are 5.6 and 8.8 um above the measured; the intervals cover them through the inputs below.

**Five widest contributions per quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| W_TV1 | `cte_cu` -107 / +107 | `emc_cte` -89 / +89 | `T_bond` -30 / +76.4 | `T_emc` -9.62 / +75.9 | `phi` -76.9 / +3.53 |
| W_TV2 | `cte_cu` -103 / +103 | `emc_cte` -89.6 / +89.6 | `T_bond` -30 / +76.3 | `T_emc` -7.49 / +78.6 | `phi` -76.8 / +3.51 |
| W_TV3 | `cte_cu` -106 / +106 | `emc_cte` -97 / +97 | `T_bond` -32.8 / +83.4 | `T_emc` -4.16 / +88.5 | `phi` -83.6 / +3.33 |
| dW_EMC | `cte_cu` -3.57 / +3.57 | `T_emc` -2.67 / +0 | `cte_si` -0.881 / +0.881 | `E_si` -0.783 / +0.567 | `emc_cte` -0.659 / +0.659 |
| dW_die | `emc_cte` -7.31 / +7.31 | `T_emc` -9.98 / +0 | `T_bond` -7.03 / +2.78 | `phi` -0.176 / +6.74 | `cte_cu` -2.58 / +2.58 |


**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| W_TV1 | [-287.5, 490.8] | [-354.6, 571.2] | [-188.3, 546.1] (102) | 0 / 55.3 | phi, T_sub, E_si, nu_sm, E_cu, emc_E, nu_cu, sm_E |
| W_TV2 | [-292, 469.8] | [-360.6, 553.5] | [-198.7, 527.8] (104) | 0 / 58 | phi, T_sub, E_si, nu_sm, E_cu, emc_E, nu_cu, sm_E |
| W_TV3 | [-313.4, 474.8] | [-391.3, 569.9] | [-223.9, 542.2] (102) | 0 / 67.4 | phi, T_sub, E_si, emc_E, nu_sm, E_cu, nu_cu, sm_E |
| dW_EMC | [1.226, 24.24] | [0.08193, 23.7] | [4.097, 24.74] (96) | 0 / 0.506 | emc_E, phi, E_si, T_sub, E_cu, nu_cu, nu_sm, nu_emc |
| dW_die | [-12.3, 28.69] | [-20.16, 34.5] | [-15.37, 28.37] (96) | 3.06 / 0 | T_sub, emc_E, phi, E_si, nu_emc, nu_si, sub1, nu_sm |

**Which inputs create the overlap, and on what rule.**
- **W TV1 to TV3** (needs -43, -37 and -29 um from the nominal): `cte_cu` -107 um (generic +-30 % R4), `emc_cte` -89 (R2+R4; 03's own hashed +-30 %), `T_bond` -30 (R4, source text: lower end 200 C), `T_emc` (R4, source text; the lower end moves W up, +76), `phi` -77 (R4, physical bounds 0 to 0.30). Single ends that alone reach the measured range: emc_cte +30 % (W TV1 3.8 um), cte_cu -30 % (-14.1), phi = 0 (15.8). All are generic or physical-bound ranges; none is a stated measurement uncertainty. k* of 0.04 to 0.08 shows that the sum of the 38 corners, each only a few percent wide, suffices; it says the corner sum is very generous, not that any one value is wrong.
- **dW_EMC (B)**: `cte_cu` +-3.6 (generic), `T_emc` -2.7 (sourced), `cte_si` +-0.9 (generic), `E_si` -0.8/+0.6 (R3), `emc_cte` +-0.7 (R2+R4); run extremes [4.1, 24.7] contain 8.2.
- **dW_die (B)**: `emc_cte` +-7.3 (R2+R4), `T_emc` -10.0 (sourced), `T_bond` -7.0/+2.8 (sourced), `phi` +6.7 (physical bound), `cte_cu` +-2.6 (generic); run extremes [-15.4, 28.4] contain 3.2.

## 6. Propagation, 04

Each run is a forward solve at h = 50 mm; u_num = 4.5e-5 |q|. Magnitude intervals; the model's signed interval contains 0 for all steps at k = 1 (the corner runs reach negative values), so the lower end is 0 there.

### 6.1 Hashed text (verdict)
**Measured reading A**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| s1L | -91.072 | [0, 526.4] | [0, 224.1] | [0, 623.2] | [30.85, 30.95] | consistent | 0.2 | 0 |
| s1S | -123.96 | [0, 716.5] | [0, 305] | [0, 848.3] | [47.75, 47.85] | consistent | 0.186 | 0 |
| s1D | -215.03 | [0, 1243] | [0, 529.2] | [0, 1472] | [45.4, 45.41] | consistent | 0.24 | 0 |
| s2L | 1206.9 | [0, 3240] | [0, 1988] | [0, 4330] | [26.15, 26.25] | consistent | 0.448 | 0 |
| s2S | 1642.7 | [0, 4410] | [0, 2705] | [0, 5893] | [30.85, 30.95] | consistent | 0.449 | 0 |
| s2D | 2849.6 | [0, 7649] | [0, 4693] | [0, 1.022e+04] | [41.82, 41.84] | consistent | 0.451 | 0 |
| s3L | 2790.1 | [0, 7359] | [0, 4412] | [0, 9278] | [39.75, 39.85] | consistent | 0.485 | 0 |
| s3S | 3803.5 | [0, 1.003e+04] | [0, 6013] | [0, 1.264e+04] | [28.25, 28.35] | consistent | 0.488 | 0 |
| s3D | 6630.8 | [0, 1.745e+04] | [0, 1.047e+04] | [0, 2.2e+04] | [30.36, 30.36] | consistent | 0.49 | 0 |
| s4L | 4041.4 | [0, 1.051e+04] | [24.89, 6307] | [0, 1.31e+04] | [213.8, 214] | consistent | 0.476 | 0 |
| s4S | 5508.4 | [0, 1.431e+04] | [35.88, 8594] | [0, 1.785e+04] | [98.05, 98.15] | consistent | 0.494 | 0 |
| s4D | 9597.8 | [0, 2.49e+04] | [74.07, 1.496e+04] | [0, 3.106e+04] | [161.7, 161.7] | consistent | 0.495 | 0 |
| s5L | 5335.5 | [0, 1.373e+04] | [104.7, 8260] | [0, 1.703e+04] | [434.1, 434.2] | consistent | 0.468 | 0 |
| s5S | 7270.8 | [0, 1.871e+04] | [144.9, 1.126e+04] | [0, 2.321e+04] | [251.2, 251.4] | consistent | 0.493 | 0 |
| s5D | 12662 | [0, 3.252e+04] | [265.5, 1.959e+04] | [0, 4.036e+04] | [459.7, 459.8] | consistent | 0.492 | 0 |


### 6.2 Widest contributions and runs against the linear corner (hashed text)
**Five widest contributions per quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| s1L | `glass_cte` -119 / +119 | `wal_cte` -88 / +88 | `wal_E` -27.2 / +27.2 | `T_wal` -0 / +35.3 | `nu_wal` -9.47 / +8.66 |
| s1S | `glass_cte` -162 / +162 | `wal_cte` -120 / +120 | `wal_E` -37 / +37 | `T_wal` -0 / +48.1 | `nu_wal` -12.9 / +11.8 |
| s1D | `glass_cte` -281 / +281 | `wal_cte` -208 / +208 | `wal_E` -64.1 / +64.2 | `T_wal` -0 / +83.4 | `nu_wal` -22.4 / +20.4 |
| s2L | `T_diel` -1.03e+03 / +0 | `diel_cte` -530 / +414 | `diel_E` -389 / +389 | `nu_diel` -169 / +191 | `glass_cte` -143 / +143 |
| s2S | `T_diel` -1.4e+03 / +0 | `diel_cte` -722 / +563 | `diel_E` -529 / +529 | `nu_diel` -231 / +260 | `glass_cte` -195 / +195 |
| s2D | `T_diel` -2.42e+03 / +0 | `diel_cte` -1.25e+03 / +976 | `diel_E` -918 / +918 | `nu_diel` -400 / +451 | `glass_cte` -338 / +338 |
| s3L | `T_diel` -2.28e+03 / +0 | `diel_cte` -1.18e+03 / +919 | `diel_E` -862 / +861 | `nu_diel` -375 / +423 | `glass_E` -249 / +273 |
| s3S | `T_diel` -3.1e+03 / +0 | `diel_cte` -1.61e+03 / +1.25e+03 | `diel_E` -1.18e+03 / +1.17e+03 | `nu_diel` -511 / +577 | `glass_E` -340 / +373 |
| s3D | `T_diel` -5.41e+03 / +0 | `diel_cte` -2.8e+03 / +2.18e+03 | `diel_E` -2.05e+03 / +2.05e+03 | `nu_diel` -891 / +1.01e+03 | `glass_E` -592 / +650 |
| s4L | `T_diel` -3.27e+03 / +0 | `diel_cte` -1.69e+03 / +1.32e+03 | `diel_E` -1.24e+03 / +1.23e+03 | `nu_diel` -537 / +606 | `glass_E` -359 / +394 |
| s4S | `T_diel` -4.45e+03 / +0 | `diel_cte` -2.31e+03 / +1.8e+03 | `diel_E` -1.68e+03 / +1.68e+03 | `nu_diel` -732 / +826 | `glass_E` -489 / +537 |
| s4D | `T_diel` -7.75e+03 / +0 | `diel_cte` -4.02e+03 / +3.13e+03 | `diel_E` -2.93e+03 / +2.93e+03 | `nu_diel` -1.28e+03 / +1.44e+03 | `glass_E` -853 / +936 |
| s5L | `T_diel` -4.29e+03 / +0 | `diel_cte` -2.22e+03 / +1.73e+03 | `diel_E` -1.62e+03 / +1.62e+03 | `nu_diel` -704 / +794 | `glass_E` -472 / +518 |
| s5S | `T_diel` -5.84e+03 / +0 | `diel_cte` -3.03e+03 / +2.36e+03 | `diel_E` -2.21e+03 / +2.2e+03 | `nu_diel` -960 / +1.08e+03 | `glass_E` -643 / +706 |
| s5D | `T_diel` -1.02e+04 / +0 | `diel_cte` -5.27e+03 / +4.11e+03 | `diel_E` -3.84e+03 / +3.84e+03 | `nu_diel` -1.67e+03 / +1.88e+03 | `glass_E` -1.12e+03 / +1.23e+03 |

**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| s1L | [-355.6, 208.8] | [-357.2, 207.3] | [-526.4, 54.86] (108) | 171 / 0 | t_rm1, panel_y, d_341p6, d_78p5, d_139p4, d_30p9, t_rm3, d_25p3 |
| s1S | [-484, 284.2] | [-486.1, 282.2] | [-716.5, 74.67] (108) | 233 / 0 | d_170p5, d_341p6, d_78p5, t_rm1, d_139p4, t_rp1, diel_E, t_rp4 |
| s1D | [-839.5, 493] | [-843.3, 489.5] | [-1243, 129.5] (108) | 403 / 0 | t_rp1, diel_E, d_341p6, d_78p5, d_170p5, t_rm1, d_139p4, cov |
| s2L | [-1430, 2737] | [-1400, 2768] | [-288.1, 3240] (108) | 0 / 503 | t_rm3, d_64p7, d_78p5, t_rp2, cu_E, d_25p3, d_341p6, d_139p4 |
| s2S | [-1946, 3725] | [-1906, 3768] | [-392.1, 4409] (108) | 0 / 684 | d_78p5, d_64p7, d_139p4, t_rp4, d_170p5, d_341p6, t_rm3, d_30p9 |
| s2D | [-3376, 6462] | [-3306, 6536] | [-680, 7649] (108) | 0 / 1.19e+03 | d_78p5, d_64p7, d_139p4, d_341p6, t_rm3, d_170p5, d_30p9, t_rp4 |
| s3L | [-2884, 5964] | [-2818, 6034] | [-207.1, 7359] (108) | 0 / 1.4e+03 | t_rp3, t_rm3, d_78p5, d_30p9, d_139p4, t_rm2, d_341p6, t_rp4 |
| s3S | [-3929, 8127] | [-3838, 8223] | [-281.3, 1.003e+04] (108) | 0 / 1.9e+03 | d_78p5, t_rm2, t_rp3, d_64p7, d_25p3, d_139p4, d_30p9, gap |
| s3D | [-6830, 1.415e+04] | [-6673, 1.432e+04] | [-485.5, 1.744e+04] (108) | 0 / 3.29e+03 | t_rm2, t_rp3, d_78p5, d_64p7, d_25p3, t_rm3, d_139p4, d_341p6 |
| s4L | [-3991, 8472] | [-3898, 8572] | [-140.9, 1.051e+04] (108) | 0 / 2.03e+03 | d_78p5, d_139p4, d_341p6, d_30p9, t_rm3, d_64p7, d_25p3, t_rel |
| s4S | [-5436, 1.154e+04] | [-5308, 1.168e+04] | [-191.2, 1.431e+04] (108) | 0 / 2.77e+03 | d_64p7, gap, panel_x, t_rm3, d_25p3, d_139p4, d_30p9, d_170p5 |
| s4D | [-9449, 2.009e+04] | [-9226, 2.033e+04] | [-328.2, 2.489e+04] (108) | 0 / 4.8e+03 | d_64p7, d_78p5, d_25p3, t_rm3, d_139p4, gap, d_341p6, d_30p9 |
| s5L | [-5126, 1.106e+04] | [-5004, 1.118e+04] | [-71.97, 1.373e+04] (108) | 0 / 2.68e+03 | d_78p5, d_139p4, d_341p6, d_30p9, gap, d_64p7, t_rel, d_170p5 |
| s5S | [-6980, 1.506e+04] | [-6814, 1.524e+04] | [-97.3, 1.871e+04] (108) | 0 / 3.64e+03 | gap, panel_x, d_139p4, d_64p7, d_25p3, d_30p9, d_170p5, d_78p5 |
| s5D | [-1.213e+04, 2.62e+04] | [-1.184e+04, 2.651e+04] | [-164.7, 3.252e+04] (108) | 0 / 6.32e+03 | d_64p7, d_78p5, d_139p4, d_25p3, gap, d_30p9, d_341p6, d_170p5 |

### 6.3 A1, corrected source (after A2)

Full tables: `results/14/tables-04-A1.md`, `results/14/uq-04-A1.json`. A1 verdicts:

**Measured reading A**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| s1L | -91.072 | [0, 526.4] | [0, 224.1] | [0, 623.2] | [30.85, 30.95] | consistent | 0.201 | 0 |
| s1S | -123.96 | [0, 716.5] | [0, 305] | [0, 848.3] | [47.75, 47.85] | consistent | 0.186 | 0 |
| s1D | -215.03 | [0, 1243] | [0, 529.2] | [0, 1472] | [45.4, 45.41] | consistent | 0.24 | 0 |
| s2L | 1206.9 | [0, 3243] | [206.5, 1988] | [0, 4330] | [26.15, 26.25] | not decidable under the protocol | 0.59 | 0 |
| s2S | 1642.7 | [0, 4413] | [281.1, 2705] | [0, 5893] | [30.85, 30.95] | not decidable under the protocol | 0.592 | 0 |
| s2D | 2849.6 | [0, 7656] | [487.6, 4693] | [0, 1.022e+04] | [41.82, 41.84] | not decidable under the protocol | 0.594 | 0 |
| s3L | 2790.1 | [0, 7362] | [658.9, 4412] | [0, 9278] | [39.75, 39.85] | not decidable under the protocol | 0.645 | 0 |
| s3S | 3803.5 | [0, 1.003e+04] | [899.7, 6013] | [0, 1.264e+04] | [28.25, 28.35] | not decidable under the protocol | 0.65 | 0 |
| s3D | 6630.8 | [0, 1.745e+04] | [1578, 1.047e+04] | [0, 2.2e+04] | [30.36, 30.36] | not decidable under the protocol | 0.653 | 0 |
| s4L | 4041.4 | [0, 1.051e+04] | [1038, 6307] | [0, 1.31e+04] | [213.8, 214] | not decidable under the protocol | 0.637 | 0 |
| s4S | 5508.4 | [0, 1.432e+04] | [1416, 8594] | [0, 1.785e+04] | [98.05, 98.15] | not decidable under the protocol | 0.661 | 0 |
| s4D | 9597.8 | [0, 2.49e+04] | [2479, 1.496e+04] | [0, 3.106e+04] | [161.7, 161.7] | not decidable under the protocol | 0.663 | 0 |
| s5L | 5335.5 | [0, 1.374e+04] | [1434, 8260] | [0, 1.703e+04] | [434.1, 434.2] | not decidable under the protocol | 0.628 | 0 |
| s5S | 7270.8 | [0, 1.871e+04] | [1957, 1.126e+04] | [0, 2.321e+04] | [251.2, 251.4] | not decidable under the protocol | 0.66 | 0 |
| s5D | 12662 | [0, 3.253e+04] | [3421, 1.959e+04] | [0, 4.036e+04] | [459.7, 459.8] | not decidable under the protocol | 0.66 | 0 |


**Five widest contributions per quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| s1L | `glass_cte` -119 / +119 | `wal_cte` -88 / +88 | `wal_E` -27.2 / +27.2 | `T_wal` -0 / +35.3 | `nu_wal` -9.47 / +8.66 |
| s1S | `glass_cte` -162 / +162 | `wal_cte` -120 / +120 | `wal_E` -37 / +37 | `T_wal` -0 / +48.1 | `nu_wal` -12.9 / +11.8 |
| s1D | `glass_cte` -281 / +281 | `wal_cte` -208 / +208 | `wal_E` -64.1 / +64.2 | `T_wal` -0 / +83.4 | `nu_wal` -22.4 / +20.4 |
| s2L | `diel_cte` -530 / +414 | `diel_E` -389 / +389 | `T_diel` -389 / +0 | `nu_diel` -169 / +191 | `glass_cte` -143 / +143 |
| s2S | `diel_cte` -722 / +563 | `diel_E` -529 / +529 | `T_diel` -530 / +0 | `nu_diel` -231 / +260 | `glass_cte` -195 / +195 |
| s2D | `diel_cte` -1.25e+03 / +976 | `diel_E` -918 / +918 | `T_diel` -919 / +0 | `nu_diel` -400 / +451 | `glass_cte` -338 / +338 |
| s3L | `diel_cte` -1.18e+03 / +919 | `diel_E` -862 / +861 | `T_diel` -864 / +0 | `nu_diel` -375 / +423 | `glass_E` -249 / +273 |
| s3S | `diel_cte` -1.61e+03 / +1.25e+03 | `diel_E` -1.18e+03 / +1.17e+03 | `T_diel` -1.18e+03 / +0 | `nu_diel` -511 / +577 | `glass_E` -340 / +373 |
| s3D | `diel_cte` -2.8e+03 / +2.18e+03 | `diel_E` -2.05e+03 / +2.05e+03 | `T_diel` -2.05e+03 / +0 | `nu_diel` -891 / +1.01e+03 | `glass_E` -592 / +650 |
| s4L | `diel_cte` -1.69e+03 / +1.32e+03 | `diel_E` -1.24e+03 / +1.23e+03 | `T_diel` -1.24e+03 / +0 | `nu_diel` -537 / +606 | `glass_E` -359 / +394 |
| s4S | `diel_cte` -2.31e+03 / +1.8e+03 | `diel_E` -1.68e+03 / +1.68e+03 | `T_diel` -1.69e+03 / +0 | `nu_diel` -732 / +826 | `glass_E` -489 / +537 |
| s4D | `diel_cte` -4.02e+03 / +3.13e+03 | `diel_E` -2.93e+03 / +2.93e+03 | `T_diel` -2.94e+03 / +0 | `nu_diel` -1.28e+03 / +1.44e+03 | `glass_E` -853 / +936 |
| s5L | `diel_cte` -2.22e+03 / +1.73e+03 | `diel_E` -1.62e+03 / +1.62e+03 | `T_diel` -1.63e+03 / +0 | `nu_diel` -704 / +794 | `glass_E` -472 / +518 |
| s5S | `diel_cte` -3.03e+03 / +2.36e+03 | `diel_E` -2.21e+03 / +2.2e+03 | `T_diel` -2.22e+03 / +0 | `nu_diel` -960 / +1.08e+03 | `glass_E` -643 / +706 |
| s5D | `diel_cte` -5.27e+03 / +4.11e+03 | `diel_E` -3.84e+03 / +3.84e+03 | `T_diel` -3.86e+03 / +0 | `nu_diel` -1.67e+03 / +1.88e+03 | `glass_E` -1.12e+03 / +1.23e+03 |


**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| s1L | [-355.6, 208.8] | [-357.2, 207.3] | [-526.4, 57.68] (108) | 171 / 0 | t_rm1, panel_y, d_341p6, d_78p5, d_139p4, d_30p9, t_rm3, d_25p3 |
| s1S | [-484, 284.1] | [-486.1, 282.2] | [-716.5, 78.5] (108) | 233 / 0 | d_170p5, d_341p6, d_78p5, t_rm1, d_139p4, t_rp1, diel_E, t_rp4 |
| s1D | [-839.5, 492.9] | [-843.3, 489.5] | [-1243, 136.2] (108) | 403 / 0 | t_rp1, diel_E, d_341p6, d_78p5, d_170p5, t_rm1, d_139p4, cov |
| s2L | [-793.8, 2737] | [-764.3, 2768] | [-99.55, 3242] (108) | 0 / 506 | t_rm3, d_64p7, d_78p5, t_rp2, cu_E, d_25p3, d_341p6, d_139p4 |
| s2S | [-1080, 3725] | [-1040, 3768] | [-135.5, 4413] (108) | 0 / 688 | d_78p5, d_64p7, d_139p4, t_rp4, d_170p5, d_341p6, t_rm3, d_30p9 |
| s2D | [-1874, 6462] | [-1804, 6536] | [-235, 7656] (108) | 0 / 1.19e+03 | d_78p5, d_64p7, d_139p4, d_341p6, t_rm3, d_170p5, d_30p9, t_rp4 |
| s3L | [-1472, 5964] | [-1406, 6034] | [195.3, 7362] (108) | 0 / 1.4e+03 | t_rp3, t_rm3, d_78p5, d_30p9, d_139p4, t_rm2, d_341p6, t_rp4 |
| s3S | [-2004, 8127] | [-1914, 8223] | [267.4, 1.003e+04] (108) | 0 / 1.9e+03 | d_78p5, t_rm2, t_rp3, d_64p7, d_25p3, d_139p4, d_30p9, gap |
| s3D | [-3475, 1.415e+04] | [-3318, 1.432e+04] | [473.3, 1.745e+04] (108) | 0 / 3.3e+03 | t_rm2, t_rp3, d_78p5, d_64p7, d_25p3, t_rm3, d_139p4, d_341p6 |
| s4L | [-1966, 8472] | [-1873, 8572] | [436.2, 1.051e+04] (108) | 0 / 2.04e+03 | d_78p5, d_139p4, d_341p6, d_30p9, t_rm3, d_64p7, d_25p3, t_rel |
| s4S | [-2676, 1.154e+04] | [-2548, 1.168e+04] | [595.8, 1.432e+04] (108) | 0 / 2.77e+03 | d_64p7, gap, panel_x, t_rm3, d_25p3, d_139p4, d_30p9, d_170p5 |
| s4D | [-4639, 2.009e+04] | [-4417, 2.033e+04] | [1046, 2.49e+04] (108) | 0 / 4.81e+03 | d_64p7, d_78p5, d_25p3, t_rm3, d_139p4, gap, d_341p6, d_30p9 |
| s5L | [-2466, 1.106e+04] | [-2345, 1.118e+04] | [687.1, 1.374e+04] (108) | 0 / 2.68e+03 | d_78p5, d_139p4, d_341p6, d_30p9, gap, d_64p7, t_rel, d_170p5 |
| s5S | [-3356, 1.506e+04] | [-3190, 1.524e+04] | [937.6, 1.871e+04] (108) | 0 / 3.65e+03 | gap, panel_x, d_139p4, d_64p7, d_25p3, d_30p9, d_170p5, d_78p5 |
| s5D | [-5819, 2.62e+04] | [-5530, 2.651e+04] | [1641, 3.253e+04] (108) | 0 / 6.33e+03 | d_64p7, d_78p5, d_139p4, d_25p3, gap, d_30p9, d_341p6, d_170p5 |

**What the A1 corner runs reach (forward runs at the 30 predicted corners; all A1 runs give the same minima for steps 3 to 5).** Minimum |q| over the A2 corner runs, against the measured magnitude (chart: black triangles):

| step | L: min run / measured | S: min run / measured | D: min run / measured | reaches the measured value |
|---|---|---|---|---|
| 1 | 39 / 30.9 (signed range passes 0) | 52 / 47.8 (passes 0) | 91 / 45.4 (passes 0) | yes, through 0 (single runs go to 3 to 7 um) |
| 2 | 100 / 26.2 (passes 0) | 135 / 30.9 (passes 0) | 235 / 41.8 (passes 0) | yes, through 0 |
| 3 | 195 / 39.8 | 267 / 28.3 | 473 / 30.4 | **no, 4.9x to 15.6x above** |
| 4 | 436 / 213.9 | 596 / 98.1 | 1046 / 161.7 | **no, 2.0x to 6.5x above** |
| 5 | 687 / 434.2 | 938 / 251.3 | 1641 / 459.8 | **no, 1.6x to 3.7x above** |

The A1 verdict for steps 2 to 5 stays "not decidable under the protocol" by the hashed rule. But for steps 3 to 5 the model's own runs at k = 1 do not reach the measurements; the overlap in the table above comes only from the independent-corner linear sum (all inputs at their worst end at once, with products of effects summed), which Sec. 3 already says overshoots on the low side. A run at the exact box minimum was not made (the corner vectors are the linear predictions). **Under A1, therefore, the model-run evidence for steps 3 to 5 favours "not explained by input uncertainty at these widths".**

**Which inputs create the overlap, 04.**
- **Step 1** (nominal 91 to 215 um corners down against 31 to 48 um): `glass_cte` +-119 to 281 um and `wal_cte` +-88 to 208 (both generic +-30 % R4), `wal_E` (generic), `T_wal` +35 to +83 (R4 source text). Single ends already reaching the measured value: glass_cte -30 % and wal_cte +30 % (|q| 3 to 7 um). **The step-1 overlap rests on generic widths.**
- **Steps 2 to 5:** `T_diel` (hashed text: -1.0e3 to -1.0e4 um over [68, 230] C, a range A1 corrects; A1: -3.9e3 at step 5 D over [168.5, 230] C, generic +-30 % of T-25), `diel_cte` -5.3e3/+4.1e3 at step 5 (R4: paper's equivalents imply 40 ppm/K, upper end +30 %), `diel_E` +-3.8e3 (generic), `nu_diel` -1.7e3/+1.9e3 (generic), `glass_E` -1.1e3/+1.2e3 (R4, source Table 3 span). No single end reaches the measured values; the overlap needs several inputs at the same time at their ends, and the corner runs show the model passing through zero. **Under A1 every overlap at steps 2 to 5 rests on generic +-30 % widths (diel_E, nu_diel, T_diel under A1) combined with the partly sourced diel_cte and glass_E.**
- w/h = 2.5 to 11 from step 2: these are intervals of the linear model; geometric nonlinearity (06) changes the nominal itself.

### 6.4 Generic +-30 % inputs behind each overlap, per quantity

Five widest contributions of each quantity at k = 1 with the rule of each input ("generic +-30 %" = 03's hashed bound applied without a source). 03, then 04 under A1.

| quantity | five widest contributions (um, lo / hi) with their rule |
|---|---|
| W_TV1 | `cte_cu` -107 / +107 (generic +-30 %); `emc_cte` -89 / +89 (R2+R4, 03's own +-30 %); `T_bond` -30 / +76.4 (R4 sourced/physical bound); `T_emc` -9.62 / +75.9 (R4 sourced/physical bound); `phi` -76.9 / +3.53 (R4 sourced/physical bound) |
| W_TV2 | `cte_cu` -103 / +103 (generic +-30 %); `emc_cte` -89.6 / +89.6 (R2+R4, 03's own +-30 %); `T_bond` -30 / +76.3 (R4 sourced/physical bound); `T_emc` -7.49 / +78.6 (R4 sourced/physical bound); `phi` -76.8 / +3.51 (R4 sourced/physical bound) |
| W_TV3 | `cte_cu` -106 / +106 (generic +-30 %); `emc_cte` -97 / +97 (R2+R4, 03's own +-30 %); `T_bond` -32.8 / +83.4 (R4 sourced/physical bound); `T_emc` -4.16 / +88.5 (R4 sourced/physical bound); `phi` -83.6 / +3.33 (R4 sourced/physical bound) |
| dW_EMC | `cte_cu` -3.57 / +3.57 (generic +-30 %); `T_emc` -2.67 / +0 (R4 sourced/physical bound); `cte_si` -0.881 / +0.881 (generic +-30 %); `E_si` -0.783 / +0.567 (R3 sourced); `emc_cte` -0.659 / +0.659 (R2+R4, 03's own +-30 %) |
| dW_die | `emc_cte` -7.31 / +7.31 (R2+R4, 03's own +-30 %); `T_emc` -9.98 / +0 (R4 sourced/physical bound); `T_bond` -7.03 / +2.78 (R4 sourced/physical bound); `phi` -0.176 / +6.74 (R4 sourced/physical bound); `cte_cu` -2.58 / +2.58 (generic +-30 %) |

| quantity | five widest contributions (um, lo / hi) with their rule |
|---|---|
| s1L | `glass_cte` -119 / +119 (generic +-30 %); `wal_cte` -88 / +88 (generic +-30 %); `wal_E` -27.2 / +27.2 (generic +-30 %); `T_wal` -0 / +35.3 (R4 sourced/physical bound); `nu_wal` -9.47 / +8.66 (generic +-30 %) |
| s1S | `glass_cte` -162 / +162 (generic +-30 %); `wal_cte` -120 / +120 (generic +-30 %); `wal_E` -37 / +37 (generic +-30 %); `T_wal` -0 / +48.1 (R4 sourced/physical bound); `nu_wal` -12.9 / +11.8 (generic +-30 %) |
| s1D | `glass_cte` -281 / +281 (generic +-30 %); `wal_cte` -208 / +208 (generic +-30 %); `wal_E` -64.1 / +64.2 (generic +-30 %); `T_wal` -0 / +83.4 (R4 sourced/physical bound); `nu_wal` -22.4 / +20.4 (generic +-30 %) |
| s2L | `diel_cte` -530 / +414 (R4 sourced/physical bound); `diel_E` -389 / +389 (generic +-30 %); `T_diel` -389 / +0 (generic +-30 %); `nu_diel` -169 / +191 (generic +-30 %); `glass_cte` -143 / +143 (generic +-30 %) |
| s2S | `diel_cte` -722 / +563 (R4 sourced/physical bound); `diel_E` -529 / +529 (generic +-30 %); `T_diel` -530 / +0 (generic +-30 %); `nu_diel` -231 / +260 (generic +-30 %); `glass_cte` -195 / +195 (generic +-30 %) |
| s2D | `diel_cte` -1.25e+03 / +976 (R4 sourced/physical bound); `diel_E` -918 / +918 (generic +-30 %); `T_diel` -919 / +0 (generic +-30 %); `nu_diel` -400 / +451 (generic +-30 %); `glass_cte` -338 / +338 (generic +-30 %) |
| s3L | `diel_cte` -1.18e+03 / +919 (R4 sourced/physical bound); `diel_E` -862 / +861 (generic +-30 %); `T_diel` -864 / +0 (generic +-30 %); `nu_diel` -375 / +423 (generic +-30 %); `glass_E` -249 / +273 (R4 sourced/physical bound) |
| s3S | `diel_cte` -1.61e+03 / +1.25e+03 (R4 sourced/physical bound); `diel_E` -1.18e+03 / +1.17e+03 (generic +-30 %); `T_diel` -1.18e+03 / +0 (generic +-30 %); `nu_diel` -511 / +577 (generic +-30 %); `glass_E` -340 / +373 (R4 sourced/physical bound) |
| s3D | `diel_cte` -2.8e+03 / +2.18e+03 (R4 sourced/physical bound); `diel_E` -2.05e+03 / +2.05e+03 (generic +-30 %); `T_diel` -2.05e+03 / +0 (generic +-30 %); `nu_diel` -891 / +1.01e+03 (generic +-30 %); `glass_E` -592 / +650 (R4 sourced/physical bound) |
| s4L | `diel_cte` -1.69e+03 / +1.32e+03 (R4 sourced/physical bound); `diel_E` -1.24e+03 / +1.23e+03 (generic +-30 %); `T_diel` -1.24e+03 / +0 (generic +-30 %); `nu_diel` -537 / +606 (generic +-30 %); `glass_E` -359 / +394 (R4 sourced/physical bound) |
| s4S | `diel_cte` -2.31e+03 / +1.8e+03 (R4 sourced/physical bound); `diel_E` -1.68e+03 / +1.68e+03 (generic +-30 %); `T_diel` -1.69e+03 / +0 (generic +-30 %); `nu_diel` -732 / +826 (generic +-30 %); `glass_E` -489 / +537 (R4 sourced/physical bound) |
| s4D | `diel_cte` -4.02e+03 / +3.13e+03 (R4 sourced/physical bound); `diel_E` -2.93e+03 / +2.93e+03 (generic +-30 %); `T_diel` -2.94e+03 / +0 (generic +-30 %); `nu_diel` -1.28e+03 / +1.44e+03 (generic +-30 %); `glass_E` -853 / +936 (R4 sourced/physical bound) |
| s5L | `diel_cte` -2.22e+03 / +1.73e+03 (R4 sourced/physical bound); `diel_E` -1.62e+03 / +1.62e+03 (generic +-30 %); `T_diel` -1.63e+03 / +0 (generic +-30 %); `nu_diel` -704 / +794 (generic +-30 %); `glass_E` -472 / +518 (R4 sourced/physical bound) |
| s5S | `diel_cte` -3.03e+03 / +2.36e+03 (R4 sourced/physical bound); `diel_E` -2.21e+03 / +2.2e+03 (generic +-30 %); `T_diel` -2.22e+03 / +0 (generic +-30 %); `nu_diel` -960 / +1.08e+03 (generic +-30 %); `glass_E` -643 / +706 (R4 sourced/physical bound) |
| s5D | `diel_cte` -5.27e+03 / +4.11e+03 (R4 sourced/physical bound); `diel_E` -3.84e+03 / +3.84e+03 (generic +-30 %); `T_diel` -3.86e+03 / +0 (generic +-30 %); `nu_diel` -1.67e+03 / +1.88e+03 (generic +-30 %); `glass_E` -1.12e+03 / +1.23e+03 (R4 sourced/physical bound) |

Reading: 03 W is carried by `cte_cu` (+-107 um, generic), `emc_cte` (03's own +-30 %), `phi` (physical bound) and the sourced T_bond/T_emc; 04 step 1 by `glass_cte` (generic; the paper calls its 3.8 ppm/K "verified", so +-30 % is the generous end) and `wal_cte` (generic); 04 steps 2 to 5 by `diel_E`, `nu_diel` (generic) with `diel_cte` and `glass_E` (partly sourced) and `T_diel` (generic under A1).

## 7. What this means for the diagnoses

- **03.** The reports blame model form (elastic EMC, no cure shrinkage, trends 13.3 to 13.8 and 12.0 to 13.1 um against 8.2 and 3.2 um measured). At the protocol widths the model interval contains all three measured values and (B) both trends, and actual runs reach them (W to -188 um, dW_EMC to 4.10, dW_die to -15.4). The overlaps rest largely on assumed ranges, led by the generic +-30 % on copper's CTE. The diagnosis is not refuted, but the evidence that the miss lies *outside* input uncertainty is absent. **Proposed correction to 03's report (the author's decision; 03's files are not edited here): say that input and referent uncertainty are not excluded as an explanation at generous, mostly unsourced ranges, and that the calibration's EMC modulus at its +30 % bound is the same kind of generous range.** Model form remains the reading that the paper's own FEM supports (viscoelastic EMC moves TV1 from 30.6 to 53.6 um), but this test does not decide.
- **04.** The hand and FE calculations (2.85 mm for 9.1 um dielectric against 41.8 um) were not input errors at nominal; this test shows the intervals overlap only when many generic ranges are taken at their worst ends together, in a linear model outside its small-deflection range. Under A1, for steps 3 to 5 the model's own corner runs stay 1.6x to 16x above the measurements, so only the linear sum overlaps; steps 1 and 2 are reached. The diagnosis is neither refuted nor confirmed for steps 1 and 2 and is better supported for steps 3 to 5 (not explained by input uncertainty at these widths), within the limits of a linear model; the large-deflection and measurement-set-up explanations remain untested here.
- Model form is not propagated in either campaign (protocol Sec. 4.4).

## 8. DP, IP, UC levels the standard's own words support (credibility report, not published, not edited)

Quotations from NASA-STD-7009B Tables 7, 16, 17 [3]. Current in the credibility report (not published): DP 1, IP 1, UC 1 for 03 and 04.
- **DP** level 2: "Most data are known and traceable to formal documentation. Processes to establish significant data are known. Uncertainties in all data are at least estimated." **03: 2** (all data now have an estimated uncertainty and the measured range is stated, but 37 of 38 are generic assumed ranges; the uncertainty of the measurement itself is the stated range of unknown nature). **04: stays 1:** "Uncertainties in data may not even be estimated" still holds for the measured values, whose uncertainty is not stated and is only bounded by U_m\* (0 here); inputs alone would reach 2.
- **IP** level 2: "Uncertainties in all data are at least estimated." **2 for both** (every input has a range, flagged assumed where generic); level 3 needs "acceptable in terms of accuracy, precision, and uncertainty" for the significant data, which generic +-30 % does not show.
- **UC** level 2: "Most sources of uncertainty are identified, expressed quantitatively, and correctly classified ... Propagation ... by reduced order (e.g., monotonic or boundary analysis)." **2 for both** (corner and vertex propagation, epistemic intervals). Level 3 needs "a propagation of all known sources of uncertainty": model form is not propagated, so not 3.


## 9. Limits

- Corner sums of independent worst cases are generous for products of effects; the vertex and corner runs bound them but the model interval at k = 1 is the predicted interval widened to runs, not the exact range. The interval of a model is not an interval of the real package.
- Generic +-30 % applies to 03's and 04's printed values with no uncertainty; true uncertainties may be narrower for some and wider for others. Geometry tolerances are rounding floors only. k* reports the factor.
- 03 reading A for the trends is uninformative by construction; B is the informative reading and uses means whose sample count is unstated.
- 04: linear model outside its range. No distributions, no probabilistic propagation.
- Phase 2 for 04 at h = 50 mm; the nominal differs from h = 12.5 mm by at most 4.5e-5 (04 mesh study).

## Chart edit after the hash

`scripts/uq14_chart.py` was rewritten after the protocol hash on the main session's request (presentation only; no result changes). Its SHA-256 is now `7eee90518fc4f802…` (first 16 hex digits); it reads the stored result files and the A2 corner-run records only.

## Files

Protocol and A1: `results/14-protocol.md`, `results/14-protocol-A1.md`, `results/14/protocol.sha256`, `results/14/protocol-A1.sha256`. Inventory: `results/14/inventory.md`, `results/14/r2-cheng-fig6.json`, `results/14/r2-hu-fig5.json`. Results: `results/14/uq-03.json`, `uq-04.json`, `uq-04-A1.json`, `ends-check.txt`, `tables-03.md`, `tables-04.md`, `runs/*.jsonl`, `jobs/*.jsonl`, `run.log`, `ladder/`. Chart: `viz/14-intervals.png` (colour = hashed-text verdict; the second line under each 04 row is the A1 verdict). Scripts: `scripts/uq14_*`. Downloaded papers and figure images: `results/14/private/` (git-ignored).

## References

[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.

[2] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.

[3] NASA, "Standard for Models and Simulations," NASA-STD-7009B, Office of the NASA Chief Engineer, Washington, DC, USA, Mar. 5, 2024.

[4] M. A. Hopcroft, W. D. Nix, and T. W. Kenny, "What is the Young's modulus of silicon?," *J. Microelectromech. Syst.*, vol. 19, no. 2, pp. 229-238, Apr. 2010, doi: 10.1109/JMEMS.2009.2039697.
