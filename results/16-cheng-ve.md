# 16: The paper's viscoelastic mould compound in model 03 (Cheng et al. FCCSP), re-tested against the three packages

Date 2026-12-01. Apple M5 Max, CPU. Public paper only: Cheng et al. [1] (CC BY 4.0). No company data. Protocol `results/16-protocol.md` (SHA-256 `1443ab9f…130a`, `results/16/protocol.sha256`, saved 13:45:24 and hashed 13:45:30 KST, before any VE run of the package). No amendment. No calibration, no cure shrinkage.

## Answer

- **The paper's viscoelastic EMC moves W away from the measurements, for every vehicle and at every range-end setting.** W (um) TV1 / TV2 / TV3: 03 elastic **92.8 / 79.0 / 67.0** (1.88x, 1.92x, 1.76x the measured means 49.4 / 41.2 / 38.0); viscoelastic, primary inputs, **143.2 / 130.4 / 123.4** (2.90x, 3.17x, 3.25x). The change is +50 to +56 um (+54 %, +65 %, +84 %). Hold-out (|W - measured| <= 10 %): fail, and fail at all nine settings; "towards": no, at all nine settings (both items "holds" under the robustness rule). The eight range-end settings span 134.9 to 151.4, 121.9 to 138.9 and 113.7 to 133.2 um.
- **The trends move towards the measurements.** dW_EMC = W(TV1) - W(TV2): elastic 13.77, viscoelastic 12.74 (measured 8.2; the paper's FEM 10.0 um); dW_die = W(TV2) - W(TV3): elastic 12.00, viscoelastic 7.00 (measured 3.2; paper 8.7). Trend rule of the protocol: dW_EMC **passes and holds** at all nine settings (12.43 to 13.04 against the band [3.26, 13.14]; elastic 13.77 fails it by 0.63 um); dW_die passes at the primary (7.00 against [-0.92, 7.32]) but fails at the four 10-min-cooling settings (7.50 to 8.23), so it is **not decidable under the protocol**; elastic 12.00 fails.
- **What it says about 03's diagnosis.** The elastic model's overprediction is **not** the missing relaxation of the EMC: adding the paper's relaxation makes the absolute miss larger (the paper's own FEM moves TV1 up by the same sign, +23 um from 30.6, because its elastic baseline is far below ours). The missing physics is elsewhere (cure shrinkage, which is not added here, or inputs, which campaign 14 showed can account for the miss at assumed ranges). The slimmer, better-behaved trends are a smaller, secondary effect.
- **Numerical error:** the time step (120 sub-steps) changes TV1 by +0.13 um (observed order 1.90); N = 12 is about 2.2 um (1.5 %) above the extrapolated mesh limit of TV1. Neither touches a W verdict (margins 40 to 90 um). For the trends the numerical uncertainty of dW_EMC is of the order of the margin (0.40 um at the primary, 0.10 um at the worst setting) and that of dW_die is **not estimated** (Sec. 5).

## 1. Inputs added, protocol, what was not blind

Added to 03 (protocol Sec. 4): the paper's Table 3 Prony series (21 terms, printed), the WLF constants kappa1 = 74.7, kappa2 = 313.9 (Eq. 4, printed, in the printed form), beta_inf = 1 - sum(beta_i) = 0.0758 (derived), **E0 = 18.39 / 18.30 GPa from Fig. 7 (readings A by eye, B by pixel; primary 18.35 GPa)** and **Tr = 146.35 / 149.18 C from Fig. 6a by a midpoint rule written in the protocol (primary 147.76 C)**, constant Poisson ratio 0.30 with one tensile relaxation function on the whole tensor (assumed), and the **assumed cooling time** 10 min to 6 h (primary 1 h; Fig. 3 has no time axis, no source). Everything else is 03's primary. The EMC relaxes only in the cooling after moulding (born stress-free; the other materials are elastic, as 03).
**Not blind:** 03's elastic values, the measured values and the paper's viscoelastic FEM values were known; the expectation that viscoelasticity raises W (the paper's +23 um) was known. **The trend rule is new; 03 had none, and it was fixed knowing 03's elastic trends:** 13.3 to 13.8 um sits just outside the dW_EMC band [3.26, 13.14] (here 13.77, outside by 0.63 um) and 12.0 to 13.1 um is far outside the dW_die band [-0.92, 7.32]. The figure readings were made before any VE run.

## 2. Verification (protocol Sec. 9)

- **Elastic limit** (all Prony weights in E_inf, E0 = 20.7 GPa, three sub-steps): 92.75611 / 78.98726 / 66.99043 um against 03's stored 92.75611 / 78.98726 / 66.99043: **2.2e-8 relative** (4.8e-7 against the printed four decimals); limit 1e-6.
- **Closed form on a block** (2 x 2 x 1 EMC, laterally fixed): relaxation exact to 2e-14 at Tr and at Tr - 40 K; constant-rate cooling second order, end errors 2.4e-2, 7.6e-3, 2.0e-3, **5.2e-4**, 1.3e-4 at 15, 30, 60, 120, 240 sub-steps (observed order 1.66, 1.90, 1.97, 1.99).
- **Time step (TV1, primary, N = 12):** W = 144.781 / 143.514 / 143.154 / 143.058 um at 30 / 60 / 120 / 240 sub-steps; observed order **1.90**, Richardson 143.023 um; the 120 sub-steps of the verdict are 0.13 um (0.09 %) above it.
- **Mesh (TV1, primary):** W = 144.240 / 143.154 / 142.611 um at N = 8 / 12 / 16 (dofs 21,675 / 46,875 / 81,675); observed order 1.0 (element size proportional to 1/N), extrapolated about 141.0 um, so N = 12 is about +2.2 um (+1.5 %) high (03's elastic study found +1.6 %). **N = 24 and N = 32 were not run:** 03's own N = 24 run took 242 s and 180,075 dofs, and N = 16 already peaked at 7.13 GB, so N = 24 would exceed the 8 GB per-solve budget.
- **w/h of the last step** (W / total thickness 0.598 / 0.618 / 0.618 mm): 0.24 / 0.21 / 0.20 (elastic 0.16 / 0.13 / 0.11): inside the small-deflection range (< 0.3) but close to it for TV1.
- **Residuals** of the last sub-step <= 2e-12.

## 3. Comparison and robustness

W and trends, um (every setting of protocol Sec. 6; the two scenarios are not in the robustness rule):

| setting | E0 (GPa) | Tr (C) | t_cool (s) | W TV1 | W TV2 | W TV3 | dW_EMC | dW_die |
|---|---|---|---|---|---|---|---|---|
| 03 elastic | | | | 92.76 | 78.99 | 66.99 | 13.77 | 12.00 |
| primary | 18.347 | 147.76 | 3600 | 143.15 | 130.42 | 123.42 | 12.74 | 7.00 |
| E0A-TrA-tc-lo | 18.395 | 146.35 | 600 | 139.63 | 126.76 | 119.23 | 12.87 | 7.53 |
| E0A-TrA-tc-hi | 18.395 | 146.35 | 21600 | 150.93 | 138.49 | 132.69 | 12.44 | 5.80 |
| E0A-TrB-tc-lo | 18.395 | 149.18 | 600 | 134.93 | 121.89 | 113.66 | 13.04 | 8.23 |
| E0A-TrB-tc-hi | 18.395 | 149.18 | 21600 | 146.14 | 133.53 | 127.01 | 12.62 | 6.52 |
| E0B-TrA-tc-lo | 18.300 | 146.35 | 600 | 140.08 | 127.22 | 119.72 | 12.86 | 7.50 |
| E0B-TrA-tc-hi | 18.300 | 146.35 | 21600 | 151.37 | 138.93 | 133.17 | 12.43 | 5.76 |
| E0B-TrB-tc-lo | 18.300 | 149.18 | 600 | 135.38 | 122.35 | 114.15 | 13.03 | 8.20 |
| E0B-TrB-tc-hi | 18.300 | 149.18 | 21600 | 146.59 | 133.98 | 127.49 | 12.61 | 6.48 |
| scn-E0-25C | 20.700 | 147.76 | 3600 | 132.68 | 119.81 | 112.08 | 12.87 | 7.73 |
| scn-Tr-onset | 18.347 | 141.10 | 3600 | 154.40 | 142.09 | 136.79 | 12.32 | 5.30 |
| measured mean (range) | | | | 49.4 (42.0-58.0) | 41.2 (35.0-49.0) | 38.0 (34.0-42.0) | 8.2 | 3.2 |
| paper viscoelastic FEM | | | | 53.6 | 43.6 | 34.9 | 10.0 | 8.7 |

| item | primary | verdict | flipped by |
|---|---|---|---|
| hold_TV1 | no | holds | - |
| towards_TV1 | no | holds | - |
| hold_TV2 | no | holds | - |
| towards_TV2 | no | holds | - |
| hold_TV3 | no | holds | - |
| towards_TV3 | no | holds | - |
| trend_dW_EMC | yes | holds | - |
| trend_dW_die | yes | not decidable under the protocol | E0A-TrA-tc-lo, E0A-TrB-tc-lo, E0B-TrA-tc-lo, E0B-TrB-tc-lo |

Measured 'Warpage range' (um): TV1 42.0 to 58.0, TV2 35.0 to 49.0, TV3 34.0 to 42.0. Paper's own viscoelastic FEM 53.6 / 43.6 / 34.9. Neither is a verdict item.

**Direction per vehicle (primary):** W_VE - W_elastic = +50.4 / +51.4 / +56.4 um (up), while the measurements are below the elastic W: away, by +50 um on a 43.4 / 37.8 / 29.0 um gap. The paper's FEM goes up from 30.6 / 22.0 / 20.0 to 53.6 / 43.6 / 34.9 (+23.0, +21.6, +14.9 um), also up, but from a baseline below the measurements.

## 4. Where the +50 um comes from (beside the verdicts, no verdict)

The change mixes relaxation and a glassy E0 of 18.35 GPa that is 11 % below 03's 20.7 GPa at 25 C. The scenario E0 = 20.7 GPa with the same relaxation splits it:

| vehicle | 03 elastic | VE, E0 = 20.7 GPa (relaxation only) | VE, E0 = 18.35 GPa (primary) | change from relaxation | change from lower E0 | total |
|---|---|---|---|---|---|---|
| TV1 | 92.76 | 132.68 | 143.15 | +39.92 | +10.47 | +50.40 |
| TV2 | 78.99 | 119.81 | 130.42 | +40.82 | +10.61 | +51.43 |
| TV3 | 66.99 | 112.08 | 123.42 | +45.08 | +11.34 | +56.42 |

Relaxation accounts for about four fifths (+39.9 to +45.1 um); the lower E0 (a softer EMC restrains the die-attach bow less) adds +10.5 to +11.3 um. Both act in the same direction. With E0 = 20.7 GPa the hold-out still fails (132.7 / 119.8 / 112.1 um) and the towards item is still "no"; the trends are 12.87 and 7.73 (dW_EMC passes, dW_die fails at 7.73 > 7.32). The tangent-onset reading of Tr (141.1 C) gives 154.4 / 142.1 / 136.8 um and trends 12.32 and 5.30 (both pass).

## 5. Numerical error against the verdict margins

Studied for TV1 only. W items: |W - measured| is 93.8, 89.2, 85.4 um against the 10 % bands of 4.94, 4.12, 3.80 um, and the towards margin is 50 um; the numerical errors (0.13 um time step, about 2.2 um mesh) are far smaller: **no W verdict item can change.** Trend items: the margin of dW_EMC is 0.40 um (13.14 - 12.74), of dW_die 0.32 um (7.32 - 7.00; both on the upper band edge). The studies cover TV1 only. **dW_EMC = W(TV1) - W(TV2)** involves TV1: its margin is 0.40 um at the primary and **0.10 um at the worst setting** (13.14 - 13.04 = 0.10 um, E0A-TrB-tc-lo), and TV1's mesh error (-2.2 um to the extrapolated limit, -0.54 um at N = 16) and time-step error (-0.13 um) are each larger than both margins; whether they move the trend depends on the same errors of TV2, which were not studied (a TV1-only error would lower dW_EMC, away from the upper band edge; equal errors on both vehicles would leave it nearly unchanged). **dW_die = W(TV2) - W(TV3) does not involve TV1: its numerical uncertainty is not estimated at all**, since TV2 and TV3 were not studied; its margin of 0.32 um at the primary (and the failure at the four 10-min settings) is therefore not backed by any numerical estimate. So "dW_EMC holds" and "dW_die not decidable" are stated without a demonstrated numerical stability; for dW_EMC the TV1 errors are larger than the margins.

## 6. What it says about 03's diagnosis and about gap 3

- 03's report blames model form (elastic EMC, no cure shrinkage). With the paper's own relaxation added (no cure shrinkage, no calibration) the absolute W is 2.9 to 3.3 times the measurement, not closer: **the relaxation of the EMC is not the missing physics, and it worsens the fit.** What remains in 03's diagnosis is cure shrinkage (not in the paper, not tested) and inputs (campaign 14: not excluded at assumed ranges). Note that the paper's own viscoelastic FEM matches the measurements within 8.5 % while ours does not: its elastic baseline is 3 times lower than ours (30.6 against 92.8 um at TV1), so the two models do not share a baseline; the gap between them is 03's model (inputs, die-attach temperature, staging), not the viscoelastic part.
- The trend of the design change moves towards the measurement (dW_die 12.0 to 7.0 against 3.2 measured; dW_EMC 13.8 to 12.7 against 8.2), partly stable across the settings; this is the one result in favour of the viscoelastic EMC.
- **Gap 3 (referent):** this run did not use anything beyond the paper; the referent's missing items (cooling time, E0 and Tr as numbers, cure shrinkage, measurement n and resolution) still limit it. The cooling time alone moves W across its range (10 min against 6 h at the same E0 and Tr, E0A-TrA): 11.3 um for TV1 (7.9 % of the primary), 11.7 um for TV2 (9.0 %) and 13.5 um for TV3 (10.9 %); the 10-min cooling lowers W, the 6-h cooling raises it. The Tr reading (TrA against TrB, same E0 and cooling time) moves W by 4.7 to 4.8 um for TV1 (3.3 %) and 5.6 um for TV3 (4.5 %).

## 7. Memory and timings

38 runs (33 main, 4 studies, 1 mesh), all rc = 0, no guard kill, no wait for memory; sum of run times 2.1 h (about 3.3 min per run at N = 12; 7.3 min at N = 16). Peak RSS 3.2 to 3.3 GB at N = 12 (estimate 5.5 GB), **7.13 GB at N = 16** (run alone). The N = 16 decision used the peaks of the N = 8 and N = 12 runs, which came out equal (3.26 and 3.25 GB) because they ran in the same process and the resident size is cumulative; the extrapolation (3.25 GB) was therefore wrong and the measured 7.13 GB is 2.2 times it. The run stayed below the 8 GB budget and nothing was lost, but the rule (extrapolate before every finer mesh) was applied with a faulty measurement; for the next campaign the peaks must be measured per run (`/usr/bin/time -l`). Ladder peaks: elastic-limit run 3.98 GB.

## 8. Limits

- Cure shrinkage is not in the paper and not added; the relaxation applies one tensile function with constant Poisson ratio to the whole tensor; the other materials are elastic; E0 is constant in temperature; Tr is by a rule written here (the paper gives no number); the cooling time is assumed (10 min to 6 h, primary 1 h) and Fig. 3 gives no time axis.
- The reading of Tr by the midpoint rule is one of several definitions (the onset gives a 6.6 K lower Tr and 11 um higher W).
- Only TV1 was studied for mesh and time step; N = 24 and 32 were not run.
- The CG solve is preconditioned by one factorisation (n_factor = 1) for all 120 steps; the relative residual is <= 2e-12 in every run, so the solution is converged, but the refactor criterion of the protocol (30 % in the Frobenius norm) never triggered because the stiff Si and Cu dominate the norm.

## Chart edit after the hash

`scripts/ve16_chart.py` was edited after the protocol hash on the main session's request (the title of the trend panel: the red bar is the trend rule's band, +-10 % of the first vehicle's measured mean, +-4.94 and +-4.12 um, not +-10 % of the trend; presentation only, no result changed). Its SHA-256 now begins `19490446ff8fcce1…`.

## Files

`results/16-protocol.md`, `results/16/protocol.sha256`, `results/16/r2-fig67.json`, `results/16/ve-results.json`, `results/16/tables-16.md`, `results/16/runs/*.jsonl`, `results/16/jobs/*.jsonl`, `results/16/run.log`, `results/16/ladder/`; `viz/16-ve-cheng.png`; `scripts/ve16_*`. The paper and figure images are in `results/16/private/` (not published, git-ignored).

## References

[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.
