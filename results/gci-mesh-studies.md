# Discretisation error of the stored mesh studies (GCI, Celik et al.)

Date: 2026-11-29. Reference (cited only): Celik et al.,
"Procedure for estimation and reporting of uncertainty due to discretization in CFD
applications" [1].

The 03 N=24 and N=32 values come from 03's first run, which was not re-run on 2026-12-11 (above the 30 GB limit).

**No solve and no model run was made.** `scripts/gci_mesh.py` (standard library and numpy) reads the stored JSON files, prints every
number it uses, and wrote the tables below (`scripts/gci_mesh.py --md FILE`). Every level value in Appendix B carries its file and key.
Where a number is not stored it is not given.

## 1. Answer in short

- **A GCI is supported only for a few studies**: the viscoelastic time step of 05, all nine ladder
  studies of 11, and one of the five PV designs of physicsnemo stage 2 (d1, with a p_obs of 0.52 of the formal order, just inside the rule).
  06 flat-up and 08 step 1 are also supported but sit at the solver floor (below 1e-5 relative). At the reporting level the supported
  studies of 05 and 11 give 0.006 to 0.44 %, and stage 2 d1 gives 8.1 % (11 summed at the primary settings: 0.78 % of the living heat, 0.12 % of the return
  temperature, 0.70 % of the downward flux).
- **No mesh-level GCI is supported for 03, 04, 05 (mesh), 06 (except one value at the solver floor), 07, 08 (steps 2 and 3), 09 and
  stage 2**. The reasons are in the table: the observed order is a third or less of the formal order (03, 05, 08, 09, stage 2:
  p_obs about 0.1 to 1.0 against 3), the sequence is oscillatory (04, 07, 05 patch ratio, 06 pins-down). For these the table gives the spread over the levels as the error band Celik suggests, and, labelled indicative,
  what the observed order would give.
- Spread of the reported value from the other levels (reporting level in brackets): 03 1.06 % (N = 12); 04 0.0019 % (h = 12.5 mm,
  round-off); 05 0.04 % elastic and 0.02 to 0.04 % viscoelastic (n = 16); 06 0.65 % for flat-down and at most 0.024 % for the other
  step-5 values (h = 10 mm); 07 0.10 to 0.14 % (h = 7.5 mm); 08 0.02 to 0.06 % (n = 16); 09 2.75 % / 47 % / 4.0 % at 25 / 100 / 150 C
  (N = 8; the 47 % is on a value near zero, 1.25 um absolute);
  stage 2 4.5 to 10.7 % (nq = 12).
- Where the sequence has not reached its asymptote (03, 05, 08, 09, stage 2) the spread is a lower bound on the error. The indicative
  distance of the reporting level from the extrapolated value is larger: 03 1.62 % (N = 12), 05 0.14 / 0.33 % (elastic steps 2 / 3,
  n = 16), 08 0.13 / 0.81 % (elastic steps 2 / 3, n = 16), 09 5.43 % at 25 C (N = 8), stage 2 8.2 to 8.8 % (nq = 12).

## 2. Which campaigns have a mesh study

| Campaign | Mesh study stored? | Where | Treated here |
|---|---|---|---|
| 00 feasibility | none | `results/00-feasibility.md` has no refinement series | not in the table |
| 01 bilayer, Timoshenko | yes, with the exact solution | `results/01-main-ps-q2.json`, `01-q1-locking.json`, `01-q2-nonaligned.json` | error against exact (Section 3a) |
| 02 gradients | yes, with the exact solution | `results/02-main.json` | error against exact (Section 3a) |
| 03 Cheng, warp | yes, five aligned levels N = 8 to 32 | `results/03/mesh-study-a.json`, `mesh-study-b.json` | GCI table |
| 04 Hu, linear | yes, five levels h = 50 to 12.5 mm | `results/04/runs/P-h*.json` | GCI table |
| 05 Chen, FOWLP | yes, n = 8 to 32 (elastic), n = 8 to 24 (viscoelastic), time steps, patch h = 3 / 1.5 / 1 mm | `results/05/runs/P-*-n*.json`, `P-ve-n12-c*.json`, `results/05/patch-h*.json` | GCI table |
| 06 Hu, nonlinear | yes, h = 40 / 20 / 10 / 5 mm | `results/06/nl-q-h*.json` | GCI table |
| 04-06 trend | none of its own (uses the reporting meshes of 04 and 06, `results/04-06-hu-trend.md` line 278) | | not in the table |
| 07 Chen, nonlinear plate | yes, h = 15 / 10 / 7.5 / 5 mm elastic; 15 / 10 / 7.5 viscoelastic | `results/07/runs/nl-*-h*.json` | GCI table |
| 08 Chen, nonlinear solid | yes, n = 8 / 12 / 16 / 24 elastic; 12 / 16 / 24 viscoelastic | `results/08/runs/S-*-n*.json` | GCI table |
| 09 twin calibration | yes, N = 8 / 12 / 16 (N = 24 not run) | `results/09/runs/lad-mesh-n*.json` | GCI table |
| 11 floor | yes, mesh levels 1 to 4, water cells 8 to 64, time step 10 to 1.25 min | `results/11/runs/ladder.json` | GCI table |
| 12 | none found: `results/12/` holds `footguard.log`, `queue.log`, `repro.log`, `repro.time`, `test-ids.txt`, `runs/logs`; `private/` was not opened | | none |
| 13 | none found: `results/13/runs/queue.log` only | | none |
| physicsnemo `stage1` | none: no refinement series among its scripts and data | `physicsnemo/stage1/` | none |
| physicsnemo `stage2` | yes, nq = 8 / 12 / 16 / 24 for five designs | `physicsnemo/stage2/runs/lad-mesh-*.json`, `stage2/report.md` lines 85 to 96 | GCI table |

## 3. Method (Celik et al. [1], sec. 2), as implemented

1. **Representative size h per level.** Stated per study in Appendix C. Graded hexahedral meshes (03, 04, 09): the largest in-plane
   cell size the reports use. Mapped O-grid solids (05, 08): h = a/n with a = 82.5 mm (`meta.a` in the file) and n elements along the
   inner square. Plate codes (06, 07): the nominal cell size. 11: hmax of the section mesh (`scripts/floor_core.py` lines 145 to 148), 1/N for the water cells,
   dt for the time step. Time-step studies: h = 1/(number of steps).
2. **Refinement ratios** r21 = h2/h1 (medium over fine), r32 = h3/h2, from the three finest levels of each study (the table) and from
   every window of three consecutive levels (Appendix A). Celik asks r > 1.3.
3. **Observed order p** by the fixed-point iteration of eqs. 3 to 5 with e21 = f2 - f1, e32 = f3 - f2, s = sign(e32/e21). Oscillatory
   convergence is e32/e21 < 0. I also compared the p of successive windows: if they differ by a factor above 2 the sequence is
   monotone but not asymptotic.
4. **Formal order** per quantity and element, with the reason, in Appendix C: Q2 hexahedra, displacement 3 (L2 rate for a smooth
   solution; curvature fitted from it 2); Bogner-Fox-Schmit C1 plate, displacement 4; P1 temperature functionals 2; backward Euler
   and upwind water cells 1. The formal order of the 05 viscoelastic
   recursion is not stated in the stored reports, so no comparison is made there.
5. **Extrapolated value** f_ext21, **approximate relative error** e_a21 = |(f1 - f2)/f1|, extrapolated relative error e_ext21, and
   **GCI_fine21 = 1.25 e_a21/(r21^p - 1)** (three levels, safety factor 1.25).
6. **When a GCI is supported** (this report's reading of Celik, not a number from the paper): the triplet is monotone, r21 and r32 are at
   least 1.3, p_obs is between 0.5 and 2 times the formal order, and p_obs of successive windows does not vary by more than a factor 2.
   Otherwise the table gives no GCI, only the spread over the levels. The spread is the largest difference of any other level from the
   reporting level, relative to the reporting level (absolute value over all levels in brackets). The GCI32/(r21^p GCI21) check of eq. 11
   is printed in Appendix A, but with three levels it equals 1 by construction, so it is not independent evidence.
7. **Level and band at the reporting level.** If the reporting level is the finest of the triplet the band is GCI_fine21. If it is
   coarser and the triplet is supported, the band is 1.25 abs(f_rep - f_ext)/abs(f_ext) (my use of Celik's safety factor on the distance
   to the extrapolated value). For unsupported triplets with a monotone sequence the table also prints abs(f_rep - f_ext)/abs(f_ext) with
   the observed order, labelled indicative only.
8. **Values below 1e-5 relative** (06 flat-up, 08 step 1) are tagged as at the solver and round-off floor: stored relative residuals are
   1e-10 to 1e-13 and the other reports state floors of 2e-8 (01, 100k unknowns) and 2e-5 to 5e-5 (04).

## 3a. Tables
### Campaigns 01 and 02: errors against the exact solution (no GCI needed)

| Campaign | Case | Level (unknowns) | Relative error against the exact value | Source |
|---|---|---|---|---|
| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | 1 (510) | +1.19e-10 | 01-main-ps-q2.json::rows[0]/rel_err_bottom |
| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | 2 (1818) | +7.61e-11 | 01-main-ps-q2.json::rows[1]/rel_err_bottom |
| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | 3 (6834) | -1.15e-09 | 01-main-ps-q2.json::rows[2]/rel_err_bottom |
| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | 4 (26466) | -4.94e-10 | 01-main-ps-q2.json::rows[3]/rel_err_bottom |
| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | 5 (104130) | -2.01e-08 | 01-main-ps-q2.json::rows[4]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 1 (156) | -0.412 | 01-q1-locking.json::rows[0]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 2 (510) | -0.149; error ratio to previous row 2.76 | 01-q1-locking.json::rows[1]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 3 (1818) | -0.042; error ratio to previous row 3.55 | 01-q1-locking.json::rows[2]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 4 (6834) | -0.0108; error ratio to previous row 3.87 | 01-q1-locking.json::rows[3]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 5 (26466) | -0.00273; error ratio to previous row 3.97 | 01-q1-locking.json::rows[4]/rel_err_bottom |
| 01 | Q1 plane stress, curvature (bottom) | row 6 (104130) | -0.000684; error ratio to previous row 3.99 | 01-q1-locking.json::rows[5]/rel_err_bottom |
| 01 | Q2, uniform rows, interface cuts cells, curvature (bottom) | row 1 (714) | +0.389 | 01-q2-nonaligned.json::rows[0]/rel_err_bottom |
| 01 | Q2, uniform rows, interface cuts cells, curvature (bottom) | row 2 (2222) | -0.188; error ratio to previous row 2.07 | 01-q2-nonaligned.json::rows[1]/rel_err_bottom |
| 01 | Q2, uniform rows, interface cuts cells, curvature (bottom) | row 3 (7638) | -0.0753; error ratio to previous row 2.5 | 01-q2-nonaligned.json::rows[2]/rel_err_bottom |
| 01 | Q2, uniform rows, interface cuts cells, curvature (bottom) | row 4 (28070) | -0.0405; error ratio to previous row 1.86 | 01-q2-nonaligned.json::rows[3]/rel_err_bottom |
| 01 | Q2, uniform rows, interface cuts cells, curvature (bottom) | row 5 (107334) | -0.0211; error ratio to previous row 1.92 | 01-q2-nonaligned.json::rows[4]/rel_err_bottom |
| 02 | Q2 plane stress, curvature | 1 (510) | +1.19e-10 | 02-main.json::rows[0]/kappa_rel_err_exact |
| 02 | Q2 plane stress, curvature | 2 (1818) | +7.59e-11 | 02-main.json::rows[1]/kappa_rel_err_exact |
| 02 | Q2 plane stress, curvature | 3 (6834) | -1.15e-09 | 02-main.json::rows[2]/kappa_rel_err_exact |
| 02 | Q2 plane stress, curvature | 4 (26466) | -4.93e-10 | 02-main.json::rows[3]/kappa_rel_err_exact |
| 02 | Q2 plane stress, curvature | 5 (104130) | -2.01e-08 | 02-main.json::rows[4]/kappa_rel_err_exact |
| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | 1 (510) | 6.25e-10 (t_EMC) | 02-main.json::rows[0]/grads vs exact |
| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | 2 (1818) | 1.86e-10 (t_Si) | 02-main.json::rows[1]/grads vs exact |
| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | 3 (6834) | 2.8e-09 (t_Si) | 02-main.json::rows[2]/grads vs exact |
| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | 4 (26466) | 1.2e-09 (t_Si) | 02-main.json::rows[3]/grads vs exact |
| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | 5 (104130) | 4.89e-08 (t_Si) | 02-main.json::rows[4]/grads vs exact |

### Mesh-study table (finest triplet of each study)

| Campaign | Quantity | Levels (h) | r21, r32 | p observed / formal | f_ext21 | e_a21 | GCI_fine21, or why not supported | At the reporting level |
|---|---|---|---|---|---|---|---|---|
| 03 (TV1) | W (final warpage, bottom face) | N=8 (1.07), N=12 (0.68), N=16 (0.486), N=24 (0.32), N=32 (0.241) | 1.33, 1.52 | 1.05 / 3 | 91.28 | 0.185 % | not supported: p_obs = 1.05 is 0.35 times the formal order 3; max difference from the other levels 1.06 % (1.842 um over all levels) | max difference from the other levels 1.06 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.674 % at N=32, abs(f_rep - f_ext)/abs(f_ext) = 1.62 % at N=12 (x 1.25 = 2.02 %) |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h50 (57), h35.355 (39.4), h25 (31.1), h17.678 (25.3), h12.5 (15.6) | 1.63, 1.23 | 2.64 / 3 | 1.266e+04 | 0.0003 % | not supported: oscillatory (e32/e21 = -2.14 < 0); refinement ratio below 1.3 (r21 = 1.63, r32 = 1.23); max difference from the other levels 0.0019 % (0.2872 um over all levels) | max difference from the other levels 0.0019 % |
| 05 (Chen, linear solids) | W step 2 elastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44), n=32 (2.58) | 1.33, 1.5 | 0.524 / 3 | 1.762 | 0.0157 % | not supported: p_obs = 0.524 is 0.17 times the formal order 3; max difference from the other levels 0.0423 % (0.001248 mm over all levels) | max difference from the other levels 0.0423 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.121 % at n=32, abs(f_rep - f_ext)/abs(f_ext) = 0.139 % at n=16 (x 1.25 = 0.173 %) |
| 05 (Chen, linear solids) | W step 3 elastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44), n=32 (2.58) | 1.33, 1.5 | 0.162 / 3 | 1.163 | 0.0143 % | not supported: p_obs = 0.162 is 0.054 times the formal order 3; max difference from the other levels 0.0357 % (6.409e-04 mm over all levels) | max difference from the other levels 0.0357 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.374 % at n=32, abs(f_rep - f_ext)/abs(f_ext) = 0.334 % at n=16 (x 1.25 = 0.418 %) |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.087 / 3 | 1.506 | 0.0313 % | not supported: p_obs = 0.087 is 0.029 times the formal order 3; max difference from the other levels 0.0354 % (9.956e-04 mm over all levels) | max difference from the other levels 0.0354 %; indicative only (p_obs, not a GCI): GCI_fine21 = 1.09 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.894 % at n=16 (x 1.25 = 1.12 %) |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.265 / 3 | 1.008 | 0.0241 % | not supported: p_obs = 0.265 is 0.088 times the formal order 3; max difference from the other levels 0.0242 % (4.850e-04 mm over all levels) | max difference from the other levels 0.0242 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.266 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.237 % at n=16 (x 1.25 = 0.296 %) |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) | 60 steps/cooling (0.0167), 120 steps/cooling (0.00833), 240 steps/cooling (0.00417) | 2, 2 | 1.98 / n/s | 1.493 | 0.0092 % | 0.0039 % (supported) | GCI_fine21 = 0.0039 % at 240 steps/cooling; at 120 steps/cooling: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0154 % |
| 05 (Chen, linear solids) | W step 3 viscoelastic, time step (n=12) | 60 steps/cooling (0.0167), 120 steps/cooling (0.00833), 240 steps/cooling (0.00417) | 2, 2 | 1.98 / n/s | 1.006 | 0.0073 % | 0.0031 % (supported) | GCI_fine21 = 0.0031 % at 240 steps/cooling; at 120 steps/cooling: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0122 % |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 | h=3 (3), h=1.5 (1.5), h=1 (1) | 1.5, 2 | 1.17 / 2 | 0.9453 | 0.511 % | not supported: oscillatory (e32/e21 = -2.01 < 0); max difference from the other levels 0.514 % (0.009763 ratio over all levels) | max difference from the other levels 0.514 % |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step3 | h=3 (3), h=1.5 (1.5), h=1 (1) | 1.5, 2 | 0.33 / 2 | 0.9081 | 0.664 % | not supported: oscillatory (e32/e21 = -0.921 < 0); p_obs = 0.33 is 0.16 times the formal order 2; max difference from the other levels 0.664 % (0.006328 ratio over all levels) | max difference from the other levels 0.664 % |
| 06 (Hu, nonlinear) | free step-5 D | h=40 (40), h=20 (20), h=10 (10), h=5 (5) | 2, 2 | 0.854 / 4 | 8963 | 0.00023 % | not supported: p_obs = 0.854 is 0.21 times the formal order 4; max difference from the other levels 0.0025 % (0.248 um over all levels) | max difference from the other levels 0.0025 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.00035 % at h=5, abs(f_rep - f_ext)/abs(f_ext) = 0.00051 % at h=10 (x 1.25 = 0.00064 %) |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=40 (40), h=20 (20), h=10 (10), h=5 (5) | 2, 2 | 4.52 / 4 | 4140 | 5.1e-05 % | 2.9e-06 % (supported) [below 1e-5 relative: at the solver / round-off floor, read as zero] | GCI_fine21 = 2.9e-06 % at h=5; at h=10: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 6.7e-05 % [below 1e-5 relative: at the solver / round-off floor, read as zero] |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=40 (40), h=20 (20), h=10 (10), h=5 (5) | 2, 2 | 1.99 / 4 | 2101 | 0.104 % | not supported: p_obs = 1.99 is 0.5 times the formal order 4; max difference from the other levels 0.65 % (15.81 um over all levels) | max difference from the other levels 0.65 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.0438 % at h=5, abs(f_rep - f_ext)/abs(f_ext) = 0.139 % at h=10 (x 1.25 = 0.174 %) |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=40 (40), h=20 (20), h=10 (10), h=5 (5) | 2, 2 | 0.918 / 4 | 2.136e+04 | 0.00012 % | not supported: p_obs = 0.918 is 0.23 times the formal order 4; max difference from the other levels 0.00074 % (0.184 um over all levels) | max difference from the other levels 0.00074 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.00017 % at h=5, abs(f_rep - f_ext)/abs(f_ext) = 0.00025 % at h=10 (x 1.25 = 0.00032 %) |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=40 (40), h=20 (20), h=10 (10), h=5 (5) | 2, 2 | 3.95 / 4 | 408.2 | 0.0054 % | not supported: oscillatory (e32/e21 = -0.0645 < 0); max difference from the other levels 0.0239 % (0.09775 um over all levels) | max difference from the other levels 0.0239 % |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=15 (15), h=10 (10), h=7.5 (7.5), h=5 (5) | 1.5, 1.33 | 0.127 / 4 | 1.304 | 0.122 % | not supported: oscillatory (e32/e21 = -1.04 < 0); p_obs = 0.127 is 0.032 times the formal order 4; max difference from the other levels 0.127 % (0.001701 mm over all levels) | max difference from the other levels 0.127 % |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=15 (15), h=10 (10), h=7.5 (7.5), h=5 (5) | 1.5, 1.33 | 0.0957 / 4 | 0.9221 | 0.105 % | not supported: oscillatory (e32/e21 = -1.03 < 0); p_obs = 0.0957 is 0.024 times the formal order 4; max difference from the other levels 0.108 % (0.001027 mm over all levels) | max difference from the other levels 0.108 % |
| 07 (Chen, nonlinear plate) | W step 2 viscoelastic | h=15 (15), h=10 (10), h=7.5 (7.5) | 1.33, 1.5 | 1.7 / 4 | 1.195 | 0.138 % | not supported: oscillatory (e32/e21 = -0.698 < 0); p_obs = 1.7 is 0.42 times the formal order 4; max difference from the other levels 0.138 % (0.001647 mm over all levels) | max difference from the other levels 0.138 % |
| 07 (Chen, nonlinear plate) | W step 3 viscoelastic | h=15 (15), h=10 (10), h=7.5 (7.5) | 1.33, 1.5 | 1.78 / 4 | 0.852 | 0.101 % | not supported: oscillatory (e32/e21 = -0.686 < 0); p_obs = 1.78 is 0.45 times the formal order 4; max difference from the other levels 0.101 % (8.584e-04 mm over all levels) | max difference from the other levels 0.101 % |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 2.21 / 3 | 0.1582 | 0.0008 % | 0.00069 % (supported) [below 1e-5 relative: at the solver / round-off floor, read as zero] | GCI_fine21 = 0.00069 % at n=24; at n=16: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0017 % [below 1e-5 relative: at the solver / round-off floor, read as zero] |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.677 / 3 | 1.336 | 0.032 % | not supported: p_obs = 0.677 is 0.23 times the formal order 3; max difference from the other levels 0.0556 % (0.001169 mm over all levels) | max difference from the other levels 0.0556 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.127 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.133 % at n=16 (x 1.25 = 0.167 %) |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=8 (10.3), n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.068 / 3 | 0.9542 | 0.0222 % | not supported: p_obs = 0.068 is 0.023 times the formal order 3; max difference from the other levels 0.0247 % (4.441e-04 mm over all levels) | max difference from the other levels 0.0247 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.995 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.812 % at n=16 (x 1.25 = 1.01 %) |
| 08 (Chen, nonlinear solid) | W step 1 viscoelastic | n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 2.45 / 3 | 0.1275 | 0.00048 % | 0.00035 % (supported) [below 1e-5 relative: at the solver / round-off floor, read as zero] | GCI_fine21 = 0.00035 % at n=24; at n=16: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.00096 % [below 1e-5 relative: at the solver / round-off floor, read as zero] |
| 08 (Chen, nonlinear solid) | W step 2 viscoelastic | n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.565 / 3 | 1.192 | 0.0374 % | not supported: p_obs = 0.565 is 0.19 times the formal order 3; max difference from the other levels 0.0374 % (8.287e-04 mm over all levels) | max difference from the other levels 0.0374 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.182 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.182 % at n=16 (x 1.25 = 0.228 %) |
| 08 (Chen, nonlinear solid) | W step 3 viscoelastic | n=12 (6.88), n=16 (5.16), n=24 (3.44) | 1.5, 1.33 | 0.187 / 3 | 0.8523 | 0.0246 % | not supported: p_obs = 0.187 is 0.062 times the formal order 3; max difference from the other levels 0.0246 % (3.676e-04 mm over all levels) | max difference from the other levels 0.0246 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.391 % at n=24, abs(f_rep - f_ext)/abs(f_ext) = 0.337 % at n=16 (x 1.25 = 0.421 %) |
| 09 (twin, TV1 at truth) | W at 25 C | N=8 (1.07), N=12 (0.68), N=16 (0.486) | 1.4, 1.57 | 0.973 / 3 | 44.55 | 0.954 % | not supported: p_obs = 0.973 is 0.32 times the formal order 3; max difference from the other levels 2.75 % (1.294 um over all levels) | max difference from the other levels 2.75 %; indicative only (p_obs, not a GCI): GCI_fine21 = 3.08 % at N=16, abs(f_rep - f_ext)/abs(f_ext) = 5.43 % at N=8 (x 1.25 = 6.79 %) |
| 09 (twin, TV1 at truth) | W at 100 C | N=8 (1.07), N=12 (0.68), N=16 (0.486) | 1.4, 1.57 | 0.933 / 3 | -5.069 | 10.9 % | not supported: p_obs = 0.933 is 0.31 times the formal order 3; max difference from the other levels 47 % (1.251 um over all levels) | max difference from the other levels 47 %; indicative only (p_obs, not a GCI): GCI_fine21 = 36.9 % at N=16, abs(f_rep - f_ext)/abs(f_ext) = 47.5 % at N=8 (x 1.25 = 59.4 %) |
| 09 (twin, TV1 at truth) | W at 150 C | N=8 (1.07), N=12 (0.68), N=16 (0.486) | 1.4, 1.57 | 0.917 / 3 | 28.55 | 1.43 % | not supported: p_obs = 0.917 is 0.31 times the formal order 3; max difference from the other levels 4.01 % (1.24 um over all levels) | max difference from the other levels 4.01 %; indicative only (p_obs, not a GCI): GCI_fine21 = 4.93 % at N=16, abs(f_rep - f_ext)/abs(f_ext) = 8.45 % at N=8 (x 1.25 = 10.6 %) |
| physicsnemo stage2 | PV, design centre | nq=8 (0.125), nq=12 (0.0833), nq=16 (0.0625), nq=24 (0.0417) | 1.5, 1.33 | 0.999 / 3 | 58.15 | 2.2 % | not supported: p_obs = 0.999 is 0.33 times the formal order 3; max difference from the other levels 4.59 % (4.883 um over all levels) | max difference from the other levels 4.59 %; indicative only (p_obs, not a GCI): GCI_fine21 = 5.49 % at nq=24, abs(f_rep - f_ext)/abs(f_ext) = 8.41 % at nq=12 (x 1.25 = 10.5 %) |
| physicsnemo stage2 | PV, design d1 | nq=8 (0.125), nq=12 (0.0833), nq=16 (0.0625), nq=24 (0.0417) | 1.5, 1.33 | 1.57 / 3 | 7.723 | 1.98 % | 2.78 % (supported) | GCI_fine21 = 2.78 % at nq=24; at nq=12: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 8.08 % |
| physicsnemo stage2 | PV, design d2 | nq=8 (0.125), nq=12 (0.0833), nq=16 (0.0625), nq=24 (0.0417) | 1.5, 1.33 | 1.01 / 3 | 146 | 2.21 % | not supported: p_obs = 1.01 is 0.34 times the formal order 3; max difference from the other levels 4.62 % (12.37 um over all levels) | max difference from the other levels 4.62 %; indicative only (p_obs, not a GCI): GCI_fine21 = 5.47 % at nq=24, abs(f_rep - f_ext)/abs(f_ext) = 8.42 % at nq=12 (x 1.25 = 10.5 %) |
| physicsnemo stage2 | PV, design d3 | nq=8 (0.125), nq=12 (0.0833), nq=16 (0.0625), nq=24 (0.0417) | 1.5, 1.33 | 0.997 / 3 | 23.89 | 2.15 % | not supported: p_obs = 0.997 is 0.33 times the formal order 3; max difference from the other levels 4.48 % (1.964 um over all levels) | max difference from the other levels 4.48 %; indicative only (p_obs, not a GCI): GCI_fine21 = 5.39 % at nq=24, abs(f_rep - f_ext)/abs(f_ext) = 8.25 % at nq=12 (x 1.25 = 10.3 %) |
| physicsnemo stage2 | PV, design opt | nq=8 (0.125), nq=12 (0.0833), nq=16 (0.0625), nq=24 (0.0417) | 1.5, 1.33 | 3.75 / 3 | 0.06552 | 2.35 % | not supported: not asymptotic: p_obs of the successive triplets runs 0.508 to 3.75; max difference from the other levels 10.7 % (0.01174 um over all levels) | max difference from the other levels 10.7 %; indicative only (p_obs, not a GCI): GCI_fine21 = 0.824 % at nq=24, abs(f_rep - f_ext)/abs(f_ext) = 8.8 % at nq=12 (x 1.25 = 11 %) |
| 11 (floor, section mesh) | living heat on the check period | level 1 (0.01), level 2 (0.005), level 3 (0.0025), level 4 (0.00125) | 2, 2 | 1.36 / 2 | 72.2 | 0.0314 % | 0.0251 % (supported) | GCI_fine21 = 0.0251 % at level 4; at level 3: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0644 % |
| 11 (floor, water cells) | living heat on the check period | N=8 (0.125), N=16 (0.0625), N=32 (0.0312), N=64 (0.0156) | 2, 2 | 0.979 / 1 | 72.73 | 0.338 % | 0.435 % (supported) | GCI_fine21 = 0.435 % at N=64 |
| 11 (floor, time step) | living heat on the check period | dt=10 min (10), dt=5 min (5), dt=2.5 min (2.5), dt=1.25 min (1.25) | 2, 2 | 0.983 / 1 | 72.55 | 0.11 % | 0.14 % (supported) | GCI_fine21 = 0.14 % at dt=1.25 min; at dt=2.5 min: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.277 % |
| 11 (floor, section mesh) | return temperature on the check period | level 1 (0.01), level 2 (0.005), level 3 (0.0025), level 4 (0.00125) | 2, 2 | 1.39 / 2 | 23.64 | 0.0051 % | 0.0039 % (supported) | GCI_fine21 = 0.0039 % at level 4; at level 3: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0103 % |
| 11 (floor, water cells) | return temperature on the check period | N=8 (0.125), N=16 (0.0625), N=32 (0.0312), N=64 (0.0156) | 2, 2 | 0.976 / 1 | 23.61 | 0.0568 % | 0.0734 % (supported) | GCI_fine21 = 0.0734 % at N=64 |
| 11 (floor, time step) | return temperature on the check period | dt=10 min (10), dt=5 min (5), dt=2.5 min (2.5), dt=1.25 min (1.25) | 2, 2 | 0.983 / 1 | 23.62 | 0.0142 % | 0.0182 % (supported) | GCI_fine21 = 0.0182 % at dt=1.25 min; at dt=2.5 min: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.036 % |
| 11 (floor, section mesh) | downward flux on the check period | level 1 (0.01), level 2 (0.005), level 3 (0.0025), level 4 (0.00125) | 2, 2 | 1.36 / 2 | 0.6515 | 0.0288 % | 0.023 % (supported) | GCI_fine21 = 0.023 % at level 4; at level 3: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.0591 % |
| 11 (floor, water cells) | downward flux on the check period | N=8 (0.125), N=16 (0.0625), N=32 (0.0312), N=64 (0.0156) | 2, 2 | 0.979 / 1 | 0.6555 | 0.28 % | 0.36 % (supported) | GCI_fine21 = 0.36 % at N=64 |
| 11 (floor, time step) | downward flux on the check period | dt=10 min (10), dt=5 min (5), dt=2.5 min (2.5), dt=1.25 min (1.25) | 2, 2 | 0.985 / 1 | 0.6547 | 0.112 % | 0.143 % (supported) | GCI_fine21 = 0.143 % at dt=1.25 min; at dt=2.5 min: 1.25 abs(f_rep - f_ext)/abs(f_ext) = 0.282 % |

### Eleven: bands at the primary settings added (level 3, N = 64, dt = 2.5 min)

| Quantity | section mesh (level 3) | water cells (N = 64) | time step (dt = 2.5 min) | sum | status |
|---|---|---|---|---|---|
| living heat | 0.0644 % | 0.434 % | 0.277 % | 0.775 % | all three supported |
| return temperature | 0.0103 % | 0.0735 % | 0.036 % | 0.12 % | all three supported |
| downward flux | 0.0591 % | 0.359 % | 0.282 % | 0.7 % | all three supported |

### Appendix A: every triplet (fine, medium, coarse), all numbers

| Campaign | Quantity | Triplet | r21 | r32 | e21 | e32 | e32/e21 | p | f_ext21 | e_a21 | e_ext21 | GCI_fine21 | GCI32/(r21^p GCI21) | Supported |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 03 (TV1) | W (final warpage, bottom face) | N=16, N=12, N=8 | 1.4 | 1.57 | 0.447 | 0.862 | 1.93 | 0.922 | 91.08 | 0.484 % | 1.35 % | 1.66 % | 0.995 | no: p_obs = 0.922 is 0.31 times the formal order 3 |
| 03 (TV1) | W (final warpage, bottom face) | N=24, N=16, N=12 | 1.52 | 1.4 | 0.363 | 0.447 | 1.23 | 1.13 | 91.34 | 0.395 % | 0.663 % | 0.823 % | 0.996 | no: p_obs = 1.13 is 0.38 times the formal order 3 |
| 03 (TV1) | W (final warpage, bottom face) | N=32, N=24, N=16 | 1.33 | 1.52 | 0.17 | 0.363 | 2.14 | 1.05 | 91.28 | 0.185 % | 0.542 % | 0.674 % | 0.998 | no: p_obs = 1.05 is 0.35 times the formal order 3 |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h25, h35.355, h50 | 1.27 | 1.45 | -0.287 | 0.0104 | -0.0361 | 31.9 | 1.266e+04 | 0.0023 % | 1.2e-06 % | 1.5e-06 % | 2.85e-07 | no: oscillatory (e32/e21 = -0.0361 < 0); refinement ratio below 1.3 (r21 = 1.27, r32 = 1.45); p_obs = 31.9 is 11 times the formal order 3 |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h17.678, h25, h35.355 | 1.23 | 1.27 | 0.0806 | -0.287 | -3.56 | 5.53 | 1.266e+04 | 0.00064 % | 0.0003 % | 0.00037 % | 0.898 | no: oscillatory (e32/e21 = -3.56 < 0); refinement ratio below 1.3 (r21 = 1.23, r32 = 1.27) |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h12.5, h17.678, h25 | 1.63 | 1.23 | -0.0377 | 0.0806 | -2.14 | 2.64 | 1.266e+04 | 0.0003 % | 0.00011 % | 0.00014 % | 2.13 | no: oscillatory (e32/e21 = -2.14 < 0); refinement ratio below 1.3 (r21 = 1.63, r32 = 1.23) |
| 05 (Chen, linear solids) | W step 2 elastic | n=16, n=12, n=8 | 1.33 | 1.5 | -3.08e-04 | -1.95e-04 | 0.634 | 3.69 | 1.76 | 0.0175 % | 0.0093 % | 0.0116 % | 0.12 | yes |
| 05 (Chen, linear solids) | W step 2 elastic | n=24, n=16, n=12 | 1.5 | 1.33 | -4.68e-04 | -3.08e-04 | 0.659 | 0.159 | 1.767 | 0.0266 % | 0.399 % | 0.5 % | 0.88 | no: p_obs = 0.159 is 0.053 times the formal order 3 |
| 05 (Chen, linear solids) | W step 2 elastic | n=32, n=24, n=16 | 1.33 | 1.5 | -2.77e-04 | -4.68e-04 | 1.69 | 0.524 | 1.762 | 0.0157 % | 0.0964 % | 0.121 % | 1 | no: p_obs = 0.524 is 0.17 times the formal order 3 |
| 05 (Chen, linear solids) | W step 3 elastic | n=16, n=12, n=8 | 1.33 | 1.5 | -1.51e-04 | -7.64e-05 | 0.506 | 4.81 | 1.159 | 0.013 % | 0.0044 % | 0.0055 % | 0.0629 | yes |
| 05 (Chen, linear solids) | W step 3 elastic | n=24, n=16, n=12 | 1.5 | 1.33 | -2.47e-04 | -1.51e-04 | 0.61 | 0.323 | 1.161 | 0.0214 % | 0.152 % | 0.191 % | 0.77 | no: p_obs = 0.323 is 0.11 times the formal order 3 |
| 05 (Chen, linear solids) | W step 3 elastic | n=32, n=24, n=16 | 1.33 | 1.5 | -1.66e-04 | -2.47e-04 | 1.49 | 0.162 | 1.163 | 0.0143 % | 0.299 % | 0.374 % | 1 | no: p_obs = 0.162 is 0.054 times the formal order 3 |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=16, n=12, n=8 | 1.33 | 1.5 | -3.18e-04 | -2.11e-04 | 0.662 | 3.48 | 1.493 | 0.0213 % | 0.0124 % | 0.0155 % | 0.135 | yes |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=24, n=16, n=12 | 1.5 | 1.33 | -4.67e-04 | -3.18e-04 | 0.681 | 0.087 | 1.506 | 0.0313 % | 0.863 % | 1.09 % | 0.932 | no: p_obs = 0.087 is 0.029 times the formal order 3 |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=16, n=12, n=8 | 1.33 | 1.5 | -1.52e-04 | -8.97e-05 | 0.589 | 4.05 | 1.006 | 0.0152 % | 0.0069 % | 0.0086 % | 0.0973 | yes |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=24, n=16, n=12 | 1.5 | 1.33 | -2.43e-04 | -1.52e-04 | 0.627 | 0.265 | 1.008 | 0.0241 % | 0.213 % | 0.266 % | 0.807 | no: p_obs = 0.265 is 0.088 times the formal order 3 |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) | 240 steps/cooling, 120 steps/cooling, 60 steps/cooling | 2 | 2 | -1.37e-04 | -5.41e-04 | 3.94 | 1.98 | 1.493 | 0.0092 % | 0.0031 % | 0.0039 % | 1 | yes |
| 05 (Chen, linear solids) | W step 3 viscoelastic, time step (n=12) | 240 steps/cooling, 120 steps/cooling, 60 steps/cooling | 2 | 2 | -7.35e-05 | -2.90e-04 | 3.95 | 1.98 | 1.006 | 0.0073 % | 0.0025 % | 0.0031 % | 1 | yes |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 | h=1, h=1.5, h=3 | 1.5 | 2 | 0.00487 | -0.00976 | -2.01 | 1.17 | 0.9453 | 0.511 % | 0.846 % | 1.05 % | 0.602 | no: oscillatory (e32/e21 = -2.01 < 0) |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step3 | h=1, h=1.5, h=3 | 1.5 | 2 | 0.00633 | -0.00583 | -0.921 | 0.33 | 0.9081 | 0.664 % | 4.87 % | 5.81 % | 0.446 | no: oscillatory (e32/e21 = -0.921 < 0); p_obs = 0.33 is 0.16 times the formal order 2 |
| 06 (Hu, nonlinear) | free step-5 D | h=10, h=20, h=40 | 2 | 2 | -0.037 | -0.191 | 5.16 | 2.37 | 8963 | 0.00041 % | 9.9e-05 % | 0.00012 % | 1 | yes |
| 06 (Hu, nonlinear) | free step-5 D | h=5, h=10, h=20 | 2 | 2 | -0.0205 | -0.037 | 1.81 | 0.854 | 8963 | 0.00023 % | 0.00028 % | 0.00035 % | 1 | no: p_obs = 0.854 is 0.21 times the formal order 4 |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=10, h=20, h=40 | 2 | 2 | -0.0488 | 0.247 | -5.07 | 2.34 | 4140 | 0.0012 % | 0.00029 % | 0.00036 % | 1 | no: oscillatory (e32/e21 = -5.07 < 0) |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=5, h=10, h=20 | 2 | 2 | -0.00212 | -0.0488 | 23 | 4.52 | 4140 | 5.1e-05 % | 2.3e-06 % | 2.9e-06 % | 1 | yes |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=10, h=20, h=40 | 2 | 2 | -8.63 | -5 | 0.579 | 0.789 | 2110 | 0.412 % | 0.562 % | 0.706 % | 0.336 | no: p_obs = 0.789 is 0.2 times the formal order 4 |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=5, h=10, h=20 | 2 | 2 | -2.18 | -8.63 | 3.96 | 1.99 | 2101 | 0.104 % | 0.0351 % | 0.0438 % | 1 | no: p_obs = 1.99 is 0.5 times the formal order 4 |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=10, h=20, h=40 | 2 | 2 | -0.0482 | -0.11 | 2.29 | 1.2 | 2.136e+04 | 0.00023 % | 0.00017 % | 0.00022 % | 1 | no: p_obs = 1.2 is 0.3 times the formal order 4 |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=5, h=10, h=20 | 2 | 2 | -0.0255 | -0.0482 | 1.89 | 0.918 | 2.136e+04 | 0.00012 % | 0.00013 % | 0.00017 % | 1 | no: p_obs = 0.918 is 0.23 times the formal order 4 |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=10, h=20, h=40 | 2 | 2 | 0.00142 | 0.0963 | 68 | 6.09 | 408.2 | 0.00035 % | 5.2e-06 % | 6.5e-06 % | 1 | yes |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=5, h=10, h=20 | 2 | 2 | -0.022 | 0.00142 | -0.0645 | 3.95 | 408.2 | 0.0054 % | 0.00037 % | 0.00046 % | 0.00416 | no: oscillatory (e32/e21 = -0.0645 < 0) |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=7.5, h=10, h=15 | 1.33 | 1.5 | -0.0017 | 0.00112 | -0.66 | 1.98 | 1.339 | 0.127 % | 0.165 % | 0.207 % | 0.233 | no: oscillatory (e32/e21 = -0.66 < 0); p_obs = 1.98 is 0.5 times the formal order 4 |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=5, h=7.5, h=10 | 1.5 | 1.33 | 0.00163 | -0.0017 | -1.04 | 0.127 | 1.304 | 0.122 % | 2.37 % | 2.9 % | 1.41 | no: oscillatory (e32/e21 = -1.04 < 0); p_obs = 0.127 is 0.032 times the formal order 4 |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=7.5, h=10, h=15 | 1.33 | 1.5 | -0.00103 | 7.33e-04 | -0.714 | 1.58 | 0.95 | 0.108 % | 0.187 % | 0.235 % | 0.29 | no: oscillatory (e32/e21 = -0.714 < 0); p_obs = 1.58 is 0.4 times the formal order 4 |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=5, h=7.5, h=10 | 1.5 | 1.33 | 9.94e-04 | -0.00103 | -1.03 | 0.0957 | 0.9221 | 0.105 % | 2.72 % | 3.32 % | 1.41 | no: oscillatory (e32/e21 = -1.03 < 0); p_obs = 0.0957 is 0.024 times the formal order 4 |
| 07 (Chen, nonlinear plate) | W step 2 viscoelastic | h=7.5, h=10, h=15 | 1.33 | 1.5 | -0.00165 | 0.00115 | -0.698 | 1.7 | 1.195 | 0.138 % | 0.219 % | 0.274 % | 0.273 | no: oscillatory (e32/e21 = -0.698 < 0); p_obs = 1.7 is 0.42 times the formal order 4 |
| 07 (Chen, nonlinear plate) | W step 3 viscoelastic | h=7.5, h=10, h=15 | 1.33 | 1.5 | -8.58e-04 | 5.89e-04 | -0.686 | 1.78 | 0.852 | 0.101 % | 0.15 % | 0.188 % | 0.26 | no: oscillatory (e32/e21 = -0.686 < 0); p_obs = 1.78 is 0.45 times the formal order 4 |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=16, n=12, n=8 | 1.33 | 1.5 | 1.91e-06 | 5.45e-06 | 2.85 | 2 | 0.1582 | 0.0012 % | 0.0016 % | 0.0019 % | 1 | yes |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=24, n=16, n=12 | 1.5 | 1.33 | 1.27e-06 | 1.91e-06 | 1.5 | 2.21 | 0.1582 | 0.0008 % | 0.00055 % | 0.00069 % | 1 | yes |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=16, n=12, n=8 | 1.33 | 1.5 | -3.83e-04 | -3.59e-04 | 0.937 | 1.83 | 1.335 | 0.0287 % | 0.0413 % | 0.0517 % | 0.348 | yes |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=24, n=16, n=12 | 1.5 | 1.33 | -4.27e-04 | -3.83e-04 | 0.896 | 0.677 | 1.336 | 0.032 % | 0.101 % | 0.127 % | 1 | no: p_obs = 0.677 is 0.23 times the formal order 3 |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=16, n=12, n=8 | 1.33 | 1.5 | -1.53e-04 | -8.05e-05 | 0.526 | 4.61 | 0.9466 | 0.0162 % | 0.0058 % | 0.0073 % | 0.0704 | yes |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=24, n=16, n=12 | 1.5 | 1.33 | -2.11e-04 | -1.53e-04 | 0.726 | 0.068 | 0.9542 | 0.0222 % | 0.789 % | 0.995 % | 1 | no: p_obs = 0.068 is 0.023 times the formal order 3 |
| 08 (Chen, nonlinear solid) | W step 1 viscoelastic | n=24, n=16, n=12 | 1.5 | 1.33 | 6.15e-07 | 1.00e-06 | 1.63 | 2.45 | 0.1275 | 0.00048 % | 0.00028 % | 0.00035 % | 1 | yes |
| 08 (Chen, nonlinear solid) | W step 2 viscoelastic | n=24, n=16, n=12 | 1.5 | 1.33 | -4.45e-04 | -3.84e-04 | 0.862 | 0.565 | 1.192 | 0.0374 % | 0.145 % | 0.182 % | 1 | no: p_obs = 0.565 is 0.19 times the formal order 3 |
| 08 (Chen, nonlinear solid) | W step 3 viscoelastic | n=24, n=16, n=12 | 1.5 | 1.33 | -2.09e-04 | -1.58e-04 | 0.757 | 0.187 | 0.8523 | 0.0246 % | 0.312 % | 0.391 % | 1 | no: p_obs = 0.187 is 0.062 times the formal order 3 |
| 09 (twin, TV1 at truth) | W at 25 C | N=16, N=12, N=8 | 1.4 | 1.57 | 0.436 | 0.858 | 1.97 | 0.973 | 44.55 | 0.954 % | 2.53 % | 3.08 % | 0.991 | no: p_obs = 0.973 is 0.32 times the formal order 3 |
| 09 (twin, TV1 at truth) | W at 100 C | N=16, N=12, N=8 | 1.4 | 1.57 | 0.426 | 0.825 | 1.94 | 0.933 | -5.069 | 10.9 % | 22.8 % | 36.9 % | 1.12 | no: p_obs = 0.933 is 0.31 times the formal order 3 |
| 09 (twin, TV1 at truth) | W at 150 C | N=16, N=12, N=8 | 1.4 | 1.57 | 0.424 | 0.816 | 1.93 | 0.917 | 28.55 | 1.43 % | 4.11 % | 4.93 % | 0.986 | no: p_obs = 0.917 is 0.31 times the formal order 3 |
| physicsnemo stage2 | PV, design centre | nq=16, nq=12, nq=8 | 1.33 | 1.5 | -1.22 | -2.44 | 1.99 | 0.992 | 58.19 | 2.24 % | 6.37 % | 8.5 % | 1.02 | no: p_obs = 0.992 is 0.33 times the formal order 3 |
| physicsnemo stage2 | PV, design centre | nq=24, nq=16, nq=12 | 1.5 | 1.33 | -1.22 | -1.22 | 1 | 0.999 | 58.15 | 2.2 % | 4.21 % | 5.49 % | 1.02 | no: p_obs = 0.999 is 0.33 times the formal order 3 |
| physicsnemo stage2 | PV, design d1 | nq=16, nq=12, nq=8 | 1.33 | 1.5 | -0.181 | -0.38 | 2.09 | 1.13 | 7.878 | 2.45 % | 6 % | 7.98 % | 1.03 | no: p_obs = 1.13 is 0.38 times the formal order 3 |
| physicsnemo stage2 | PV, design d1 | nq=24, nq=16, nq=12 | 1.5 | 1.33 | -0.15 | -0.181 | 1.21 | 1.57 | 7.723 | 1.98 % | 2.18 % | 2.78 % | 1.02 | yes |
| physicsnemo stage2 | PV, design d2 | nq=16, nq=12, nq=8 | 1.33 | 1.5 | -3.09 | -6.18 | 2 | 0.997 | 146.2 | 2.26 % | 6.37 % | 8.51 % | 1.02 | no: p_obs = 0.997 is 0.33 times the formal order 3 |
| physicsnemo stage2 | PV, design d2 | nq=24, nq=16, nq=12 | 1.5 | 1.33 | -3.09 | -3.09 | 1 | 1.01 | 146 | 2.21 % | 4.19 % | 5.47 % | 1.02 | no: p_obs = 1.01 is 0.34 times the formal order 3 |
| physicsnemo stage2 | PV, design d3 | nq=16, nq=12, nq=8 | 1.33 | 1.5 | -0.491 | -0.981 | 2 | 0.997 | 23.89 | 2.19 % | 6.19 % | 8.24 % | 1.02 | no: p_obs = 0.997 is 0.33 times the formal order 3 |
| physicsnemo stage2 | PV, design d3 | nq=24, nq=16, nq=12 | 1.5 | 1.33 | -0.492 | -0.491 | 0.999 | 0.997 | 23.89 | 2.15 % | 4.13 % | 5.39 % | 1.02 | no: p_obs = 0.997 is 0.33 times the formal order 3 |
| physicsnemo stage2 | PV, design opt | nq=16, nq=12, nq=8 | 1.33 | 1.5 | -0.0038 | -0.0064 | 1.68 | 0.508 | 0.08774 | 5.99 % | 27.6 % | 47.6 % | 1.06 | no: p_obs = 0.508 is 0.17 times the formal order 3 |
| physicsnemo stage2 | PV, design opt | nq=24, nq=16, nq=12 | 1.5 | 1.33 | -0.00153 | -0.0038 | 2.48 | 3.75 | 0.06552 | 2.35 % | 0.655 % | 0.824 % | 1.02 | no: not asymptotic: p_obs of the successive triplets runs 0.508 to 3.75 |
| 11 (floor, section mesh) | living heat on the check period | level 3, level 2, level 1 | 2 | 2 | 0.0583 | 0.113 | 1.94 | 0.956 | 72.17 | 0.0807 % | 0.0859 % | 0.107 % | 0.999 | no: p_obs = 0.956 is 0.48 times the formal order 2 |
| 11 (floor, section mesh) | living heat on the check period | level 4, level 3, level 2 | 2 | 2 | 0.0227 | 0.0583 | 2.57 | 1.36 | 72.2 | 0.0314 % | 0.0201 % | 0.0251 % | 1 | yes |
| 11 (floor, water cells) | living heat on the check period | N=32, N=16, N=8 | 2 | 2 | -0.483 | -0.939 | 1.94 | 0.959 | 72.75 | 0.669 % | 0.703 % | 0.885 % | 1.01 | yes |
| 11 (floor, water cells) | living heat on the check period | N=64, N=32, N=16 | 2 | 2 | -0.245 | -0.483 | 1.97 | 0.979 | 72.73 | 0.338 % | 0.347 % | 0.435 % | 1 | yes |
| 11 (floor, time step) | living heat on the check period | dt=2.5 min, dt=5 min, dt=10 min | 2 | 2 | -0.157 | -0.307 | 1.95 | 0.966 | 72.56 | 0.217 % | 0.227 % | 0.285 % | 1 | yes |
| 11 (floor, time step) | living heat on the check period | dt=1.25 min, dt=2.5 min, dt=5 min | 2 | 2 | -0.0795 | -0.157 | 1.98 | 0.983 | 72.55 | 0.11 % | 0.112 % | 0.14 % | 1 | yes |
| 11 (floor, section mesh) | return temperature on the check period | level 3, level 2, level 1 | 2 | 2 | -0.00316 | -0.00632 | 2 | 0.999 | 23.64 | 0.0134 % | 0.0134 % | 0.0167 % | 1 | no: p_obs = 0.999 is 0.5 times the formal order 2 |
| 11 (floor, section mesh) | return temperature on the check period | level 4, level 3, level 2 | 2 | 2 | -0.0012 | -0.00316 | 2.63 | 1.39 | 23.64 | 0.0051 % | 0.0031 % | 0.0039 % | 1 | yes |
| 11 (floor, water cells) | return temperature on the check period | N=32, N=16, N=8 | 2 | 2 | 0.0264 | 0.0511 | 1.94 | 0.954 | 23.61 | 0.112 % | 0.119 % | 0.149 % | 0.999 | yes |
| 11 (floor, water cells) | return temperature on the check period | N=64, N=32, N=16 | 2 | 2 | 0.0134 | 0.0264 | 1.97 | 0.976 | 23.61 | 0.0568 % | 0.0588 % | 0.0734 % | 0.999 | yes |
| 11 (floor, time step) | return temperature on the check period | dt=2.5 min, dt=5 min, dt=10 min | 2 | 2 | 0.00664 | 0.013 | 1.96 | 0.972 | 23.62 | 0.0281 % | 0.0292 % | 0.0365 % | 1 | yes |
| 11 (floor, time step) | return temperature on the check period | dt=1.25 min, dt=2.5 min, dt=5 min | 2 | 2 | 0.00336 | 0.00664 | 1.98 | 0.983 | 23.62 | 0.0142 % | 0.0146 % | 0.0182 % | 1 | yes |
| 11 (floor, section mesh) | downward flux on the check period | level 3, level 2, level 1 | 2 | 2 | 4.82e-04 | 9.67e-04 | 2.01 | 1 | 0.6513 | 0.0739 % | 0.0735 % | 0.0918 % | 0.999 | yes |
| 11 (floor, section mesh) | downward flux on the check period | level 4, level 3, level 2 | 2 | 2 | 1.88e-04 | 4.82e-04 | 2.56 | 1.36 | 0.6515 | 0.0288 % | 0.0184 % | 0.023 % | 1 | yes |
| 11 (floor, water cells) | downward flux on the check period | N=32, N=16, N=8 | 2 | 2 | -0.0036 | -0.007 | 1.94 | 0.958 | 0.6556 | 0.552 % | 0.582 % | 0.732 % | 1.01 | yes |
| 11 (floor, water cells) | downward flux on the check period | N=64, N=32, N=16 | 2 | 2 | -0.00183 | -0.0036 | 1.97 | 0.979 | 0.6555 | 0.28 % | 0.287 % | 0.36 % | 1 | yes |
| 11 (floor, time step) | downward flux on the check period | dt=2.5 min, dt=5 min, dt=10 min | 2 | 2 | -0.00145 | -0.00283 | 1.96 | 0.969 | 0.6548 | 0.221 % | 0.231 % | 0.289 % | 1 | yes |
| 11 (floor, time step) | downward flux on the check period | dt=1.25 min, dt=2.5 min, dt=5 min | 2 | 2 | -7.31e-04 | -0.00145 | 1.98 | 0.985 | 0.6547 | 0.112 % | 0.114 % | 0.143 % | 1 | yes |

### Appendix B: level values and where each number is stored

| Campaign | Quantity | Level | h | Value | Source (file::key) |
|---|---|---|---|---|---|
| 03 (TV1) | W (final warpage, bottom face) | N=8 | 1.067 | 93.617906 | 03/mesh-study-a.json::runs/1/W ; h: 03/mesh-study-a.json::runs[1]/h_max_xy |
| 03 (TV1) | W (final warpage, bottom face) | N=12 | 0.68 | 92.756111 | 03/mesh-study-a.json::runs/2/W ; h: 03/mesh-study-a.json::runs[2]/h_max_xy |
| 03 (TV1) | W (final warpage, bottom face) | N=16 | 0.4857 | 92.309349 | 03/mesh-study-a.json::runs/3/W ; h: 03/mesh-study-a.json::runs[3]/h_max_xy |
| 03 (TV1) | W (final warpage, bottom face) | N=24 | 0.32 | 91.945873 | 03/first-run/mesh-study-a.json::runs/5/W ; h: 03/first-run/mesh-study-a.json::runs[5]/h_max_xy |
| 03 (TV1) | W (final warpage, bottom face) | N=32 | 0.2412 | 91.775771 | 03/first-run/mesh-study-b.json::runs/0/W ; h: 03/first-run/mesh-study-b.json::runs[0]/h_max_xy |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h50 | 56.98 | 12661.636 | 04/runs/P-h50.json::steps/5/D ; h: 04/runs/P-h50.json::meta/mesh/max_cell_xy |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h35.355 | 39.4 | 12661.625 | 04/runs/P-h35.355.json::steps/5/D ; h: 04/runs/P-h35.355.json::meta/mesh/max_cell_xy |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h25 | 31.1 | 12661.912 | 04/runs/P-h25.json::steps/5/D ; h: 04/runs/P-h25.json::meta/mesh/max_cell_xy |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h17.678 | 25.3 | 12661.832 | 04/runs/P-h17.678.json::steps/5/D ; h: 04/runs/P-h17.678.json::meta/mesh/max_cell_xy |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) | h12.5 | 15.55 | 12661.87 | 04/runs/P-h12.5.json::steps/5/D ; h: 04/runs/P-h12.5.json::meta/mesh/max_cell_xy |
| 05 (Chen, linear solids) | W step 2 elastic | n=8 | 10.31 | 1.7590911 | 05/runs/P-el-n8.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-el-n8.json::meta/a |
| 05 (Chen, linear solids) | W step 2 elastic | n=12 | 6.875 | 1.7592866 | 05/runs/P-el-n12.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-el-n12.json::meta/a |
| 05 (Chen, linear solids) | W step 2 elastic | n=16 | 5.156 | 1.759595 | 05/runs/P-el-n16.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-el-n16.json::meta/a |
| 05 (Chen, linear solids) | W step 2 elastic | n=24 | 3.438 | 1.7600629 | 05/runs/P-el-n24.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-el-n24.json::meta/a |
| 05 (Chen, linear solids) | W step 2 elastic | n=32 | 2.578 | 1.7603394 | 05/runs/P-el-n32.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-el-n32.json::meta/a |
| 05 (Chen, linear solids) | W step 3 elastic | n=8 | 10.31 | 1.1584961 | 05/runs/P-el-n8.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-el-n8.json::meta/a |
| 05 (Chen, linear solids) | W step 3 elastic | n=12 | 6.875 | 1.1585726 | 05/runs/P-el-n12.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-el-n12.json::meta/a |
| 05 (Chen, linear solids) | W step 3 elastic | n=16 | 5.156 | 1.1587236 | 05/runs/P-el-n16.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-el-n16.json::meta/a |
| 05 (Chen, linear solids) | W step 3 elastic | n=24 | 3.438 | 1.1589711 | 05/runs/P-el-n24.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-el-n24.json::meta/a |
| 05 (Chen, linear solids) | W step 3 elastic | n=32 | 2.578 | 1.1591371 | 05/runs/P-el-n32.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-el-n32.json::meta/a |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=8 | 10.31 | 1.4921989 | 05/runs/P-ve-n8.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-ve-n8.json::meta/a |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=12 | 6.875 | 1.4924095 | 05/runs/P-ve-n12.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-ve-n12.json::meta/a |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=16 | 5.156 | 1.4927276 | 05/runs/P-ve-n16.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-ve-n16.json::meta/a |
| 05 (Chen, linear solids) | W step 2 viscoelastic | n=24 | 3.438 | 1.4931945 | 05/runs/P-ve-n24.json::records/step2/ptp ; h = meta.a/n, a from 05/runs/P-ve-n24.json::meta/a |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=8 | 10.31 | 1.0055438 | 05/runs/P-ve-n8.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-ve-n8.json::meta/a |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=12 | 6.875 | 1.0056335 | 05/runs/P-ve-n12.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-ve-n12.json::meta/a |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=16 | 5.156 | 1.0057859 | 05/runs/P-ve-n16.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-ve-n16.json::meta/a |
| 05 (Chen, linear solids) | W step 3 viscoelastic | n=24 | 3.438 | 1.0060288 | 05/runs/P-ve-n24.json::records/step3/ptp ; h = meta.a/n, a from 05/runs/P-ve-n24.json::meta/a |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) | 60 steps/cooling | 0.01667 | 1.4918686 | 05/runs/P-ve-n12-c60.json::records/step2/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12-c60.json::ncool |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) | 120 steps/cooling | 0.008333 | 1.4924095 | 05/runs/P-ve-n12.json::records/step2/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12.json::ncool |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) | 240 steps/cooling | 0.004167 | 1.4925467 | 05/runs/P-ve-n12-c240.json::records/step2/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12-c240.json::ncool |
| 05 (Chen, linear solids) | W step 3 viscoelastic, time step (n=12) | 60 steps/cooling | 0.01667 | 1.0053432 | 05/runs/P-ve-n12-c60.json::records/step3/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12-c60.json::ncool |
| 05 (Chen, linear solids) | W step 3 viscoelastic, time step (n=12) | 120 steps/cooling | 0.008333 | 1.0056335 | 05/runs/P-ve-n12.json::records/step3/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12.json::ncool |
| 05 (Chen, linear solids) | W step 3 viscoelastic, time step (n=12) | 240 steps/cooling | 0.004167 | 1.0057071 | 05/runs/P-ve-n12-c240.json::records/step3/ptp ; h = 1/ncool, ncool from 05/runs/P-ve-n12-c240.json::ncool |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 | h=3 | 3 | 0.94842783 | 05/patch-h3.json::ratio_homog_over_resolved/step2/centre_pkg ; h: 05/patch-h3.json::h |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 | h=1.5 | 1.5 | 0.95819078 | 05/patch-h1.5.json::ratio_homog_over_resolved/step2/centre_pkg ; h: 05/patch-h1.5.json::h |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 | h=1 | 1 | 0.95332403 | 05/patch-h1.0.json::ratio_homog_over_resolved/step2/centre_pkg ; h: 05/patch-h1.0.json::h |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step3 | h=3 | 3 | 0.95286842 | 05/patch-h3.json::ratio_homog_over_resolved/step3/centre_pkg ; h: 05/patch-h3.json::h |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step3 | h=1.5 | 1.5 | 0.95869817 | 05/patch-h1.5.json::ratio_homog_over_resolved/step3/centre_pkg ; h: 05/patch-h1.5.json::h |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step3 | h=1 | 1 | 0.95237051 | 05/patch-h1.0.json::ratio_homog_over_resolved/step3/centre_pkg ; h: 05/patch-h1.0.json::h |
| 06 (Hu, nonlinear) | free step-5 D | h=40 | 40 | 8962.4623 | 06/nl-q-h40.json::stages/step5/D ; h = file name tag |
| 06 (Hu, nonlinear) | free step-5 D | h=20 | 20 | 8962.6529 | 06/nl-q-h20.json::stages/step5/D ; h = file name tag |
| 06 (Hu, nonlinear) | free step-5 D | h=10 | 10 | 8962.6899 | 06/nl-q-h10.json::stages/step5/D ; h = file name tag |
| 06 (Hu, nonlinear) | free step-5 D | h=5 | 5 | 8962.7103 | 06/nl-q-h5.json::stages/step5/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=40 | 40 | 4140.047 | 06/nl-q-h40.json::supports/5/flat-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=20 | 20 | 4139.7998 | 06/nl-q-h20.json::supports/5/flat-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=10 | 10 | 4139.8486 | 06/nl-q-h10.json::supports/5/flat-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-up step-5 D | h=5 | 5 | 4139.8507 | 06/nl-q-h5.json::supports/5/flat-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=40 | 40 | 2084.3156 | 06/nl-q-h40.json::supports/5/flat-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=20 | 20 | 2089.3107 | 06/nl-q-h20.json::supports/5/flat-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=10 | 10 | 2097.9443 | 06/nl-q-h10.json::supports/5/flat-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | flat-down step-5 D | h=5 | 5 | 2100.1244 | 06/nl-q-h5.json::supports/5/flat-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=40 | 40 | 21356.257 | 06/nl-q-h40.json::supports/5/pins-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=20 | 20 | 21356.367 | 06/nl-q-h20.json::supports/5/pins-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=10 | 10 | 21356.416 | 06/nl-q-h10.json::supports/5/pins-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-up step-5 D | h=5 | 5 | 21356.441 | 06/nl-q-h5.json::supports/5/pins-up/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=40 | 40 | 408.25255 | 06/nl-q-h40.json::supports/5/pins-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=20 | 20 | 408.15622 | 06/nl-q-h20.json::supports/5/pins-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=10 | 10 | 408.1548 | 06/nl-q-h10.json::supports/5/pins-down/D ; h = file name tag |
| 06 (Hu, nonlinear) | pins-down step-5 D | h=5 | 5 | 408.17677 | 06/nl-q-h5.json::supports/5/pins-down/D ; h = file name tag |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=15 | 15 | 1.3364739 | 07/runs/nl-el-h15.json::records/step2/W ; h: 07/runs/nl-el-h15.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=10 | 10 | 1.335351 | 07/runs/nl-el-h10.json::records/step2/W ; h: 07/runs/nl-el-h10.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=7.5 | 7.5 | 1.3370518 | 07/runs/nl-el-h7.5.json::records/step2/W ; h: 07/runs/nl-el-h7.5.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 elastic | h=5 | 5 | 1.3354237 | 07/runs/nl-el-h5.json::records/step2/W ; h: 07/runs/nl-el-h5.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=15 | 15 | 0.94795013 | 07/runs/nl-el-h15.json::records/step3/W ; h: 07/runs/nl-el-h15.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=10 | 10 | 0.94721702 | 07/runs/nl-el-h10.json::records/step3/W ; h: 07/runs/nl-el-h10.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=7.5 | 7.5 | 0.94824434 | 07/runs/nl-el-h7.5.json::records/step3/W ; h: 07/runs/nl-el-h7.5.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 elastic | h=5 | 5 | 0.94725044 | 07/runs/nl-el-h5.json::records/step3/W ; h: 07/runs/nl-el-h5.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 viscoelastic | h=15 | 15 | 1.191762 | 07/runs/nl-ve-h15.json::records/step2/W ; h: 07/runs/nl-ve-h15.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 viscoelastic | h=10 | 10 | 1.190613 | 07/runs/nl-ve-h10.json::records/step2/W ; h: 07/runs/nl-ve-h10.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 2 viscoelastic | h=7.5 | 7.5 | 1.1922597 | 07/runs/nl-ve-h7.5.json::records/step2/W ; h: 07/runs/nl-ve-h7.5.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 viscoelastic | h=15 | 15 | 0.85043888 | 07/runs/nl-ve-h15.json::records/step3/W ; h: 07/runs/nl-ve-h15.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 viscoelastic | h=10 | 10 | 0.84984979 | 07/runs/nl-ve-h10.json::records/step3/W ; h: 07/runs/nl-ve-h10.json::meta/h |
| 07 (Chen, nonlinear plate) | W step 3 viscoelastic | h=7.5 | 7.5 | 0.85070819 | 07/runs/nl-ve-h7.5.json::records/step3/W ; h: 07/runs/nl-ve-h7.5.json::meta/h |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=8 | 10.31 | 0.1581867 | 08/runs/S-el-n8.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-el-n8.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=12 | 6.875 | 0.15818125 | 08/runs/S-el-n12.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-el-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=16 | 5.156 | 0.15817934 | 08/runs/S-el-n16.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-el-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 elastic | n=24 | 3.438 | 0.15817807 | 08/runs/S-el-n24.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-el-n24.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=8 | 10.31 | 1.3334413 | 08/runs/S-el-n8.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-el-n8.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=12 | 6.875 | 1.3338001 | 08/runs/S-el-n12.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-el-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=16 | 5.156 | 1.334183 | 08/runs/S-el-n16.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-el-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 elastic | n=24 | 3.438 | 1.3346105 | 08/runs/S-el-n24.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-el-n24.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=8 | 10.31 | 0.94626231 | 08/runs/S-el-n8.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-el-n8.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=12 | 6.875 | 0.94634277 | 08/runs/S-el-n12.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-el-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=16 | 5.156 | 0.94649577 | 08/runs/S-el-n16.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-el-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 elastic | n=24 | 3.438 | 0.94670639 | 08/runs/S-el-n24.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-el-n24.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 viscoelastic | n=12 | 6.875 | 0.12749513 | 08/runs/S-ve-n12.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-ve-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 viscoelastic | n=16 | 5.156 | 0.12749413 | 08/runs/S-ve-n16.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-ve-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 1 viscoelastic | n=24 | 3.438 | 0.12749351 | 08/runs/S-ve-n24.json::records/step1/W ; h = meta.a/n, a from 08/runs/S-ve-n24.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 viscoelastic | n=12 | 6.875 | 1.1896705 | 08/runs/S-ve-n12.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-ve-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 viscoelastic | n=16 | 5.156 | 1.1900541 | 08/runs/S-ve-n16.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-ve-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 2 viscoelastic | n=24 | 3.438 | 1.1904992 | 08/runs/S-ve-n24.json::records/step2/W ; h = meta.a/n, a from 08/runs/S-ve-n24.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 viscoelastic | n=12 | 6.875 | 0.84923257 | 08/runs/S-ve-n12.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-ve-n12.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 viscoelastic | n=16 | 5.156 | 0.84939091 | 08/runs/S-ve-n16.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-ve-n16.json::meta/a |
| 08 (Chen, nonlinear solid) | W step 3 viscoelastic | n=24 | 3.438 | 0.84960012 | 08/runs/S-ve-n24.json::records/step3/W ; h = meta.a/n, a from 08/runs/S-ve-n24.json::meta/a |
| 09 (twin, TV1 at truth) | W at 25 C | N=8 | 1.067 | 46.973253 | 09/runs/lad-mesh-n8.json::rows/0/W ; h: 03/mesh-study-a.json::runs[1]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 25 C | N=12 | 0.68 | 46.115483 | 09/runs/lad-mesh-n12.json::rows/0/W ; h: 03/mesh-study-a.json::runs[2]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 25 C | N=16 | 0.4857 | 45.679728 | 09/runs/lad-mesh-n16.json::rows/0/W ; h: 03/mesh-study-a.json::runs[3]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 100 C | N=8 | 1.067 | -2.6618628 | 09/runs/lad-mesh-n8.json::rows/1/W ; h: 03/mesh-study-a.json::runs[1]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 100 C | N=12 | 0.68 | -3.4871248 | 09/runs/lad-mesh-n12.json::rows/1/W ; h: 03/mesh-study-a.json::runs[2]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 100 C | N=16 | 0.4857 | -3.9131173 | 09/runs/lad-mesh-n16.json::rows/1/W ; h: 03/mesh-study-a.json::runs[3]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 150 C | N=8 | 1.067 | 30.961843 | 09/runs/lad-mesh-n8.json::rows/2/W ; h: 03/mesh-study-a.json::runs[1]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 150 C | N=12 | 0.68 | 30.145506 | 09/runs/lad-mesh-n12.json::rows/2/W ; h: 03/mesh-study-a.json::runs[2]/h_max_xy |
| 09 (twin, TV1 at truth) | W at 150 C | N=16 | 0.4857 | 29.72153 | 09/runs/lad-mesh-n16.json::rows/2/W ; h: 03/mesh-study-a.json::runs[3]/h_max_xy |
| physicsnemo stage2 | PV, design centre | nq=8 | 0.125 | 50.821983 | physicsnemo/stage2/runs/lad-mesh-8.json::cases/centre/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design centre | nq=12 | 0.08333 | 53.259829 | physicsnemo/stage2/runs/lad-mesh-12.json::cases/centre/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design centre | nq=16 | 0.0625 | 54.482396 | physicsnemo/stage2/runs/lad-mesh-16.json::cases/centre/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design centre | nq=24 | 0.04167 | 55.705178 | physicsnemo/stage2/runs/lad-mesh-24.json::cases/centre/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d1 | nq=8 | 0.125 | 6.8441922 | physicsnemo/stage2/runs/lad-mesh-8.json::cases/d1/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d1 | nq=12 | 0.08333 | 7.223866 | physicsnemo/stage2/runs/lad-mesh-12.json::cases/d1/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d1 | nq=16 | 0.0625 | 7.405266 | physicsnemo/stage2/runs/lad-mesh-16.json::cases/d1/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d1 | nq=24 | 0.04167 | 7.5548564 | physicsnemo/stage2/runs/lad-mesh-24.json::cases/d1/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d2 | nq=8 | 0.125 | 127.56527 | physicsnemo/stage2/runs/lad-mesh-8.json::cases/d2/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d2 | nq=12 | 0.08333 | 133.74959 | physicsnemo/stage2/runs/lad-mesh-12.json::cases/d2/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d2 | nq=16 | 0.0625 | 136.84453 | physicsnemo/stage2/runs/lad-mesh-16.json::cases/d2/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d2 | nq=24 | 0.04167 | 139.93155 | physicsnemo/stage2/runs/lad-mesh-24.json::cases/d2/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d3 | nq=8 | 0.125 | 20.941967 | physicsnemo/stage2/runs/lad-mesh-8.json::cases/d3/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d3 | nq=12 | 0.08333 | 21.923351 | physicsnemo/stage2/runs/lad-mesh-12.json::cases/d3/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d3 | nq=16 | 0.0625 | 22.414486 | physicsnemo/stage2/runs/lad-mesh-16.json::cases/d3/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design d3 | nq=24 | 0.04167 | 22.906192 | physicsnemo/stage2/runs/lad-mesh-24.json::cases/d3/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design opt | nq=8 | 0.125 | 0.053355067 | physicsnemo/stage2/runs/lad-mesh-8.json::cases/opt/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design opt | nq=12 | 0.08333 | 0.05975536 | physicsnemo/stage2/runs/lad-mesh-12.json::cases/opt/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design opt | nq=16 | 0.0625 | 0.063560066 | physicsnemo/stage2/runs/lad-mesh-16.json::cases/opt/pv_um ; h = 1/nq |
| physicsnemo stage2 | PV, design opt | nq=24 | 0.04167 | 0.065092351 | physicsnemo/stage2/runs/lad-mesh-24.json::cases/opt/pv_um ; h = 1/nq |
| 11 (floor, section mesh) | living heat on the check period | level 1 | 0.01 | 72.404631 | 11/runs/ladder.json::mesh/rows[0]/heat ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | living heat on the check period | level 2 | 0.005 | 72.291599 | 11/runs/ladder.json::mesh/rows[1]/heat ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | living heat on the check period | level 3 | 0.0025 | 72.233327 | 11/runs/ladder.json::mesh/rows[2]/heat ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | living heat on the check period | level 4 | 0.00125 | 72.210618 | 11/runs/ladder.json::mesh/rows[3]/heat ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, water cells) | living heat on the check period | N=8 | 0.125 | 70.811678 | 11/runs/ladder.json::cells/rows[0]/heat ; h = 1/N |
| 11 (floor, water cells) | living heat on the check period | N=16 | 0.0625 | 71.750396 | 11/runs/ladder.json::cells/rows[1]/heat ; h = 1/N |
| 11 (floor, water cells) | living heat on the check period | N=32 | 0.03125 | 72.233327 | 11/runs/ladder.json::cells/rows[2]/heat ; h = 1/N |
| 11 (floor, water cells) | living heat on the check period | N=64 | 0.01562 | 72.478336 | 11/runs/ladder.json::cells/rows[3]/heat ; h = 1/N |
| 11 (floor, time step) | living heat on the check period | dt=10 min | 10 | 71.926508 | 11/runs/ladder.json::dt/rows[0]/heat ; h = dt_min |
| 11 (floor, time step) | living heat on the check period | dt=5 min | 5 | 72.233327 | 11/runs/ladder.json::dt/rows[1]/heat ; h = dt_min |
| 11 (floor, time step) | living heat on the check period | dt=2.5 min | 2.5 | 72.390401 | 11/runs/ladder.json::dt/rows[2]/heat ; h = dt_min |
| 11 (floor, time step) | living heat on the check period | dt=1.25 min | 1.25 | 72.469864 | 11/runs/ladder.json::dt/rows[3]/heat ; h = dt_min |
| 11 (floor, section mesh) | return temperature on the check period | level 1 | 0.01 | 23.62479 | 11/runs/ladder.json::mesh/rows[0]/Tret ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | return temperature on the check period | level 2 | 0.005 | 23.631105 | 11/runs/ladder.json::mesh/rows[1]/Tret ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | return temperature on the check period | level 3 | 0.0025 | 23.634265 | 11/runs/ladder.json::mesh/rows[2]/Tret ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | return temperature on the check period | level 4 | 0.00125 | 23.635468 | 11/runs/ladder.json::mesh/rows[3]/Tret ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, water cells) | return temperature on the check period | N=8 | 0.125 | 23.711741 | 11/runs/ladder.json::cells/rows[0]/Tret ; h = 1/N |
| 11 (floor, water cells) | return temperature on the check period | N=16 | 0.0625 | 23.660648 | 11/runs/ladder.json::cells/rows[1]/Tret ; h = 1/N |
| 11 (floor, water cells) | return temperature on the check period | N=32 | 0.03125 | 23.634265 | 11/runs/ladder.json::cells/rows[2]/Tret ; h = 1/N |
| 11 (floor, water cells) | return temperature on the check period | N=64 | 0.01562 | 23.620852 | 11/runs/ladder.json::cells/rows[3]/Tret ; h = 1/N |
| 11 (floor, time step) | return temperature on the check period | dt=10 min | 10 | 23.647285 | 11/runs/ladder.json::dt/rows[0]/Tret ; h = dt_min |
| 11 (floor, time step) | return temperature on the check period | dt=5 min | 5 | 23.634265 | 11/runs/ladder.json::dt/rows[1]/Tret ; h = dt_min |
| 11 (floor, time step) | return temperature on the check period | dt=2.5 min | 2.5 | 23.627627 | 11/runs/ladder.json::dt/rows[2]/Tret ; h = dt_min |
| 11 (floor, time step) | return temperature on the check period | dt=1.25 min | 1.25 | 23.624268 | 11/runs/ladder.json::dt/rows[3]/Tret ; h = dt_min |
| 11 (floor, section mesh) | downward flux on the check period | level 1 | 0.01 | 0.65324562 | 11/runs/ladder.json::mesh/rows[0]/qdown ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | downward flux on the check period | level 2 | 0.005 | 0.65227877 | 11/runs/ladder.json::mesh/rows[1]/qdown ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | downward flux on the check period | level 3 | 0.0025 | 0.65179701 | 11/runs/ladder.json::mesh/rows[2]/qdown ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, section mesh) | downward flux on the check period | level 4 | 0.00125 | 0.65160914 | 11/runs/ladder.json::mesh/rows[3]/qdown ; h = hmax of scripts/floor_core.py lines 145-148 |
| 11 (floor, water cells) | downward flux on the check period | N=8 | 0.125 | 0.64120002 | 11/runs/ladder.json::cells/rows[0]/qdown ; h = 1/N |
| 11 (floor, water cells) | downward flux on the check period | N=16 | 0.0625 | 0.64819634 | 11/runs/ladder.json::cells/rows[1]/qdown ; h = 1/N |
| 11 (floor, water cells) | downward flux on the check period | N=32 | 0.03125 | 0.65179701 | 11/runs/ladder.json::cells/rows[2]/qdown ; h = 1/N |
| 11 (floor, water cells) | downward flux on the check period | N=64 | 0.01562 | 0.65362408 | 11/runs/ladder.json::cells/rows[3]/qdown ; h = 1/N |
| 11 (floor, time step) | downward flux on the check period | dt=10 min | 10 | 0.64896588 | 11/runs/ladder.json::dt/rows[0]/qdown ; h = dt_min |
| 11 (floor, time step) | downward flux on the check period | dt=5 min | 5 | 0.65179701 | 11/runs/ladder.json::dt/rows[1]/qdown ; h = dt_min |
| 11 (floor, time step) | downward flux on the check period | dt=2.5 min | 2.5 | 0.65324305 | 11/runs/ladder.json::dt/rows[2]/qdown ; h = dt_min |
| 11 (floor, time step) | downward flux on the check period | dt=1.25 min | 1.25 | 0.65397376 | 11/runs/ladder.json::dt/rows[3]/qdown ; h = dt_min |

### Appendix C: representative size and formal order per study

| Campaign | Quantity | h definition | Formal order p and why | Reporting level |
|---|---|---|---|---|
| 03 (TV1) | W (final warpage, bottom face) (and siblings) | maximum in-plane cell size h_max_xy of the graded aligned mesh, as in 03 (mm) | 3: Q2 hexahedra: nodal displacement O(h^3) for a smooth solution (L2/max rate); die-edge and free-edge singularities lower it (03-cheng2023-warp.md line 211-212) | N=12; Reported N = 12 for gradients and calibration (03-cheng2023-warp.md line 477); headline 92.76 um (line 21). |
| 04 (Hu, linear P) | step-5 D (diagonal deflection) (and siblings) | largest in-plane cell meta.mesh.max_cell_xy (mm) | 3: Q2 hexahedra, displacement; the free panel bends nearly uniformly (04-hu2026-foplp.md line 232-233) | h12.5; Reporting mesh h = 12.5 mm (04-hu2026-foplp.md line 164). |
| 05 (Chen, linear solids) | W step 2 elastic (and siblings) | h = a/n, a = 82.5 mm the inner square side, n elements along it (mm) | 3: Q2 hexahedra, displacement; free-edge layer and the stepped package boundary slow it (05-chen2022-fowlp.md line 258-262) | n=16; Reporting n = 16 (05-chen2022-fowlp.md line 251, bold). |
| 05 (Chen, linear solids) | W step 2 viscoelastic, time step (n=12) (and siblings) | h = 1/(steps per cooling), unit-free | not stated: formal order of the viscoelastic recursive update not stated in the stored reports, so no comparison | 120 steps/cooling; Reporting 120 steps per cooling (05-chen2022-fowlp.md line 270, 'against 120'). |
| 05 (Chen, patch) | curvature ratio homogenised/resolved, step2 (and siblings) | nominal in-plane cell size meta h (mm); graded meshes are not nested (05-chen2022-fowlp.md, line 237-238) | 2: curvature fitted from Q2 displacements: one order below the displacement, 2 | h=1; Elastic h = 3 / 1.5 / 1 mm, bold at h = 1 mm (05-chen2022-fowlp.md line 231). |
| 06 (Hu, nonlinear) | free step-5 D (and siblings) | nominal cell size h (mm) | 4: Bogner-Fox-Schmit C1 bicubic plate elements: displacement O(h^4) (06-hu-nonlinear.md line 261); h = 40 mm ran before the snap-through handling (line 255) | h=10; Reporting h = 10 mm (06-hu-nonlinear.md line 258). h = 5 mm computed the supports at step 5 only. |
| 07 (Chen, nonlinear plate) | W step 2 elastic (and siblings) | nominal cell size meta.h (mm) | 4: Bogner-Fox-Schmit C1 plate; the cut circle meets each grid differently (07-chen-nonlinear.md line 177), so the effective order is lower than 4 | h=7.5; Reporting h = 7.5 mm (07-chen-nonlinear.md line 173, bold row). |
| 08 (Chen, nonlinear solid) | W step 1 elastic (and siblings) | h = a/n, a = 82.5 mm, n elements along the inner square (mm) | 3: Q2 hexahedra, displacement (08-chen-nl-solid.md line 3) | n=16; Reporting n = 16 (08-chen-nl-solid.md line 155, 'The decision stays on n = 16'). |
| 09 (twin, TV1 at truth) | W at 25 C (and siblings) | 03's h_max_xy of the aligned meshes, as 09 itself used (09-twin-calibration.md line 122) (mm) | 3: Q2 hexahedra as 03; same die-edge limit (09-twin-calibration.md line 122) | N=8; Calibration and counts run at N = 8 (09-twin-calibration.md line 3 and line 123-124); N = 24 not run (line 122). |
| physicsnemo stage2 | PV, design centre (and siblings) | h = 1/nq, nq = quarter elements per side (relative; only the ratios matter) | 3: Q2 hexahedra of the stage1-style FEM (physicsnemo/stage1/fem.py line 49: ElementHex2), displacement-based PV | nq=12; Truth mesh nq = 12 (physicsnemo/stage2/report.md line 95, 'The truth mesh (12)'). |
| 11 (floor, section mesh) | living heat on the check period (and siblings) | hmax of the section mesh (m), floor_core.py:145-148; each level halves it | 2: P1 temperature: functionals of the solution converge at twice the energy rate, 2, for a smooth problem; the pipe line source is not smooth (11-protocol.md line 225-226: observed 1.36) | level 3; Ladder baseline level 3, N = 32, dt = 5 min (floor_ladder.py line 4); protocol primary is level 3, N = 64, dt = 2.5 min. |
| 11 (floor, water cells) | living heat on the check period (and siblings) | h = 1/N (water cells per circuit) | 1: upwind water cells, first order (scripts/floor_core.py line 19) | N=64; Primary N = 64 (floor_core.py line 52). |
| 11 (floor, time step) | living heat on the check period (and siblings) | h = dt (min) | 1: backward Euler, first order (scripts/floor_core.py line 18; 11-annex71-floor.md line 63) | dt=2.5 min; Primary dt = 2.5 min (11-annex71-floor.md line 63). |

## 4. Notes per campaign

**01 and 02 (exact solutions exist, GCI not needed).** The Q2 plane-stress case with the interface on a mesh line contains the exact
field in its space: the curvature error is 1.2e-10 at level 1 and 2.0e-8 at level 5 (01 and 02 agree), which is round-off growth with
the unknowns, not discretisation (`results/01-bilayer-timoshenko.md` lines 108 to 117). The Q1 case converges to the exact value
with the error ratio rising to 3.99 (second order), from -41.2 % at the first row to -0.0684 % at the sixth. The Q2 case with the
interface cutting cells is the discretisation-error case: -2.11 % at 107,334 unknowns, error ratio 1.92 on the last step, about first order.
The worst algorithmic-differentiation gradient error against the exact derivative is 6.25e-10 (level 1) to 4.89e-8 (level 5).

**03.** Five aligned levels. The finest triplet (N = 16 / 24 / 32, r = 1.33 and 1.52) gives p_obs = 1.05 and f_ext = 91.28 um, as the
report states (`03-cheng2023-warp.md` line 211 to 212), and the windows N = 8 / 12 / 16 and 12 / 16 / 24 give 0.92 and 1.13: a
consistent order near 1 against a formal 3 (die-edge and free-edge singularities, as the report says). By the rule above that is
**not supported**, but it is a stable, monotone sequence, so the indicative figures are credible: the reporting level N = 12 lies
1.62 % above f_ext (1.25 times that is 2.0 %), matching the +1.6 % of the report, and the finest level N = 32 has an indicative
GCI of 0.674 %. The spread is 1.06 % (1.84 um). The 10 % effect of the die-edge rounding in the earlier compat mesh is a modelling
difference, not part of this estimate.

**04.** The five step-5 D values lie within 0.29 um of each other (0.0019 %) and are not monotone (e32/e21 = -2.14 for the finest
triplet). The report attributes this to fp64 round-off in thin-layer plane-stress systems (`04-hu2026-foplp.md` lines 202 to 203, floor 2e-5 to 5e-5).
No discretisation error can be resolved above that floor; the reporting level h = 12.5 mm is converged to the floor. The report's claim
"within 4.5e-5" for all fifteen values rests on the report, not recomputed here (only step-5 D is read).

**05.** Elastic and viscoelastic W (stored key `ptp`, the maximum minus minimum that the report tabulates): the finest elastic triplet
reproduces the report's p = 0.52 (step 2) and 0.16 (step 3) and its extrapolated 1.762 / 1.163 mm. The increments grow with n rather
than decay, and the windows disagree (p = 3.7, 0.16, 0.52 at step 2), so the sequence is not asymptotic. Not supported. The spread
is 0.04 % (elastic) and 0.02 to 0.04 % (viscoelastic) at n = 16; the indicative distance of n = 16 from the extrapolated value is
0.14 % and 0.33 % (elastic steps 2 and 3), the report's own "a few 1e-3 at most". The viscoelastic indicative values (0.89 %, 0.24 %)
rest on p_obs of 0.09 and 0.27 and should not be used. **Viscoelastic time step** (n = 12, 60 / 120 / 240 steps per cooling): monotone,
r = 2, p_obs 1.98, supported: GCI_fine21 = 0.0039 % (step 2) and 0.0031 % (step 3) at 240 steps, and 0.0154 % and 0.0122 % at the
reporting 120 steps. The formal order is not stored, so the order test is not applied. **Patch ratio** (homogenised over resolved
curvature, h = 3 / 1.5 / 1 mm): oscillatory; spread 0.51 % (step 2) and 0.66 % (step 3), the report's "+-0.5 %". This ratio is a
modelling bias of Voigt mixing, the spread only bounds the mesh noise on it.

**06.** Only `flat-down` shows a visible monotone sequence (2089.31, 2097.94, 2100.12 um at h = 20 / 10 / 5 mm, ratio of increments
3.96, p_obs = 1.99 = 0.50 of the formal 4, just below the rule). Indicative: GCI_fine21 = 0.0438 % at h = 5 mm, and the reporting
h = 10 mm lies 0.139 % below f_ext; the spread is 0.65 %, the report's 0.10 % is the change from h = 10 to 5 mm only. The free panel and
the pins-up case differ by at most 0.25 and 0.18 um (0.0025 % and 0.00074 %), pins-down is oscillatory (0.0239 %), and flat-up is monotone with
p_obs 4.52 but its GCI of 2.9e-6 is at the solver floor. The h = 40 mm level ran before the snap-through handling was added (`06-hu-nonlinear.md` line 255)
and is a member of the four-level sequence but not of the finest triplet. All 06 values are step 5 only (the stored key `steps`/`supports` at step 5).

**07.** All four quantities are oscillatory (e32/e21 between -0.69 and -1.04) and the report already says "no Richardson estimate is
given". The spread of the reporting level h = 7.5 mm from the other levels is 0.127 % and 0.108 % (elastic steps 2 and 3) and 0.138 %
and 0.101 % (viscoelastic), equal to the report's 1.3e-3 / 1.4e-3. The report cites the cut circle meeting each grid differently as the cause
(`07-chen-nonlinear.md` line 177): a boundary-representation noise of about 0.1 %, not a convergence rate.

**08.** Step 1 (before the dies) is monotone with p_obs 2.21 / 2.45, supported but at the 1e-5 floor. Steps 2 and 3: p_obs 0.68 / 0.07
(elastic) and 0.57 / 0.19 (viscoelastic), reproducing the report's 2.2 / 0.68 / 0.07 for the triplet n = 12 / 16 / 24 and its
Richardson distances (indicative 0.13 % and 0.81 % at n = 16, report 0.13 % and 0.8 %). Not supported. Spread at n = 16: 0.056 % /
0.025 % (elastic), 0.037 % / 0.025 % (viscoelastic). The report's own conclusion stands: plain differences are the honest band, and
the Richardson figure an upper bound (`08-chen-nl-solid.md` lines 147 to 155).

**09.** Three levels with 03's maximum cell sizes (N = 8 / 12 / 16, r = 1.40 and 1.57), p_obs 0.92 to 0.97 against 3: not supported.
The reporting level N = 8 differs from f_ext by 5.43 % (25 C, report 5.5 %), 47.5 % (100 C, where W = -3.5 um and the relative figure
is meaningless: the spread is 1.25 um absolute) and 8.45 % (150 C). The report already says "not called converged" and that the
absolute W is affected (`09-twin-calibration.md` lines 122 to 124). The file also stores `h_mm` (for example 0.598 at N = 12), which
is not the maximum cell size of 03 (0.680); I used 03's, as the report did, and did not test the alternative.

**10.** Time step (x1, x2, x4, r = 2, formal 2): supported at all 14 temperatures, p_obs 1.47 to 2.01, GCI_fine21 at the reporting x4
0.0248 to 0.0686 % (S1), 0.0549 to 0.135 % (S2-20), 0.0058 to 0.0206 % (S2-1). Mesh: not supported. The four levels refine different
directions, so there is no single h; with h = cells^(-1/3) the ratios are 1.24 / 1.47 (S1) and 1.10 / 1.65 (S2), r21 below 1.3, and
p_obs 5.6 to 6.7 (S1) against 3, no solution for S2. The report calls these "scattered, not asymptotic orders". The spread of the reporting
level 2 from the other levels is 0.095 to 0.72 %, but the two finest levels differ by at most 0.01 % (report line 116, not recomputed).
The two finest S1 levels sit at 15,561 and 28,917 dofs.

**11.** All nine studies are supported (monotone, r = 2, p_obs 1.36 to 1.39 against formal 2 for the mesh, 0.98 against 1 for the cells
and the time step). At the reporting level: mesh level 3 band 0.064 % (heat), 0.010 % (return temperature), 0.059 % (flux);
water cells N = 64 (finest) 0.435 %, 0.073 %, 0.36 %; time step dt = 2.5 min 0.28 %, 0.036 %, 0.28 %. The report's 0.05 / 0.35 / 0.22 % are the
unscaled distances to the extrapolated value; the 1.25 factor is the difference. **Caveat:** the ladder varies one parameter at a time
from level 3, N = 32, dt = 5 min (`scripts/floor_ladder.py` line 4), not the protocol primary (level 3, N = 64, dt = 2.5 min), so the
mesh study and the sum in the table assume the three errors add independently and that the mesh error does not change from the baseline
to the primary combination. This is not tested by any stored run.

**physicsnemo stage 2.** PV of five designs at nq = 8 / 12 / 16 / 24 (r = 1.5 and 1.33 for the finest triplet). p_obs is 0.9 to 1.0 for the centre, d2 and
d3 and 3.75 for opt (finest triplet): not supported except d1 (p_obs 1.57, the band 2.78 % at nq = 24 and 8.08 % at the truth mesh nq = 12, which
is itself a borderline pass of my rule). The opt design is not asymptotic (p of the windows 0.51 to 3.75). The spread of the reporting level (nq = 12) is 4.5 to 4.6 %
(centre, d2, d3) and 10.7 % (opt), and the indicative distance from f_ext is 8.2 to 8.8 %; this matches the report's "about 4 %
(centre) to 8 % (optimum design) from the 24 level" and its verdict "not converged". The mesh error does not enter the counts of that
campaign (truth and strategies use the same mesh).

## 5. Limits of this report

- The thresholds in the method (monotone, r >= 1.3, p_obs within a factor 2 of the formal order, windows within a factor 2) are my
  reading of Celik, not fixed by the paper. 06 flat-down (0.4975) and stage 2 d1 (0.52) sit on the edge of the order test.
- GCI is applied to a single output quantity per study (W, D, PV, curvature ratio, heat). Fields, stresses and curvatures other than
  these were not studied. Only quantities stored in the files were used; nothing was re-derived by a model run.
- Graded and non-nested meshes (03, 04, 05 patch, 09, 10) break the assumption of a constant ratio and a monotone asymptotic range
  that eq. 3 rests on; the observed order of such sequences is a description of the stored values, not a measured rate.
- The formal orders are textbook values for smooth solutions; the stored reports state, and I did not test, that singularities (die
  edge, free edge, cut circle, pipe line source) lower the achievable order.
- Time-step and mesh errors of different studies are not combined except the simple sum for 11.
- `results/11/private` and `results/12/private` were not opened.

## 6. Sources

Reports (read for the reporting level, the formal-order reasons and the figures quoted): `results/01-bilayer-timoshenko.md`,
`02-bilayer-gradients.md`, `03-cheng2023-warp.md`, `04-hu2026-foplp.md`, `04-06-hu-trend.md`, `05-chen2022-fowlp.md`,
`06-hu-nonlinear.md`, `07-chen-nonlinear.md`, `08-chen-nl-solid.md`, `09-twin-calibration.md`, 
`11-annex71-floor.md`, `11-protocol.md`, `physicsnemo/stage2/report.md`. Stored data and scripts (read only): the JSON files named in
Section 2 and Appendix B, and `scripts/floor_core.py` lines 18, 19, 52 and 145 to 148 and `scripts/floor_ladder.py` line 4 for the mesh
sizes and the baseline of campaign 11. Script and output: `scripts/gci_mesh.py`
(`.venv/bin/python scripts/gci_mesh.py --md FILE`). Method: Celik et al. [1].

## References

[1] I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, and P. E. Raad, "Procedure for Estimation and Reporting of Uncertainty Due to Discretization in CFD Applications," *J. Fluids Eng.*, vol. 130, no. 7, Art. no. 078001, 2008, doi: 10.1115/1.2960953. [details not verified]
