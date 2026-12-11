# 16 protocol: the paper's viscoelastic mould compound in model 03, re-tested against the three measured packages

Written 2026-12-01 (KST, time in `results/16/protocol.sha256`), **before any run of the package with the viscoelastic EMC**. Not changed after the hash; any later change is an
amendment (`results/16-protocol-A1.md` ...), hashed before its first run, and the verdict stays under this text. Public paper only: Cheng et al. [1] (CC BY 4.0). Claude only; no
company data. Brief `physicsnemo/.dispatch/CAMPAIGN-16-CHENG-VE.md`; Kay: "Yes, after campaign 15".

## 1. Question
03's elastic model is 1.7 to 1.9 times above the measured warpage; its report blames model form (elastic EMC, no cure shrinkage). Does the paper's own viscoelastic EMC, added with every other
input as in 03, move W towards the measurements or away from them, and does it change the trend test of the two design changes? Either answer is useful. Cure shrinkage is not in the paper and is not added.
No calibration.

## 2. What was known (not blind)
03's elastic W of the three vehicles (92.756 / 78.987 / 66.990 um at N = 12), the measured means and 'Warpage range' of Table 4 (49.4, 41.2, 38.0 um; 42.0-58.0, 35.0-49.0, 34.0-42.0), the
paper's own FEM values (elastic 30.6 / 22.0 / 20.0; viscoelastic 53.6 / 43.6 / 34.9 um), 03's trends (13.3-13.8 and 12.0-13.1 um against 8.2 and 3.2 measured), campaign 14's finding that input
uncertainty at assumed ranges is not excluded, and the expectation that, as in the paper (+23 um for TV1), viscoelasticity raises W. **No run of the package with the viscoelastic EMC was made before this hash**; the
figure readings (Sec. 4) were made without it; before the hash only these checks were run: the elastic limit (Prony weights in E_inf, 03's EMC modulus) at nominal inputs and the closed-form block test (Sec. 9).

## 3. Quantities (03's definitions; its own verdicts are not changed)
W = w(centre) - w(corner) on the substrate bottom after mould cure (25 C), um, quarter model, aligned mesh N = 12, one element per slab, Q2 hexahedra (`scripts/cheng_warp.py`); vehicles TV1, TV2, TV3;
trends dW_EMC = W(TV1) - W(TV2), dW_die = W(TV2) - W(TV3), formed per setting from the same inputs. 03's primary inputs exactly (Si/Cu constants, Fig. 6 curves as read in 03, Poisson ratios,
phi = 0.15, T_bond 217 C, T_sub 145 C, T_emc 175 C, room temperature 25 C, packages and thicknesses of Table 1).

## 4. Inputs added, with sources and readings
- **Prony series (printed, Table 3, p. 7-8; Eq. 3):** E(t) = E0 [beta_inf + sum beta_i exp(-t/tau_i)], 21 terms, tau_i = 1e-8, 1e-7, ..., 1e12 s, beta_i = 0.006318, 0.010797, 0.011782, 0.013151, 0.019278, 0.021791, 0.029155, 0.054915, 0.055408, 0.124230, 0.124722, 0.211667, 0.125250, 0.074790, 0.014854, 0.008881, 0.005064, 0.004296, 0.002483, 0.002877, 0.002496. Sum 0.9242.
  **beta_inf = 1 - sum beta_i = 0.0758 (derived from Eq. 2-3, not printed; flagged).**
- **Shift (printed, Eq. 4, p. 7):** log10 lambda_T = -kappa1 (T - Tr) / (kappa2 + T - Tr), kappa1 = 74.7, kappa2 = 313.9 (the paper's convention, as 05's a_T: lambda > 1 below Tr, relaxation slows on cooling).
  The printed form is strongly nonlinear: it differs from its linear (slope kappa1/kappa2) form by 18.5 decades over 25 to 175 C (both freeze the EMC at low temperature); the production runs use the printed form.
- **E0 (not printed), from Fig. 7, rule R2 of campaign 14, two readings** (`scripts/ve16_digitize.py`, `results/16/r2-fig67.json`, SHA-256 `0dc79db92801ce5b59031f921577f85122cf9f6c315ac1fc9f134b615dc24e93`): the storage modulus at 1e-8 s (first plotted point),
  by eye 18.3 GPa (reading A) and by pixel extraction of the Prony curve 18.21 GPa (B), divided by the Prony sum at that time (f = 0.9948): **E0 = 18394.8 MPa (A) and 18299.7 MPa (B)**;
  half difference 47.5 MPa, floor half a pixel 30.7 MPa. Primary = the mean of the two, 18347.3 MPa; the readings are the range ends.
  E0 is constant in temperature (the paper gives one Prony series): the DMA modulus at 25 C of Fig. 6a is 20.7 GPa, 13 % above this E0; that case is a scenario beside (E0 = 20.7 GPa).
- **Tr (not printed; the text says only 'the glass transition temperature of the EMC'), from Fig. 6a, two readings, by a rule written here:** the temperature where the storage modulus E(T) of Fig. 6a has fallen to the midpoint between its
  25 C and 250 C values. Reading A: the table in use in 03 (`cheng_warp.E_T['emc']`), **Tr = 146.35 C**; reading B: pixel extraction of the curve, **Tr = 149.18 C**; half difference 1.41 K, floor half a pixel 0.6 K.
  Primary = the mean, 147.76 C; the readings are the range ends. The definition itself is not in the paper: Tr from the tangent onset of the same curve (141.1 C) is a scenario beside.
- **Poisson ratio** 0.30 (03's assumption), constant: **one tensile relaxation function applied to the whole 3-D stress tensor (constant nu), assumed**, as 05 does in-plane (the paper does not say how bulk and shear were split).
- **Process times (not stated; Fig. 3 gives the temperature profile only, with no time axis): assumed.** The cooling from the mould-cure temperature 175 C to 25 C (step 5 to 6) is linear in time and lasts t_cool, range
  600 s to 21600 s (10 min to 6 h), primary 3600 s (the geometric middle of the range; 10 min is a forced cooling, 3 h is 05's own setting, 6 h is a slow oven cool-down; no source). The hold at 175 C and the
  heating ramp have no effect in this model (the EMC is born stress-free at the start of the cooling, the other materials are elastic), so they are not inputs.
- **Not added:** cure shrinkage (not in the paper); relaxation of the other materials (prepreg, solder mask: elastic, as 03); viscoelastic bulk/shear split; temperature-dependent glassy modulus; the paper's own substrate and process details beyond 03.

## 5. Model
Stages S0 to S3 are 03's, solved by its `Staged.run` (S1 and S3 give the birth fields of the die and of the EMC; the EMC is unborn until S4). S4 (175 -> 25 C, EMC born stress-free on the S3 shape) is replaced by **120 sub-steps** at uniform temperature steps and constant rate
(`scripts/ve16_cheng.py`): EMC stress sigma = (E_inf/E0) C0 e~ + sum q_i with the recursive update of results/05 (Taylor-Pister-Goudreau; exact for strain linear in reduced time; 8-point Gauss for the reduced-time increment), C0 = 3-D Hooke(E0, 0.30),
e~ = e(u) - e(u_S3) - eps_th(T), eps_th the integral of 03's EMC CTE curve from 175 C; all other parts as 03's total-strain form with E(T_k) from 03's curves, so at the last sub-step (25 C) they equal 03's S4. Stiffness is assembled
from six unit-modulus part matrices and solved by CG preconditioned with the factors of an earlier step (relative tolerance 1e-12), refactored when the stiffness moved by more than 30 % (Frobenius norm). Peak memory per run is that of 03's N = 12 run plus the state arrays.

## 6. Settings (every setting is written here before its run)
Primary and the eight range-end settings (E0 reading A or B x Tr reading A or B x t_cool 600 or 21600 s), the two scenarios beside. Each setting is run for TV1, TV2, TV3 (N = 12, 120 sub-steps): 33 runs.

| setting | E0 (GPa) | Tr (C) | t_cool (s) |
|---|---|---|---|
| primary | 18.3473 | 147.764 | 3600 |
| E0A-TrA-tc-lo | 18.3948 | 146.353 | 600 |
| E0A-TrA-tc-hi | 18.3948 | 146.353 | 21600 |
| E0A-TrB-tc-lo | 18.3948 | 149.175 | 600 |
| E0A-TrB-tc-hi | 18.3948 | 149.175 | 21600 |
| E0B-TrA-tc-lo | 18.2997 | 146.353 | 600 |
| E0B-TrA-tc-hi | 18.2997 | 146.353 | 21600 |
| E0B-TrB-tc-lo | 18.2997 | 149.175 | 600 |
| E0B-TrB-tc-hi | 18.2997 | 149.175 | 21600 |
| scn-E0-25C | 20.7000 | 147.764 | 3600 |
| scn-Tr-onset | 18.3473 | 141.105 | 3600 |

## 7. Verdict rules (fixed)
At the primary inputs, no calibration:
- **hold(TV)**: |W_VE - W_measured| <= 10 % of the measured mean (03's hold-out band: 4.94, 4.12, 3.80 um), for each vehicle;
- **towards(TV)**: |W_VE - W_measured| < |W_elastic - W_measured| for each vehicle (the direction of the change from 03's elastic W; the sign of W_VE - W_elastic is also reported);
- **trend(dW)**: the model trend is within 10 % of the first vehicle's measured mean of the measured trend (8.2 um for dW_EMC, band 4.94; 3.2 um for dW_die, band 4.12). 03 had no formal trend rule (its report says the model's trends are too steep); this one is fixed here before the runs.
**Robustness:** every item is evaluated at the primary and at the eight range-end settings; it **holds** only if no setting changes its value, otherwise **not decidable under the protocol**. The scenarios are shown beside and do not enter this rule.
Reported beside, with no verdict: the paper's own viscoelastic FEM values, the measured 'Warpage range' of each vehicle, w/h of the last step; campaign 14's interval verdict is not re-run.

## 8. Memory and run rules
The guard (36 GB, pattern `(scripts/(ve16|cheng)_|warp-fem/\.venv/bin/python)`, until 2026-12-02 19:33 KST) was started by the main session; none is started here. Per-solve budget 8 GB; `memory_pressure | tail -1` >= 45 % free before every start (30 s poll);
estimated peaks of running jobs plus the new one <= 24 GB, <= 3 workers x 4 threads; measured peak (`/usr/bin/time -l`): the elastic-limit run of the three vehicles at N = 12 3.98 GB; estimate per VE worker 5.5 GB (three workers 16.5 GB). A measured peak above the estimate by more than 30 % raises the estimates before the next start.
Log `results/16/run.log` (`HH:MM:SS start <id> free=<n>% :: <args>`, `HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>`); results are appended after every run. After a crash or reboot nothing is relaunched. Every job carries the label `16-hashed`; the worker asserts the label,
that the setting is one of Sec. 6 with its E0, Tr and t_cool, and the allowed mesh and step count; a failed assertion stops the chain.
**Run plan (`scripts/ve16_phase2.sh`, after "go"):** 33 main runs, then the studies (TV1 primary at 30, 60, 240 sub-steps and N = 8), then N = 16 only if its peak extrapolated from N = 8 and N = 12 is <= 8 GB. No VE run of the package was timed before the hash; an estimated 5 to 10 minutes per run:
about 38 runs on three workers, 1.5 to 2.5 hours.

## 9. Verification ladder
- **Elastic limit (done, `results/16/ladder/verify-elastic.json`):** every Prony weight in E_inf (beta_i = 0, beta_inf = 1) with E0 = 03's EMC modulus at 25 C (20.7 GPa) reproduces 03's stored W of TV1, TV2, TV3 (N = 12; three sub-steps) to **4.8e-07** relative (limit 1e-6): 92.7561, 78.9873, 66.9904 um against 92.7561 / 78.9873 / 66.9904.
- **Closed form on a block (done, `verify-block.json`):** 2 x 2 x 1 EMC block, laterally fixed, through the same code. Relaxation after a 1 K step at Tr and at Tr - 40 K against alpha E_b(t / lambda) / (1 - nu): worst relative error 2.2e-14 over 57 times (round-off). Constant-rate cooling 175 -> 25 C in 1 h against the exponential-integral closed form
  (log lambda linear in T): end error 2.4e-02, 7.6e-03, 2.0e-03, 5.2e-04, 1.3e-04 at 15, 30, 60, 120, 240 sub-steps, observed order 1.66, 1.90, 1.97, 1.99 (second order).
- **After the go, before the comparison is read:** time step of the reported quantity (TV1 primary, 30 / 60 / 120 / 240 sub-steps, observed order, Richardson); mesh N = 8, 12 (and 16 if within the budget; N = 24 and 32 exceed the 8 GB budget by 03's own sizes) for the viscoelastic W of TV1; w/h of the last step. These are reported as numerical uncertainty; the sub-step count (120) and the mesh (N = 12) of the verdict are not changed by their outcome.

## 10. Amendments
Written before the first run they concern, with reason, changed scripts and own hash; the verdict stays under this text.

## References
[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.
