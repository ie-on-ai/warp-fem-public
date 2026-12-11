# 03 protocol: calibration with a hold-out test (Cheng et al. 2023 FCCSP, warp model)

Written **before any calibration run**. It is not changed after the first run
of `scripts/cheng_calibrate.py`. Its SHA-256 is recorded in `results/03/protocol.sha256` at the time
of writing. Public paper only (doi:10.3390/mi14071325, CC BY 4.0); no company data.

## What was known when this was written

- Steps 1 to 4 of the task were done: the cross-code check, the staged-solve check, the mesh study
  (N = 8 to 24) and the gradients at the baseline for **all three vehicles**
  (`results/03/gradients-n12-TV{1,2,3}.json`). So the TV3 gradient was known, and a linearised preview
  of the hold-out was possible in principle. The choice below follows a rule fixed before looking at
  any such preview: the two Figure 6 inputs with the largest |S| at TV1, as the task suggests.
- From the step 4 gradients, linearised: the two-parameter equations for TV1/TV2 have no solution
  within ±30 % for any pair of inputs. The model's TV1 − TV2 difference is 13.8 µm and the measured
  one is 8.2 µm; no input moves that difference by enough. A bound is therefore likely to be active.
  This is stated here in advance, not discovered afterwards.
- Relative Jacobians (θ/W)·∂W/∂θ at the baseline are ill-conditioned for every pair of inputs:
  condition number 408 (EMC CTE + EMC modulus, split A) and 117 (split B). TV1 and TV2 differ only by
  20 µm of mould cap, so every input moves them almost in proportion.

## Data

| Vehicle | EMC (mm) | Die (mm) | Measured (µm) | Paper elastic FEM (µm) | Paper viscoelastic FEM (µm) |
|---|---|---|---|---|---|
| TV1 | 0.430 | 0.200 | 49.4 | 30.6 | 53.6 |
| TV2 | 0.450 | 0.200 | 41.2 | 22.0 | 43.6 |
| TV3 | 0.450 | 0.175 | 38.0 | 20.0 | 34.9 |

Measured = shadow moiré at room temperature after mould cure, as reported by the paper. The paper gives
no uncertainty for these three values.

## Model (fixed)

- `scripts/cheng_warp.py`, staged quarter model, Q2 hexahedra. Mesh **'aligned', N = 12**, one
  element per slab (46,875 dofs). Grid lines on the die edges (x = 4.3, y = 4.1 mm).
- All inputs as in `scripts/cheng_warp.py`. Parameters not fitted stay at their read or assumed
  values: pp_cte = pp_E = sm_cte = 1, bump fraction φ = 0.15, die-attach temperature 217 °C.
- W = w(centre) − w(corner) on the substrate bottom after mould cure (µm). It equals the bottom
  peak-to-valley whenever the extremes are the centre and the corner, which is checked at every
  evaluation.
- Mesh error at N = 12 (step 3): +0.88 % against N = 24 for TV1 at the baseline. It is accepted.

## Parameters and bounds (fixed)

- **θ₁ = EMC CTE scale** (multiplies the EMC CTE curve read off Figure 6, so the EMC thermal strain
  175 → 25 °C), and **θ₂ = EMC modulus scale** (multiplies the EMC modulus curve read off Figure 6).
- Why these two: they are the two Figure 6 inputs with the largest |S| at TV1 (−3.10 and −1.01;
  next pp_cte +0.48). Both are read by eye from the same figure. Physically, the EMC is the last
  material added and the only one that acts between 175 °C and 25 °C after cure, and the paper's own
  elastic and viscoelastic FEM differ only in the EMC model.
- Not chosen: the die-attach temperature (|S| = 3.65, rank 1) is a modelling assumption, not a value
  read from the paper's figures; φ is not in the paper.
- Read values 1.0 and 1.0. **Bounds [0.7, 1.3] for both** (±30 %, the widest allowed).

## Fit (fixed)

- Split A: fit **TV1 and TV2**, predict **TV3**. Split B: fit **TV2 and TV3**, predict **TV1**.
- Residuals r_i = W_i(θ) − W_measured,i in µm, equal weights, over the two fitted vehicles.
- `scipy.optimize.least_squares`, method 'trf', start θ = (1, 1), bounds as above,
  ftol = xtol = gtol = 1e-10, max_nfev = 30. The Jacobian comes from the tape + adjoint gradients
  (one forward and one adjoint pass per vehicle per evaluation).
- One run per split, with these settings. Whatever the solver returns is reported. There are no
  reruns with other starts, settings, meshes or parameters.

## Reported for each split

Fitted values; whether each is at a bound (within 0.1 % of the read value); fit residuals on the two
fitted vehicles; the condition number of the relative Jacobian at the solution; the predicted
hold-out W and its error against the measured value; the same error for the uncalibrated model (same
mesh), the paper's elastic FEM and the paper's viscoelastic FEM.

## Verdict rules (fixed in advance)

- **Hold-out passes** if |W_pred − W_measured| ≤ 10 % of W_measured (3.8 µm for TV3, 4.9 µm for
  TV1). It fails otherwise.
- **Bound-limited** if any fitted value is at a bound. Then the calibration "works only by pushing a
  parameter to a bound" and is reported as such, whatever the residuals.
- A calibration is called **useful** only if the hold-out passes **and** no parameter is at a bound.
- In addition, the hold-out error is compared with that of the paper's viscoelastic FEM (TV3 −3.1 µm,
  TV1 +4.2 µm), the best model the paper reports.

## Robustness check (reported, does not change the verdict)

The fitted values of each split are re-run, forward only, on the 'aligned' N = 24 mesh for all three
vehicles (`scripts/cheng_forward.py`).

## Not allowed after the first calibration run

Changing the parameters, bounds, mesh, splits, residual weights, solver settings or verdict rules;
adding parameters; reporting only one split.
