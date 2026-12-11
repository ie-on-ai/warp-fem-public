# 09 protocol: calibration twin (brief TWIN-DEMO-001, part A)

Written 2026-11-28 KST, before any strategy (comparison) run. Its SHA-256 is in `results/09/protocol.sha256`.
It is not changed after the first strategy run. A later change is an amendment (`results/09-amendment-A1.md`);
the verdict stays under this hashed version. Synthetic data only, built on the public Cheng et al. 2023 package
(Micromachines 14(7):1325, CC BY 4.0, via 03's scripts). No company data.

## What ran before this hash (declared "not blind")

Two runs, both before any strategy existed. Neither is a comparison run.

1. `chk-grad-n8-D0`: adjoint against central finite differences on the four unknowns at a check point that is not
   the truth (1.05, 0.95, 208 C, 3e-4), TV1, N = 8, three measurement temperatures. It gave the first timing
   (5.5 s per adjoint pass, 3.9 s per forward) and showed the units of the shrinkage sensitivity, which is why the
   prior range of s below is 0 to 6e-4 and not wider.
2. `truth-n8`: FEM at the truth values below, every design and temperature, with the adjoint Jacobian. From its
   Jacobian the Cramer-Rao standard deviations for all 27 candidates were computed, and **the tolerances below were
   sized from them** (2.5 x that standard deviation, rounded). The truth W values are therefore known to the
   author of this protocol. No strategy had run. Nothing else was looked at.

## The truth model

03's Cheng FCCSP model (substrate, die attach, mould), linear elastic, Q2 hexahedra, aligned mesh, one element per
slab (`scripts/cheng_warp.py`, unchanged). Changes live in `scripts/twin_core.py`:

- measurement stages: the EMC is born at the 175 C mould cure (stage S3) and the package is cooled to a measurement
  temperature T (stages M025, M100, M150);
- a **cure-shrinkage eigenstrain s** of the EMC (03 has none): eps_EMC = (EMC CTE scale) x thermal strain(175 C -> T) - s,
  s > 0 = shrinks.

**Mesh for the campaign: aligned N = 8** (21,675 dofs, 4 s per forward). Truth and fitting model are the same
discretisation, so a calibration count does not depend on discretisation error; the mesh study (ladder) reports it
separately. This is a choice for cost, stated.

**Warpage quantity W** = w(centre) - w(corner) on the substrate bottom, um, signed (03's definition). The bottom
peak-to-valley is logged next to it and is larger when the shape is not a simple bowl (at 100 C it is, for every
design). W is not the industry's peak-to-valley number; the twin measures W.

## Unknowns, truth, prior (order: EMC CTE scale, EMC modulus scale, T_bond, s)

| Unknown | Truth (set here) | Prior range (emulator and fit domain) | Source of the range |
|---|---|---|---|
| EMC CTE scale | 1.12 | 0.7 to 1.3 | 03's calibration bounds (+-30 %) |
| EMC modulus scale | 0.86 | 0.7 to 1.3 | 03's calibration bounds |
| die-attach stress-free temperature T_bond | 213.4 C | 200 to 220 C | assumed; one segment of the substrate tables, so W is smooth in it |
| cure shrinkage s (linear strain) | 2.2e-4 | 0 to 6e-4 | assumed |

The truth values are assumed, inside the ranges and away from the centre and the bounds. All other inputs
(prepreg and solder-mask scales 1, bump fraction 0.15) are known and equal to 03's baseline in truth and in the
fitting model. The prior centre (1.0, 1.0, 210 C, 3e-4) is the start of every fit.

## Candidates

- **Designs** (EMC overall thickness, die thickness, mm), 9 candidates: TV1 (0.430, 0.200), TV2 (0.450, 0.200),
  TV3 (0.450, 0.175) are the three Cheng vehicles; variants (0.400, 0.200), (0.480, 0.200), (0.450, 0.150),
  (0.450, 0.225), (0.400, 0.150), (0.480, 0.225). Design index 0 to 8 in this order.
- **Measurement temperatures** 25, 100, 150 C (assumed).
- **27 candidate experiments** = 9 designs x 3 temperatures; each may be used once. Order for indexing: design
  major, temperature minor (25, 100, 150).
- **Held-out design** (not a candidate): (0.465, 0.160), at the same three temperatures.

## Synthetic measurement

y_j = W_truth,j + sigma x z_{r,j}, W_truth,j from the truth FEM (`truth-n8`), **sigma = 1.0 um (assumed repeatability)**,
z_r = `numpy.random.default_rng(r).standard_normal(27)` in candidate order, so a candidate has the same noise
in every strategy of a seed. **Evaluation seeds r = 1000 to 1099 (100 seeds).** Tuning seeds 9000 to 9019 are reserved;
nothing is tuned (all settings below are fixed), so they are expected to stay unused.

## Fitting model: an emulator built from Warp runs

Every strategy step needs fits and Jacobians for up to 27 candidates; with the FEM that is ~1e5 solves. So the
strategies use an **emulator of the same FEM**:

- W is exactly linear in (EMC CTE scale, s) given the other two unknowns (they enter only the loads), so for each
  candidate W = A(u1, Tb) + B(u1, Tb) x cte + C(u1, Tb) x s. At each node of a 5 x 5 Chebyshev-Lobatto grid in
  (EMC modulus scale, T_bond) one adjoint pass at (cte = 1, s = 0) gives A, B and C: B = dW/dcte, C = dW/ds
  (adjoint), A = W - B.
- A, B, C are interpolated by a tensor Chebyshev polynomial (degree 4 x 4); Jacobians are its analytic derivatives.
  Candidate designs and the held-out design each have their own tables.
- **Acceptance** (before any strategy runs): at >= 12 off-grid points (design 0, 5 and the held-out design,
  three temperatures), |emulator - FEM| <= 0.02 um for W and the emulator Jacobian within 1e-3 relative (of the
  column's norm) of the adjoint Jacobian. If not, refine to 7 x 7 nodes and repeat; if that fails the emulator
  claim is dropped and this is reported.
- The strategies' Jacobians are therefore the emulator's derivatives, checked against the Warp adjoint at the
  points above, not live adjoint calls at every step. One seed is also run with live adjoint calls
  (`live-adj-seed1000`) to show that the choices agree.

## Estimator

Normalised coordinates u = (theta - centre) / half-range, in [-1, 1]. After k measurements (set S_k):
theta_hat_k = argmin over u in [-1, 1]^4 of  sum_{j in S_k} ((W_j(u) - y_j) / sigma)^2 + |u|^2,
`scipy.optimize.least_squares`, method 'trf', start u = 0, emulator Jacobian, ftol = xtol = gtol = 1e-12. The
prior term |u|^2 (prior standard deviation = half the range) makes the fit defined for k < 4. For k = 0 the estimate
is the prior centre.

## Strategies (same budget: at most 27 steps, one candidate per step, no repeats)

- **(i) sequential, D-optimal greedy.** At step k + 1, take theta_hat_k; M = I + sum_{j in S_k} J_j^T J_j / sigma^2
  with J_j = dW_j/du at theta_hat_k (4 columns); choose the unmeasured candidate c that maximises
  log det(M + J_c^T J_c / sigma^2); ties to the lowest index.
- **(ii) random order**: a uniform random permutation of the 27 candidates, `default_rng(10_000_000 + r).permutation(27)`.
- **(iii) all candidates**: all 27 (full factorial); its count is 27 when the criteria hold at 27, and 28 otherwise.

## Success criteria, and the count

At step k the criteria hold when **all** are true:
1. |theta_hat - truth| <= tolerance for each unknown: **0.05** (EMC CTE scale), **0.11** (EMC modulus scale),
   **9 C** (T_bond), **2.1e-4** (s). These are about 2.5 times the Cramer-Rao standard deviation of the full 27
   candidates at sigma = 1 um (0.020, 0.043, 3.7 C, 8.4e-5), which is why they are loose for T_bond and s.
2. On the held-out design, the emulator's prediction at theta_hat is within **2.0 um** of the truth FEM (noise-free)
   at each of the three temperatures.

**Count** = the smallest k in 1 to 27 such that the criteria hold at k and at every later k' up to 27 along that
strategy's own order; **28** ("not reached") if they do not hold at 27. (At k = 27 all strategies have the same data.)

## Verdict rule ("fewer" is defined here and never changed)

For each comparator in (ii) and (iii), the sequential strategy needs **fewer** experiments if both hold over the
100 seeds: (a) median(sequential) <= 0.7 x median(comparator); (b) the interquartile ranges do not overlap, that is
q75(sequential) < q25(comparator) (numpy percentiles, linear interpolation). If more than 25 % of the seeds of
either arm are "not reached" (28), no claim of fewer is made for that comparison. Otherwise "no fewer under this
rule" (which includes "within noise"). Counts are reported with median, q25, q75, min, max and the number of 28s.
No wording like "fewer" is used for anything the rule does not support.

## Sensitivities (reported, never used for the verdict)

sigma = 0.5 and 2.0 um (the noise draws are z x sigma, same z); tolerances x 0.5 and x 2; success probability
as a function of the step budget k (the fraction of seeds for which the criteria hold at k).

## Rank and conditioning (reported)

Eigenvalues, rank and condition number of J^T J (normalised columns, sigma = 1) at the truth for: all 27, the 3 Cheng
vehicles x 3 temperatures, the 25 C-only candidates, and each candidate's rows alone. Inputs no candidate set can
separate are reported as a finding.

## Verification ladder (before any strategy run); acceptance thresholds

1. **Regression**: the twin model with s = 0 at 25 C equals 03's S4 (the original kernel) for TV1 to TV3, N = 8: relative <= 1e-9.
2. **Cross-code**: compat N = 12, s = 0, M025 against the stored scikit-fem reference (`results/03/skfem-ref-n12.npz`, S4): relative <= 1e-5.
   Shrinkage: the scikit-fem model with the same eigenstrain (a wrapper around its strain function, in-process, file
   untouched) against the twin at s = 3e-4, TV1: relative <= 1e-5.
3. **Closed form**: three-layer plate with the EMC-like layer carrying -s and a measurement temperature T2 = 25 and 100 C,
   N = 12 and 24: curvature relative error <= 1e-5 at N = 24, falling with refinement.
4. **Mesh study** of W at the truth values, TV1, three temperatures, N = 8, 12, 16 and 24 (>= 3 levels): reported
   with the observed order. "Converged" is only said if the finest three levels support it.
5. **Adjoint against central differences**: the four unknowns including s, N = 8 (three temperatures, TV1; also the
   thin-die design 5 and N = 12): best-step relative difference <= 1e-4.
6. **Linearity** in (EMC CTE scale, s): W(cte, s) = A + B cte + C s to <= 1e-8 relative at two other points.
7. **Zero noise, all 27 candidates**: the fit recovers the truth to within 5 % of each tolerance (this includes the emulator error).
8. **Emulator acceptance**: as above.
9. **Small deflection**: w/h per case (peak-to-valley of the substrate-bottom vertical displacement divided by the total package thickness h = 0.168 mm substrate + EMC overall thickness) reported; above 0.3 say a nonlinear solve is needed (none is run in A).

## Run rules

Memory rules of the brief, verbatim: guard 36 GB, per-solve 8 GB, free >= 45 % before each start, at most 3 workers
(4 threads), estimated peaks <= 24 GB. Each run is started through `scripts/twin_run.sh` (queue log
`results/09/runs/queue.log`, plan `results/09/queue.txt`). Meshes finer than N = 8 are started only after the
RSS of the next-coarser level is measured and extrapolated.

## Stretch (only after the verdict above)

Measurements generated with one effect the fitting model lacks (a second shrinkage term); its own short protocol
is written and hashed before its runs (`results/09-protocol-stretch.md`).
