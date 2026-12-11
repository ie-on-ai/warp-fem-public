# 13 protocol: the 09 calibration twin with a truth that is not the fit's own discretisation (campaign 13)

DRAFT written 2026-11-29 (KST), before any strategy run. Once hashed, its SHA-256 goes in `results/13/protocol.sha256`
(bare hash line first, UTC time line last), together with `results/13/scripts.sha256`. It is not changed after the first
strategy run; a later change is an amendment and the verdict stays under the hashed version. Synthetic data only, built
on the public Cheng et al. 2023 package (Micromachines 14(7):1325, doi:10.3390/mi14071325, CC BY 4.0, through 03's
scripts and 09's `twin_*.py`, imported and not edited). Brief: `.dispatch/CAMPAIGN-13-TWIN-INDEPENDENT-TRUTH.md`.

## Question
Does 09's result hold when the measurements come from a truth model that is not the fitting model's own N = 8
discretisation? 09 (`results/09-twin-calibration.md`): gradient-chosen order needs fewer experiments than all 27
candidates (3 against 27), not fewer than random order under the rule (3 against 6, IQRs touch); success fractions
0.86 against 0.29 at k = 3 and 0.94 against 0.69 at k = 6 (sequential against random).

## What ran and was seen before this hash (declared)
1. The 30 truth solves below (10 designs x 3 temperatures, N = 16), so **the truth W values are known to the author of
   this protocol**, and the shift against the N = 8 truth (section "Zero-noise diagnostic").
2. The zero-noise diagnostic (model only, no noise, no strategy), below.
3. No strategy has run; no noise draw has been used against the new truth. Nothing was tuned; the tolerances, sigma,
   seeds, emulator and rules are 09's and are not resized for the new truth.

## Truth
- Same truth kernel and same truth parameter values as 09 (`twin_core.py`: EMC CTE scale 1.12, EMC modulus scale 0.86,
  T_bond 213.4 C, s = 2.2e-4; other inputs at 03's baseline), same geometry and stages. Only the discretisation differs.
- Mesh: **aligned N = 16, one Q2 element per slab through the thickness** (81,675 dofs) (`scripts/twin13_truth.py`,
  forward solves only, noise-free W). Fit side: aligned N = 8 (21,675 dofs).
- Maximum in-plane cell size: N = 8: 1.067 mm (x), 1.025 mm (y); N = 16: 0.478 mm (x), 0.486 mm (y). Through the
  thickness both use the same slabs, so cell heights are identical (one element per slab).
- **Nestedness check** (vertex positions, TV1 mesh): of the 9 grid lines per axis of N = 8 only 3 are also grid lines of
  N = 16 (x, y = 0, the die edge 4.3 / 4.1 mm, the outer edge 7.5 mm), so 3 of 9 per axis and **9 of 81 = 11.1 % of the
  N = 8 in-plane nodes** are present in the N = 16 mesh; the other 88.9 % are not. The mesh is not nested in the plane
  (N = 16 is not a refinement by bisection of N = 8's graded grid). **It is nested in z**: all z levels are shared
  (one element per slab in both). The die edge is aligned in both, because the geometry has that edge. So the test
  removes the in-plane inverse crime, and not the through-thickness one; this is a stated limit.
- Candidates: 27 (9 designs x 25 / 100 / 150 C) and the held-out design (0.465, 0.160) at the same temperatures; W =
  w(centre) - w(corner) of the substrate bottom, um (09's definition). Truth file `results/13/runs/truth-n16.json`.

## Fitting side, strategies, noise: all unchanged from 09
- Emulator of the N = 8 FEM (`results/09/runs/emu-d*-n8.json`, 5 x 5 Chebyshev), MAP estimator, prior term, start,
  optimiser settings as in `results/09-protocol.md`.
- Strategies (i) sequential D-optimal greedy, (ii) random order (`default_rng(10_000_000 + r).permutation(27)`),
  (iii) all candidates; at most 27 steps, no repeats. Evaluation seeds r = 1000 to 1099, noise
  y_j = W16_j + sigma x z_{r,j}, z_r = `default_rng(r).standard_normal(27)`, the same z as in 09.
- sigma = 1.0 um primary, 2.0 um secondary (same z). Run through `scripts/twin13_strategies.py` (it replaces only the
  truth W file read by `twin_strategies.py`).

## Success criteria and count (09's, verbatim in effect)
At step k the criteria hold when (1) |theta_hat - truth| <= 0.05 (EMC CTE scale), 0.11 (EMC modulus scale), 9 C (T_bond),
2.1e-4 (s), against the truth parameter values (the same as 09), and (2) the emulator's prediction at theta_hat on the
held-out design is within 2.0 um of the **new** (N = 16) truth FEM, noise-free, at each of 25, 100, 150 C.
Count = smallest k in 1 to 27 such that the criteria hold at k and at every later k' up to 27 along the strategy's own
order; 28 = "not reached" if they do not hold at 27. Because the truth W16 differs from W8, the same N = 8 emulator
fits W16 plus noise; a bias in theta_hat from the discretisation counts against the tolerances.

## Verdict rule (09's, unchanged)
"Fewer" (sequential against a comparator, 100 seeds): median(seq) <= 0.7 x median(comparator) and q75(seq) < q25(comparator)
(numpy percentiles, linear interpolation); and if more than 25 % of the seeds of either arm are "not reached" (28), no
claim of fewer is made. Counts are reported with median, q25, q75, min, max and the number of 28s.

## "09's result holds under the independent truth": defined here, in advance
All three parts, at sigma = 1.0 um (primary):
- **(a)** against all 27 candidates, the rule gives "fewer";
- **(b)** against random order, the rule gives "not fewer" (as in 09; a "not fewer" caused by censoring counts as "not fewer");
- **(c)** at most 25 % of the seeds are "not reached" in each of the three arms (note: a failure of (c) in the
  sequential or the all-candidates arm also makes (a) fail, because the rule makes no claim above 25 %; the part that
  failed is reported by name).
If all three hold: **"holds"**. Otherwise **"does not hold"**, naming which of (a), (b), (c) failed.
sigma = 2.0 um: the same three parts, reported as secondary; it does not decide the verdict. (09 had 15 of 100 seeds
"not reached" at sigma = 2.0, in every arm, so (c) is not trivial there.)
Also reported, with **no threshold**: the success fraction (criteria hold at exactly k experiments) at k = 3 and k = 6
for sequential and random, as the difference (this campaign minus 09's 0.86 / 0.29 at k = 3 and 0.94 / 0.69 at k = 6 for
sigma = 1; 09's sigma = 2.0 values from `results/09/runs/sens-sigma2.0.json`).
No wording like "fewer" is used for anything the rule does not support.

## Zero-noise diagnostic (model only; declared "seen before the hash")
`scripts/twin13_zero_noise.py` (log `results/13/runs/zero-noise.log`): the MAP fit of the N = 8 emulator to the noise-free
N = 16 truth, all 27 candidates.
- W16 - W8 over the 27 candidates: mean -1.270 um (min -1.448, max -1.148), nearly the same at every design and
  temperature (25 C: -1.298; 100 C: -1.260; 150 C: -1.253); held-out design -1.35, -1.32, -1.32 um.
- Fit with the protocol's sigma = 1 um weights: parameter bias (EMC CTE, EMC modulus, T_bond, s) = -0.0045, +0.0108,
  -0.39 C, +5.9e-6; in units of the tolerances -0.09, +0.10, -0.04, +0.03. Held-out error +0.05, +0.03, -0.09 um
  (tolerance 2.0). Fit residual rms 0.040 um. No estimate at a bound.
- So the discretisation shift is nearly a constant offset, which the N = 8 fit absorbs mostly in T_bond (+1.8 um per C).
  The bias is small against the tolerances (at most 0.1 of one), and does not by itself break criteria (1) and (2); with
  noise, a seed whose estimate sits near a tolerance edge can change sides. The counts are expected to change little,
  but this is stated before the runs and not used as an argument for the verdict.

## Verification ladder (before the comparison; done before this hash)
- N = 16 design 0 (TV1) at the three temperatures, run as the first truth solve (`truth-n16-d0`), reproduces 09's
  `lad-mesh-n16` (W, ptp) bit for bit (difference 0.0 um at 25, 100, 150 C: 45.679728, -3.913117, 29.721530). This
  is the same code and the same mesh, so it checks the setup and the files, not the physics; the physics checks
  (regression, cross-code, closed form, adjoint, mesh study N = 8 / 12 / 16) are 09's section 5, not repeated.
- 09's mesh study said N = 8 is 5.5 % (25 C) to 48 % (100 C) away from the Richardson estimate for TV1; N = 16 is
  itself not converged (order about 0.9 to 1, step 0.43 um from N = 12 to 16). The new truth is therefore "finer", not
  "exact"; the claim is about independence from the fit's discretisation, not about the true continuum answer.
- Each strategy run is checked for the count of seeds (100), the seeds 1000 to 1099, and the noise z by recomputing
  `y - W16` against `default_rng(r).standard_normal(27)` for one seed.

## Memory and run rules
Guard of the main session (36 GB, log `results/12/footguard.log`); per-solve budget 8 GB; free >= 45 % before each start;
two truth solves above 4 GB at most at the same time. Measured: N = 16 forward solves peak at 7.36 to 7.56 GB RSS
(under the 8 GB budget, close to it); two ran in parallel (15 GB). Strategy runs use the emulator (about 0.1 GB each).
Queue log `results/13/runs/queue.log` through `scripts/twin13_run.sh`.

## Plan after the hash
Per sigma in {1.0, 2.0}: `twin13_strategies.py` for `seq`, `rand`, `all` separately (outputs `strat13-*.json` for sigma 1 and
`s2-*.json` for sigma 2), then `twin13_verdict.py` (1 or 2). Then the report `results/13-twin-independent-truth.md`.
