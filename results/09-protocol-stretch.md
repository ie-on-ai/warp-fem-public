# 09 stretch protocol: calibration under model error (brief TWIN-DEMO-001, part A, stretch)

Written 2026-11-28 KST, after the main verdict (`results/09-protocol.md`, hash `e2fa6cc4...2182201`, unchanged) and **before any stretch
strategy run**. Its SHA-256 is in `results/09/protocol-stretch.sha256`. Everything not stated here is as in the main protocol:
truth values of the four unknowns, prior, sigma = 1 um, candidates, held-out design, seeds 1000 to 1099, estimator, strategies, criteria
and tolerances, the count definition, and the verdict rule.

## What ran before this hash (declared "not blind")

`stretch-size-n8` (sizing): W(s2) - W(0) for s2 = 5e-5, 1e-4, 2e-4 at designs 0, 5, 9. The effect is almost the same for every design and
temperature (about +2.0 um per 1e-4 of s2, within 5 % across designs and temperatures), i.e. nearly a constant offset, similar to what a
change of T_bond does (+1.8 um per C). That is why the two levels below were chosen: a constant-like offset is the kind of model
error a calibration can hide in the wrong unknown.

## The effect the fitting model lacks

A **second shrinkage term**: a post-cure shrinkage eigenstrain s2 of the substrate prepreg, eps_pp = (CTE strain) - s2 at every stage
(`scripts/twin_stretch_truth.py`, a copy of the twin kernel with theta[8]; the main kernel is unchanged). The fitting model (emulator of
the main campaign) has no s2. Truth data: FEM at the main truth values plus s2, N = 8, all 10 designs x 3 temperatures.

Two levels, both assumed: **s2 = 4e-4** (about +8 um on every measurement, equivalent to about 4.5 C of T_bond) and **s2 = 1e-3**
(about +20 um, equivalent to about 11 C of T_bond, more than the prior range of T_bond allows).

## What is run and reported

- Strategies (i) sequential, (ii) random, (iii) all, 100 seeds, for each level: counts under the main rule's criteria, **judged against
  the true parameter values and the true held-out FEM including s2** (so model error can make the criteria fail).
- Per strategy: the estimate error at k = 27 and at the step the criteria first hold, the held-out error, and the misfit diagnostic
  chi2 = sum of squared residuals / sigma^2 with dof = k - 4 (flag if chi2 exceeds the 99th percentile of chi-square with that dof,
  for k > 4; for k <= 4 the diagnostic has no degrees of freedom and is reported as not available).
- No change to any setting of the strategies; no tuning. The "fewer" rule is not re-applied as a verdict for the stretch (the main
  verdict stands); the stretch reports the same statistics for reading only.
