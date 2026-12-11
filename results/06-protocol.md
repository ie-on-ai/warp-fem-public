# 06 protocol: geometrically nonlinear check of the Hu et al. 2026 panel (free, gravity, supports)

Written before any geometrically nonlinear run of the Hu panel and before any run whose output
is compared with the measured warpage. Not changed after the first such run. SHA-256 in
`results/06/protocol.sha256`. Public paper only: C.-P. Hu et al., *Sci. Rep.* 16:27324 (2026),
doi:10.1038/s41598-026-47275-2, CC BY 4.0. The phase-A protocol (`results/04-protocol.md`) stays the
record for the linear model P; this protocol only adds the nonlinear model and its rules.

## What was known when this was written (not blind)

- Phase A: linear model P, step-5 corner warpage D = 12.66 mm against 0.460 mm measured; w/h = 0.19 at
  step 1, 2.5 to 11 from step 2 on; a 1-D own estimate of a panel lying on a flat table under its weight
  gave 0.125 / 0.68 / 1.41 / 2.46 mm edge lift at steps 2-5.
- Paper re-read for the measurement set-up: it states none (no method, support, orientation, gravity,
  temperature or sample count for the RDL-first measurements). Gravity appears only in its molding-first
  simulation. Its RDL-first simulation fixes the bottom centre node "to accomplish the RDL fabrication
  process on a perfectly flat platform". Densities from its Table 3 (glass 2.4 g/cm3).
- Code checks (`results/06/selftest.json`): residual = energy gradient (<= 1.7e-7), tangent = derivative
  of the residual (O(h^2) to 2e-10), inertia from SuperLU pivots = numpy eigenvalue count.
- Verification (a), already run: the plate code in linear mode reproduces phase A's 3-D FE of P at all
  15 values within 9e-5 (quarter, h = 25 mm); the nonlinear code with every CTE x 1e-3 reproduces the
  linear values x 1e-3 within 2.9e-5.
- Verification (b), already run (`results/06/verify-square.{json,log}`), source opened and quoted: US
  patent 6,781,702 B2 (Suresh et al. 2004), eqs. (36), (39), (40), (43): the patent's own Ritz family
  evaluated with this code's energy gives its closed-form critical curvature exactly (ratio 1.000000) and
  its critical eigenstrain within 0.8 % (thin-film approximation of eq. 43). The full FE of a 600 mm
  square glass plate with a 9.1 um dielectric film bifurcates at an eigenstrain 1.30 x the Ritz value,
  centre curvature 0.86 x, the same on h = 50 / 25 / 12.5 mm. Far beyond bifurcation the centre
  curvature approaches the plane-strain value (1 + v) x the linear one (to 0.1 % when the edge boundary
  layer is narrow). So the panel is expected to bifurcate from a dish to a cylinder-like shape from step
  2 or 3 on.
- Own hand estimate (not a published closed form): a fully developed cylinder has curvature (1 + v)
  x the linear one in one direction and none in the other; from the step-5 linear curvature that gives
  D = 6.5 mm (curved along x, the 600 mm direction) or 8.9 mm (along y), i.e. 14 to 19 x the measured
  0.460 mm, before gravity. So geometric nonlinearity alone is expected to remove a factor of about 1.4
  to 2, not 27. Gravity and support were not estimated beyond phase A's 1-D figure.

## Model NL (fixed)

- `scripts/hu_nl_plate.py`: classical lamination theory of model P's layers (same layers, Table 3
  properties, Fig. 5 regions, Table 1 coverage, Voigt Cu + fill inside the regions; WAL 360 C, release
  230 C, dielectric 230 C, Cu 25 C stress-free), von Karman kinematics, element birth on the deformed
  shape (each group stress-free in its birth configuration), Bogner-Fox-Schmit C1 rectangles for u, v,
  w (4 x 4 Gauss points), reference plane = glass bottom, own Newton solver (numpy/scipy, SuperLU).
  Warp is not used: warp.fem has no C1 element.
- Path: model P's ten stages with continuous temperature stepping (start 10 C, adaptive 0.02-25 C),
  free panel (no gravity) during the process. After each converged step the inertia of the tangent is
  computed; a state with a negative pivot is perturbed along the lowest eigenvector (both signs) and
  re-solved at the same temperature; the state with fewer negative pivots (then lower energy) is kept;
  every switch is logged.
- Full panel or quarter: the full panel is run without and with a stress-free imperfection (1 um at a
  corner, terms x^2, -y^2, 2xy, x^3, y^3, which break every symmetry), h = 20 mm. **The quarter model is
  the reporting model only if** (1) its step values agree with both full-panel runs within 1 % at
  every step and (2) the full-panel runs never end a step on a state with a negative pivot after
  switching. Otherwise the full panel with the imperfection is the reporting model. If the full panel
  without and with imperfection reach different stable states at a step, both are reported (two
  branches) and each is compared.
- Reporting mesh: h = 10 mm. Mesh study h = 40, 20, 10, 5 mm (quarter; full panel h = 20, 10 if the
  full panel reports). Converged if every step-5 value changes by < 1 % from h = 10 to 5 (or 20 to 10
  for the full panel); otherwise the finest value is reported with the change.

## Cases (fixed)

- **(i) Free panel, no gravity**: the path above. Step values at 25 C after steps 1-5.
- **(ii) Gravity and support at measurement** (all four **assumed**; the paper does not describe its
  support). At the 25 C state of each step the frozen layer state (births from the free path) is loaded
  by gravity (g = 9.81 m/s2, Table 3 densities of every born layer, glass 2.4 g/cm3) ramped 0 -> 1 g
  with Newton on the quarter model:
  - flat-up: lying on a rigid flat table, RDL side up, unilateral contact (penalty k = 1 N/mm3 at the
    Gauss points, Winkler);
  - flat-down: the same, panel turned over (RDL side down);
  - pins-up: four point supports at the corners (bilateral; their reactions are compressive by
    symmetry), RDL side up;
  - pins-down: the same, turned over.
  Penalty check: k = 10 N/mm3 must change the step-5 values of the flat cases by < 1 %; otherwise the
  k = 10 values are reported.

## Quantities and agreement (fixed, as phase A)

- L, S, D = w at (+-300, 0), (0, +-350), (+-300, +-350) minus w at the centre, glass bottom, um; full
  panel: mean over the 2 or 4 points (spread reported). Comparison on magnitudes. Also reported: centre
  curvatures, w/h, peak-to-valley, lift above the table (flat cases).
- A value **agrees** if within +-25 % of the measured value; a case **reproduces the measurements** if
  >= 12 of 15 agree, step-5 D among them.
- **Gap closed** at step 5 (D): f = ln(D_lin / D_case) / ln(D_lin / D_meas) with D_lin = 12,661.9 um
  (phase A, h = 12.5 mm) and D_meas = 459.75 um; f = 1 closes the gap, f = 0 does nothing, f > 1
  overshoots. Split: f_NL from case (i); f_support = ln(D_(i) / D_(ii)) / ln(D_lin / D_meas) per support.
- Shape at step 5: |L|/|D| and |S|/|D| against the measured 0.94 and 0.55.

## Verdict rules (fixed)

- "**Nonlinearity explains the gap**" only if case (i) reproduces the measurements (rule above).
- "**Gravity/support explains the gap**" only if one of the four support cases (with the nonlinear
  model) reproduces the measurements; the case is named, and it is stated that its support is assumed.
- Otherwise "**neither explains the gap**", with f_NL and each f_support reported, and the best case
  named. If a support case reaches step-5 D within +-25 % but fewer than 12 of 15 values, this is
  reported as "matches the final value only".
- Two-branch rule (above): if two stable states exist, each is judged; a verdict reached on one branch
  only says so.

## Not allowed after the first comparison run

Changing model NL, the layer data, the path rules, the reporting mesh, the support cases, the penalty
rule, the quantities, the agreement thresholds or the verdict rules; dropping a reported item.
