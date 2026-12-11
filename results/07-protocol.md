# 07 protocol: Chen et al. 2022 wafer, geometric nonlinearity and support/gravity

Written before any nonlinear run of the wafer model along model P's history (the
comparison runs). Not changed after the first such run; SHA-256 in `results/07/protocol.sha256`.
Public paper only: C. Chen et al., *Materials* 15(5):1683 (2022), doi:10.3390/ma15051683, CC BY 4.0.
No company data.

## Question

05's staged FEM (linear kinematics) gives 1.493 / 1.006 mm (viscoelastic) and 1.760 / 1.159 mm (elastic)
after moulding / grinding against 0.887 / 0.620 mm measured, at w/t ≈ 1. How much of the gap does
geometric nonlinearity explain, how much gravity on the measurement support, and does the wafer
bifurcate towards a cylinder-like shape (the measured map of Fig. 10c is oval)?

## What was known when this was written

- 05 (`results/05-chen2022-fowlp.md`): the values above; step 1 0.1600 (elastic) / 0.1284 mm (VE)
  against 0.160 measured.
- 06 (Hu panel, `results/06-hu-nonlinear.md`): the same plate method; there, nonlinearity and assumed
  supports changed W by large factors but did not reach the measurements.
- **Verification runs of this code before the protocol** (none along P's history with von Kármán terms):
  - (c) free Si disc (R 150, h 0.775 mm) with a 5-µm film: bifurcation at ē_cr = 1.474 (h = 15 / 10 /
    7.5 / 5 mm agree to 2e-3); published (US 6,781,702 B2 eqs. 47–50): Ritz 1.479, Masters–Salamon /
    Freund 1.381. Small-load curvature equals laminate theory (0.0271 against 0.02708).
  - (b) the linear plate (no von Kármán terms) along P, elastic, h = 15 mm: 0.1600 / 1.7614 / 1.1597 mm
    (05's solids at n = 16: 0.1600 / 1.7596 / 1.1587).
  - A hand estimate: the linear step-2 mean curvature (2W/R² = 1.3e-4 /mm, VE) is about 0.6 of the
    disc's bifurcation curvature for this thickness, i.e. below bifurcation, in the strongly nonlinear range.
- **The measured shape**, read from Fig. 10c (`scripts/chen_nl_fig10.py`, `results/07/fig-shape.json`,
  colour map back to heights through its colour bar, quadratic fit): principal curvatures 0.088 and
  0.037 1/m, **ratio K2/K1 = 0.42**, the larger one about 14° from the x axis of the figure. Fig. 8c (step 1)
  could not be read reliably by the same method (the fit returns a saddle; not used).

## Model NL (fixed)

`scripts/chen_nl_plate.py` + `scripts/chen_nl_run.py`.

- Classical laminated plate about z = 0 (outer face of carrier 1; w is its deflection, as 05) with von
  Kármán kinematics; C1 Bogner–Fox–Schmit elements on a square grid over the wafer, imported from
  `scripts/hu_nl_plate.py` (not edited); the circle R = 150 mm by cut-cell integration (6 × 6 Gauss
  points per cell; points outside carry 1e-6 of the stiffness, no load, no mass; cells entirely outside
  carry nothing and their nodes are fixed).
- **Model P of 05, unchanged:** the same stack, materials (Table 7/8), RDL Cu fraction 0.30 (assumed),
  package map (98 per quarter, Fig. 7), iso-strain homogenisation (per Gauss point, populated or EMC
  rim), stress-free temperatures (PI 120 °C; dies, bump/underfill, EMC 125 °C; SiO₂ and Cu 25 °C,
  assumed), thermal history (`history_P`: 10-min heating, 3-h cooling, grinding at 25 °C by removal), each
  group born stress-free in the plate's state at its birth (von Kármán strains and curvatures at birth).
- **Elastic (EL):** Table 7 moduli; Newton per temperature substep (≤ 5 °C, halved on failure).
- **Viscoelastic (VE):** EMC and PI as in 05 (Prony Tables 4/6, WLF Fig. 5a / Eq. 10, constant ν),
  carried into the plate by through-thickness resultants of the Prony history per Gauss point (exact
  under 05's assumptions); **60 time steps per 3-h cooling** (05 used 120; checked by one run at 120),
  6 per heating.
- **Imperfection:** stress-free initial shape breaking every symmetry, amplitude 1 µm. Full wafer.
- **Stability:** inertia of the tangent (negative pivots of an LDLᵀ with symmetric permutation) at every
  converged substep (EL) or every 5th step (VE) and at every record, lowest three eigenvalues at every
  record; on a negative pivot, the state is perturbed along the lowest eigenvector (both signs) and the
  stable neighbour of lower energy is kept (logged).
- **Reporting mesh: h = 7.5 mm.** Mesh study: EL h = 15, 10, 7.5, 5; VE h = 15, 10, 7.5.

## Cases (fixed)

- **(i) free**, no gravity: the reporting case for the effect of nonlinearity.
- **(ii) gravity on assumed supports**, at the 25 °C state of each measured step, from the free state
  (process history free; the support acts only at measurement); viscoelastic materials respond with
  their instantaneous modulus about that state. The paper describes no support for any step; for step 1
  it states "The top side was carrier 1", taken for all steps (assumed). Supports, all **assumed**:
  - **chuck**: the wafer lying on a flat rigid table (mould side down), unilateral penalty contact;
  - **pins**: three pins under the mould side at r = 142.5 mm, 90/210/330°, bilateral springs;
  - **chuck_flip** (bound): on a flat table with carrier 1 down.
  Densities (not in the paper, typical values, **assumed**): Si 2.33, Cu 8.96, SiO₂ 2.20, PI 1.42,
  EMC 1.97, bump/underfill layers 1.70 g/cm³. Gravity 9.81 m/s², ramped in 16 steps.
- **Penalties:** chuck 10 N/mm³, pins 1e5 N/mm; check: both × 10 at h = 10 mm (EL), W changes by
  ≤ 1e-3 relative or the change is reported.

## Quantities (fixed)

- **W** per step exactly as 05: max − min of w over the disc (all inside Gauss points, 720 rim points and
  the centre), signed + when the rim mean is above the centre (the paper's crying face with carrier 1 on
  top). Under gravity the same, from the deformed shape on the support (no tilt removal).
- **Shape:** principal curvatures K1, K2 (|K1| ≥ |K2|) of a quadratic fit over r ≤ 75 mm and **K2/K1**;
  compared with Fig. 10c's 0.42 at step 2 (approximate reading). **Bifurcated** = a negative pivot met on
  the path, or K2/K1 < 0.8 at a record.
- **Gap fraction** per case and step: f = ln(W_lin / W_case) / ln(W_lin / W_meas), W_lin = 05's linear
  value of the same material model (EL: P-el-n16, VE: P-ve-n16). f = 1: the case closes the gap; 0: no
  effect; < 0: it widens it.

## Agreement and verdict rules (fixed)

- A case **agrees** at a step if |W − W_meas| ≤ 0.25 W_meas (05's rule). Each value is reported with its
  ratio to the measurement, to 05's linear value and to the paper's FE.
- Primary verdict on **VE**, h = 7.5. **Nonlinearity explains the gap** if the free VE case agrees at
  steps 2 and 3; **support/gravity explains it** if free VE does not but a support case does at both
  steps; **neither** otherwise. Elastic reported the same way. Partial effects are given by the gap
  fractions.
- If no case agrees, that is the result; nothing is tuned.

## Verification (fixed)

- (a) Small-load limit: VE and EL with every CTE × 1e-3: W / 1e-3 equals the linear plate to ≤ 1e-3.
- (b) Linear plate against 05's solids at every step (EL and VE, h = 7.5); differences reported with
  their cause (plate reduction: no free-edge or transverse effects).
- (c) Disc bifurcation against US 6,781,702 B2 eqs. 47–50 (done before the protocol, above).
- (d) Mesh study as above; time steps 60 / 120 at h = 10 (VE).

## Not allowed after the first comparison run

Changing model NL, the imperfection, supports, densities, penalties, quantities, thresholds, the gap
fraction or the verdict rules; dropping a reported item.
