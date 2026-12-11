# 04 protocol: Hu et al. 2026 RDL-first FOPLP panel, comparison with the measurements

Written before any run whose output is compared with the paper's measurements or with the
paper's simulations. It is not changed after the first comparison run (`scripts/hu_run.py forward …`
on the reporting mesh). Its SHA-256 is recorded in `results/04/protocol.sha256` when written.
Public paper only: C.-P. Hu et al., *Sci. Rep.* 16:27324 (2026), doi:10.1038/s41598-026-47275-2,
CC BY 4.0. No company data.

## What was known when this was written

Stated so that nothing below can be read as blind:

- **A closed-form estimate.** A laminate (Stoney-type) calculation of the paper's stack, by hand
  before any FEM: with the paper's Table 3 RM equivalents over the whole layer, all RDL at 230 °C,
  the corner deflection after step 5 is about **28.8 mm**; the measured value is 0.460 mm and the
  paper's own simulations give 0.336 to 0.517 mm. Step 1 (WAL only) is about 0.21 mm.
- **A smoke test of the code** (h = 50 mm, 3-D solid films, before the solver fix below) printed the
  step values of the protocol model P (step 5 corner 11.9 mm) and of the paper's "actual" setting with
  Fig. 5 regions (25.0 mm). The closed-form check case (whole-layer P, all ν = 0.30) gives 11.08 mm.
- **So the outcome of the main comparison is expected:** the model will be one to two orders of
  magnitude above the measurements from step 2 on, and far outside the small-deflection range. The
  protocol fixes the definitions and the verdict rules anyway, and nothing in it may be changed after
  the comparison runs.
- **A solver issue, found and fixed before this protocol.** With the films as 3-D solid elements, the
  panel stiffness matrix has a condition number near 1e16; different fp64 solvers scattered by 1e-2 to
  0.5 on the closed-form check (`results/04/staged-check-solid-films.log`, `…-scaledLU.log`, and dense
  Cholesky). Fix: every layer above the glass is a plane-stress layer (exact in-plane law of a thin
  film, σ_zz = 0) with a decoupled transverse modulus E_t = E_glass · t_layer / t_glass. The closed-form
  check then passes at ≤ 4.5e-5 (`results/04/staged-check.log`).
- Nothing else about the comparison was run: no mesh study, no paper-setting run on a fine mesh, no
  gradient, no calibration.

## Data (fixed)

Measured maximum warpage, µm (Fig. 12 data labels; step 5 also in Table 5). The measurement method,
support, temperature and sample count are not stated in the paper.

| Step | Layers added | Long (L) | Short (S) | Diagonal (D) |
|---|---|---|---|---|
| 1 | WAL + release ("equivalent layer") | 30.9 | 47.8 | 45.41 |
| 2 | RP1 | 26.2 | 30.9 | 41.83 |
| 3 | RM1 + RP2 | 39.8 | 28.3 | 30.36 |
| 4 | RM2 + RP3 | 213.9 | 98.1 | 161.73 |
| 5 | RM3 + RP4 | 434.2 | 251.3 | 459.75 |

The paper's own simulations (Fig. 12, 9 mm mesh) for its three settings are copied in
`scripts/hu_foplp.py` (`PAPER_SIM`).

## Quantities (fixed)

- Coordinates: centre of the panel at x = y = 0; x along the 600 mm side, y along the 700 mm side.
- Following Fig. 11: **L** = w(±300, 0) − w(0, 0) (midpoints of the long edges), **S** = w(0, ±350)
  − w(0, 0) (midpoints of the short edges), **D** = w(±300, ±350) − w(0, 0) (corners). w on the
  bottom of the glass, µm, after cooling to 25 °C at the end of each step. Reported signed.
- The paper's values carry no sign and no sign convention. **Comparison is on magnitudes** |L|, |S|,
  |D|. The model's signs are reported next to them.
- **w/h** = max over the bottom surface of |w − w(0, 0)| divided by the total thickness 1.1428 mm.

## Protocol model P (fixed)

- `scripts/hu_foplp.py`, `scenario_process()`, quarter panel, Q2 hexahedra, one element through the
  glass, one per thin layer, plane-stress thin layers with E_t as above. Symmetry u_x = 0 on x = 0,
  u_y = 0 on y = 0; u_z = 0 at the bottom centre (the paper constrains the bottom centre node).
- **Stress-free temperatures from the process, as the paper states them, not tuned:** WAL deposited
  at 360 °C; release layer applied at 230 °C; dielectric cured at 230 °C; copper electroplated at
  room temperature, 25 °C. Each part is stress-free on the shape the assembly has at that temperature
  (element birth on the deformed shape, as in 03).
- **Process sequence** (Fig. 9, with the two RDL constituents separated): glass + WAL at 360 °C → 230 °C,
  release born → 25 °C (step 1) → 230 °C, RP1 born → 25 °C (step 2) → Cu of RM1 born at 25 °C →
  230 °C, dielectric of RP2 and the RM1 fill born → 25 °C (step 3); the same for RM2/RP3 (step 4) and
  RM3/RP4 (step 5).
- **Homogenisation (ours):** inside the Fig. 5 Cu regions an RM layer is copper (area fraction f from
  Table 1: 0.266 / 0.1043 / 0.0539) in parallel (iso-strain, Voigt) with the dielectric fill (1 − f);
  outside the regions, dielectric only. Constituents from Table 3 (Cu 120 GPa / 17 ppm / 0.36,
  dielectric 3.5 / 65 / 0.30, WAL 112 / 2.9 / 0.24, release 3.54 / 3.78 / 0.23, glass Glass_1
  77 / 3.8 / 0.22). The Table 3 "RM equivalent" rows are not used in P.
- Geometry from Figs. 5 and 6; the gap between the two middle top strips (not dimensioned) is
  assumed 31.1 mm.
- **Reporting mesh: h = 12.5 mm** (graded through the Fig. 5 region edges). The verdicts use the
  h = 12.5 mm values. The Richardson estimate from the mesh study is reported beside them.

## Agreement rules (fixed in advance)

- A model value **agrees** with a measured value if its magnitude is within ±25 % of it. (The paper's
  own claimed mean error is 23.8 %.) Each of the 15 values is reported with its ratio to the measured
  value.
- **P reproduces the measurements** only if at least 12 of the 15 values agree, the step-5 diagonal
  among them. Otherwise it does not.
- Also reported: the mean absolute relative error over the 15 values, and over steps 1–3 and 4–5.
- **Small deflection:** if w/h > 0.3 at a step, that step is flagged "outside the small-deflection
  range; a geometrically nonlinear solve is needed and was not run". The comparison is still reported
  for that step, with the flag. (Warp provides no geometrically nonlinear solid solver ready-made.)

## Secondary runs (fixed list, reported, no verdict on P)

1. **The paper's three settings** (`scenario_paper('actual' | 'eqref' | 'avgref')`): its Table 3 RM
   equivalents in the Fig. 5 regions, dielectric outside; WAL + release as one equivalent layer at
   360 °C (properties by the paper's volume rule, eqs. 21–23, computed by us); RP1 at 230 °C; the
   layers of steps 3–5 at the Table 4 temperatures. Compared with the paper's own simulations (45
   values, same ±25 % rule: "reproduces the paper's simulation" if ≥ 12 of 15 agree per setting) and
   with the measurements. Same mesh as P.
2. **Variants of P** (sensitivity, h = 25 mm): Cu stress-free at 230 °C (born with the fill); the RM
   mixture over the whole layer instead of the regions; the paper's 'actual' setting over the whole
   layer; transverse modulus ×0.1 and ×10; two elements through the glass.
3. **Element-type diagnostic** (no verdict): the paper's 'actual' setting with Q1 hexahedra (2 × 2 × 2
   Gauss points, four elements through the glass), h = 10, 9 and 8 mm, step-5 D, against the paper's
   mesh study (0.369 / 0.517 / 0.570 mm, Fig. 10a). Question: does a low-order element on this panel
   give the paper's magnitude and its growth with refinement.
4. **Film stress** (no verdict): closed-form interior stress in RM1 after step 5 for the three paper
   settings, against the paper's maximum von Mises stress (239.3 / 198.2 / 157.1 MPa, actual /
   average / equivalent).

## Checks (fixed)

- (a) Closed-form staged check: done before this protocol (above).
- (b) Mesh study of P: h = 50, 35.4, 25, 17.7, 12.5 mm, all 15 step values; observed order and
  Richardson estimate from the three finest levels.
- (c) Cross-code: scikit-fem (12.0.2, physicsnemo venv, read-only) re-implements the staged solve,
  the two-part cells and the thin-layer law, on the h = 50 mm mesh of P with the per-cell material
  data exported from the warp model. Pass if every stage's L, S, D agree to ≤ 1e-4 relative.
- (d) w/h at every step, as above.

## Calibration with hold-out (fixed; a trend test, not a physical calibration)

- **One parameter: the dielectric CTE** (`diel_cte`, read value 65 ppm/K). It is the input that
  scales the thermal force of every RDL step, and W is exactly affine in it (it enters only the loads),
  so the fit is a linear least-squares problem solved from two forward runs (65 and 0 ppm/K).
- **Fit on steps 2 and 3** (6 values: L, S, D), **predict steps 4 and 5** (6 values). Step 1 is left
  out because the dielectric is not yet present. Residuals in µm, equal weights; the measured
  magnitude takes the sign of the uncalibrated model at that step.
- **No bound is imposed**, because the expected gap is larger than any plausible bound. The fitted
  value is reported against the physical range 45.5–84.5 ppm/K (±30 %); outside it the fit is
  "not physical".
- **Hold-out passes** if at least 5 of the 6 predicted values agree (±25 %). Mesh: h = 12.5 mm.
- One run, no other parameters, splits or weights.

## Gradients (fixed)

- Model P, h = 25 mm (cost; its mesh error against h = 12.5 mm is reported). Tape + adjoints through
  all stages, as 03. Outputs: step-5 L, S, D. Inputs: dielectric CTE and modulus, Cu CTE and modulus,
  WAL CTE and modulus, release CTE and modulus, glass CTE and modulus, the temperatures 230 °C
  (dielectric), 360 °C (WAL), 230 °C (release), and a scale on the Table 1 Cu coverages.
- Finite-difference check on two inputs: dielectric CTE (load-type) and glass modulus
  (stiffness-type), central differences with relative steps 1e-2 and 1e-3.
- Normalised sensitivity S = (θ/W) dW/dθ; for temperatures per 1 % of (T − 25 °C).
- No post-debond quantity exists in the paper's RDL-first case (it ends at RP4 on the carrier; no
  die, mould or debond step is simulated or measured there).

## Not allowed after the first comparison run

Changing model P, the reporting mesh, the quantities, the agreement thresholds, the calibration
parameter or split, the secondary-run list or the cross-code pass rule; dropping a reported item.
