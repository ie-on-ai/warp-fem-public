# 05 protocol: Chen et al. 2022 multi-die FOWLP wafer, comparison with the measurements

Written before any run whose output is compared with the paper's measurements or with the
paper's own simulations (any run of the wafer model with the Fig. 7 package map, elastic or
viscoelastic). It is not changed after the first such run. Its SHA-256 is recorded in
`results/05/protocol.sha256` when written. Public paper only: C. Chen, M. Su, R. Ma, Y. Zhou, J. Li,
L. Cao, *Materials* 15(5):1683 (2022), doi:10.3390/ma15051683, CC BY 4.0. No company data.

## What was known when this was written

Stated so that nothing below can be read as blind.

- **The paper's numbers.** Measured 0.160 / 0.887 / 0.620 mm after PI 2 cure / moulding / grinding
  (Fig. 11; Figs. 8c and 10c give the same first two as map ranges, 159.5 and 886.7 µm). The paper's
  elastic FE: 0.175 (PI step) and 2.247 mm (moulding); its viscoelastic FE: 0.172 / 1.473 / 1.022 mm.
- **The closed-form check runs** (`scripts/chen_staged_check.py`, elastic, protocol stack and history
  below, but a laterally uniform laminate instead of the package map) printed: **step 1 = 0.1600 mm**
  (native Poisson ratios). Step 1 has no dies, so this is also the elastic step-1 value of model P below:
  **the step-1 comparison of the elastic model is not blind.** The film-stack choice ("stacked", below)
  was made before that run, from the wording of sec. 2.2 and from the paper's own PI-step value (0.175 mm,
  which a hand Stoney estimate reproduces with 16 µm of PI-equivalent and no SiO₂).
  The same runs gave, for a laminate with populated fraction 1 everywhere, step 2 = 1.681 and step 3 =
  1.113 mm; with EMC only (fraction 0), 2.862 and 1.779 mm. Model P (area-weighted populated fraction
  about 0.8, rim of EMC only) is expected between these: the elastic model will be about twice the
  measured 0.887 mm after moulding.
- **The viscoelastic implementation has been verified** (`scripts/chen_ve_verify.py`,
  `results/05/ve-verify.json`) on a block of EMC and of PI: relaxation exact to 1e-14; constant-rate
  cooling (125/120 → 25 °C in 3 h) against the exponential-integral closed form, second order, end error
  6.4e-4 (EMC) at 60 steps, 1.6e-4 at 120. In that test a fully constrained EMC block keeps 75 % of the
  stress an elastic block with the glassy modulus E₀ would carry.
- **The homogenisation check** (`scripts/chen_patch_check.py`, 3 × 3 package patch, elastic): the
  iso-strain (Voigt) homogenised curvature of the central package is **5.2 / 4.2 / 4.7 % below** the resolved-die
  value after moulding at h = 3 / 1.5 / 1 mm, and 4.7 / 4.1 / 4.8 % below after grinding (identical
  before the dies).
- Nothing else was run: no wafer run with the package map, no viscoelastic wafer run (a cost run on a
  uniform laminate printed timings only), no calibration, no sensitivity.

## Data (fixed)

| Step | Measured (mm) | Source | Method |
|---|---|---|---|
| 1, after PI 2 cure | 0.160 | sec. 3.3, Fig. 8c, Fig. 11 | T-MAP (Fogale Nanotech), carrier 1 on top |
| 2, after moulding | 0.887 | sec. 3.3, Fig. 10c, Fig. 11 | not named |
| 3, after grinding | 0.620 | sec. 4.1, Fig. 11 | not named |

Sign: "carrier 1 is at top and crying face is positive". Figs. 8c and 10c are peak-to-valley ranges
over the wafer. Sample count, support, edge exclusion and measurement temperature are not stated
(temperature assumed 25 °C).

## Quantities (fixed)

- Coordinates: wafer centre at x = y = 0, z = 0 the outer face of carrier 1, films and mould above.
- **W** = max − min of w over the outer face of carrier 1 (every node of that face in the quarter
  model, radius 150 mm), at 25 °C at the end of each step, **signed + when w(edge) > w(centre)** in these
  coordinates (a dome when carrier 1 is on top, the paper's positive "crying face"). Also reported:
  W_edge = mean over the edge nodes of w − w(centre).
- **w/t** = |W| divided by the total thickness at that step (0.794 / 1.294 / 1.044 mm).

## Protocol model P (fixed)

`scripts/chen_fowlp.py`, `wafer_model()` + `history_P()`; runs by `scripts/chen_run.py`.

- **Geometry.** Quarter wafer, R = 150 mm, O-grid of Q2 hexahedra (inner square 0.55 R). Element rows in
  z: carrier 1 (one element), films (one element, five sub-layers), mould 0–250 µm and mould 250–500 µm
  (one element each); every sub-layer integrated by its own Gauss points (3 × 3 in-plane, 2 through each
  sub-layer, 3 in the carrier). Symmetry u_x = 0 on x = 0, u_y = 0 on y = 0, u_z = 0 at the centre node of
  the outer face.
- **Stack, bottom to top.** Si carrier 1 775 µm (sec. 3.3). SiO₂ 3 µm whose top 2 µm hold RDL 1 (Cu).
  PI 1 5 µm. RDL 2 4 µm (Cu in a PI fill). PI 2 7 µm on top of RDL 2 ("stacked", 19 µm of films; sec. 2.2
  "5 µm PI 1, 4 µm RDL 2, and 7 µm PI 2 were made"; Table 2). Bump + underfill under each die with the
  bump heights of Table 1 (75 / 25 / 47 µm) and the equivalent properties of Table 8; dies 1/2/3 of
  Table 1 (250 / 350 / 200 µm); EMC to 500 µm above the films (sec. 2.2).
- **Grinding** (sec. 2.2, "ground to 250 µm"): everything more than 250 µm above the films is removed at
  25 °C. Dies 1 and 2 are then 175 and 225 µm thick; die 3 keeps 200 µm under 3 µm of EMC. (The die and
  bump heights exceed 250 µm, so the text cannot mean EMC only; stated as our reading.)
- **Package map** (Fig. 7): 98 packages of 12 × 12 mm per quarter, 11/11/11/11/10/10/9/8/7/6/4 per
  row from the x axis up, i.e. every package whose outer corner lies within r ≤ 142 mm. Outside the map:
  EMC only. Die area fraction in a package 52/144 (Table 1). The die positions of Fig. 1b are used only
  for the patch check and the visuals.
- **Homogenisation (ours).** In each mould sub-slab, iso-strain (Voigt) mixing of Si, the three
  bump/underfill equivalents and EMC by area, weighted by the fraction of each element's area that lies
  inside the package map. Copper RDL: area fraction **f_Cu = 0.30 (assumed; not given)** in parallel
  with SiO₂ (RDL 1) or PI (RDL 2).
- **Materials.** Table 7: Si 131 GPa / 2.8 ppm/°C / 0.28; Cu 125 / 17 / 0.34; SiO₂ 73 / 0.5 / 0.30;
  PI 2.5 / 54 / 0.30; EMC 19 / 7 below Tg, 22 above / 0.26, Tg 143 °C (sec. 3.2). Table 8 for the
  bump/underfill layers (in-plane E, ν, CTE; transverse E_z, G_xz). Thin-film row: plane-stress law with
  transverse modulus E_Si · t_row / t_carrier (as results/04); mould rows: plane-stress in-plane law with
  their own transverse moduli; carrier: 3-D Hooke.
- **Stress-free temperatures, from the process as the paper states them, not tuned:** PI 120 °C
  ("the curing temperature of PI"); dies, bump/underfill and EMC 125 °C ("the curing temperature of
  EMC"). Not stated, so assumed: SiO₂ and Cu stress-free at 25 °C (deposited and plated on the flat
  carrier; their thermal mismatch vanishes at every 25 °C measurement, only their stiffness acts);
  carrier stress-free at 25 °C. Each part is stress-free on the shape the assembly has when it is added
  (element birth on the deformed shape).
- **Thermal history** (sec. 3.3, "cured under the conditions shown in Table 5/3 and then cooled to 25 °C
  for 3 h", read as a linear 3-h cooling): 25 → 120 °C in 10 min (assumed), PI born, 120 → 25 °C in
  3 h, **step 1**; 25 → 125 °C in 10 min (assumed), dies + bump/underfill + EMC born, 125 → 25 °C in
  3 h, **step 2**; grinding at 25 °C, removal at once, **step 3**.
- **Elastic P:** Table 7 moduli, one solve per temperature change.
- **Viscoelastic P (VE-P):** EMC (Table 4, E∞ 1.1 GPa, Fig. 5a WLF C1 = −2.45104e7, C2 = −1.87386e8,
  Tref 140 °C) and PI (Table 6, E∞ 700 MPa, Eq. 10, Tref 195 °C) as generalised Maxwell materials with
  the tensile relaxation applied to the whole in-plane plane-stress tensor (constant Poisson ratio,
  assumed), transverse terms elastic at E₀; recursive update; 6 steps per heating, **120 steps per 3-h
  cooling**. All other materials elastic.
- **Reporting mesh: n = 16** (16 elements along the inner square's side). The verdicts use n = 16;
  the Richardson estimate from the mesh study is reported beside it.

## Agreement rules (fixed)

- A model value **agrees** with a measured value if |W_model − W_meas| ≤ 0.25 W_meas (as results/04).
  Each step is reported with its ratio to the measured value.
- **The primary verdict is on VE-P** (the paper's own claim is that viscoelastic EMC predicts the
  warpage). VE-P **reproduces the measurements** if all three steps agree; **partly** if step 1 and one
  of steps 2–3 agree; otherwise it does not. The same rule is reported for elastic P.
- **Against the paper's own simulations:** our replica runs (secondary run 1) **reproduce** a paper FE
  value if within ±10 %, **agree roughly** if within ±25 %.
- **Small deflection:** if w/t > 0.3 at a step, that step is flagged "outside the small-deflection
  range; a geometrically nonlinear solve is needed and was not run". The comparison is still reported.

## Secondary runs (fixed list; reported, no verdict on P; any not run is reported as not run)

1. **The paper's own single-reference-temperature runs** (sec. 3.3, `history_paper`), elastic and
   viscoelastic, n = 16: PI step with everything stress-free at 120 °C, three readings of "the effect of
   RDL in silicon and PI 1 was not considered": (a) Si + 16 µm PI, (b) Si + SiO₂ 3 µm + 16 µm PI,
   (c) Si + SiO₂ + 12 µm PI (no Cu in any); compared with 0.175 (elastic) and 0.172 (viscoelastic).
   Moulding: Si + 16 µm PI + mould, everything stress-free at 125 °C, cooled in 3 h, then ground at 25 °C;
   compared with 2.247 (elastic) and 1.473 / 1.022 (viscoelastic).
2. **Alternative thermal history** (VE): the full cure schedules, PI born at 120 °C then 200 °C for
   60 min (Table 5); EMC born at 125 °C, 10 min, then 150 °C for 60 min (Table 3); 10-min ramps
   (assumed); cooling as P.
3. **Bounds on unstated inputs** (elastic and VE, n = 12): films "embedded" (PI 2 7 µm measured from
   PI 1, 15 µm of films); f_Cu = 0 and 0.6; SiO₂ stress-free at 300 °C (deposition temperature not
   stated; typical of PECVD, assumed); Cu stress-free at 120 °C (born with the PI); grinding read as
   "EMC removed down to the top of the tallest die" (375 µm); the moulding cooling in 10 min instead of
   3 h (VE only).
4. **The paper's EMC variants** (simulation only, VE, n = 12): EMC_2 (8/30 ppm/°C) and EMC_3 (10/40),
   against 1.679 and 2.359 mm (Fig. 12a); mould thickness 400 / 450 / 550 / 700 µm against 1.289 /
   1.385 / 1.553 / 1.749 mm (Fig. 12b).
5. **Debond** (simulation only, elastic, n = 12, sec. 4.3): carrier 2 (Si or glass 71.5 GPa /
   8.4 ppm/°C / 0.22) bonded on the ground wafer at 180 °C, cooled to 25 °C, carrier 1 released;
   thickness 700 / 800 / 900 / 1000 µm against Fig. 13a (Si 2.630 / 1.461 / 1.298 / 1.167; glass −3.170 /
   −2.046 / −1.834 / −1.750 mm, "carrier 2 is at the top"). Built on a mesh without the ground-off mould
   (elastic path independence; checked by step 3 against the full mesh).

## Checks (fixed)

- (a) Closed-form staged check (laminate theory), done before this protocol: ≤ 5.6e-5 at n = 4, 8, 12.
- (b) Viscoelastic verification, done before this protocol (above).
- (c) Homogenisation: the patch check, elastic at h = 3, 1.5 and 1 mm, viscoelastic (VE-P history) at
  h = 3 mm. **W_hc = W × (κ_resolved / κ_homogenised)** of the central package (step 2 ratio for step 2,
  step 3 ratio for step 3; elastic ratio at h = 1 mm for elastic P, viscoelastic ratio at h = 3 mm for
  VE-P) is reported beside P as a homogenisation-corrected estimate, with no separate verdict.
- (d) Mesh study of P: elastic n = 8, 12, 16, 24, 32; VE n = 8, 12, 16, 24. Observed order and
  Richardson estimate from the three finest levels. Through-thickness: two elements in the carrier and
  in each mould row, and 3 Gauss points per sub-layer, at n = 12.
- (e) Time steps (VE, n = 12): 30 / 60 / 120 / 240 steps per cooling.
- (f) w/t at every step.
- A level estimated above the 14 GB per-solve budget, or above 60 min per run, is not run and is
  reported as not run.

## Calibration with hold-out (fixed; a trend test, not a physical calibration)

- **One parameter: the EMC CTE below Tg, α₁** (read value 7 ppm/°C). Every EMC point stays below Tg in
  the history of P, and the models are linear, so W at steps 2 and 3 is exactly affine in α₁: the fit is
  solved from two runs (α₁ = 7 and 0 ppm/°C).
- **Fit on step 2** (moulding, 0.887 mm), **predict step 3** (grinding, 0.620 mm). Step 1 does not
  depend on α₁ and stays a pure prediction.
- Done separately for elastic P and VE-P, n = 16.
- The fitted α₁ is reported against the physical range ±30 % (4.9–9.1 ppm/°C); outside it the fit is
  "not physical".
- **Hold-out passes** if the predicted step 3 agrees (±25 %).

## Sensitivities (fixed)

- Model VE-P, n = 12 (cost; its mesh error against n = 16 is reported). Outputs: W after grinding
  (step 3) and after moulding (step 2).
- Inputs: EMC shift (all relaxation times scaled together, ±0.25 decade of log aT), EMC WLF slope (scale,
  ±5 %), EMC Prony moduli (scale on E∞ and all Eᵢ, ±5 %), EMC α₁ (±5 %), die thickness (all three scaled,
  ±1 %, so die 3 stays below the grinding plane), PI shift (±0.25 decade).
- **Method: central finite differences** (the viscoelastic history update runs on the host between
  solves, outside a warp tape). A second step of half the size on the EMC shift and on the die
  thickness checks the differences.
- Reported: normalised S = (θ/W) dW/dθ for the scale-type inputs; dW per decade for the shifts.

## Not allowed after the first comparison run

Changing model P, its stress-free temperatures or history, the reporting mesh, the quantities, the
agreement thresholds, the calibration parameter or split, the secondary-run list or the check
definitions; dropping a reported item.
