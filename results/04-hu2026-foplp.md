# 04: The Hu et al. RDL-first FOPLP panel in warp.fem: staged model, fixed protocol, checks, comparison, gradients

Re-run 2026-12-11. Apple M5 Max (18 cores, 64 GB), CPU only, warp-lang 1.19.0, Python 3.12, scipy 1.18.1,
numpy 2.5.4; scikit-fem 12.0.2 from the physicsnemo venv for the cross-code check (read-only use).
Nothing new was installed. Public paper only: Hu et al. [1]
(CC BY 4.0). **No company data.**

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result.**

- **Model.** The paper's RDL-first panel: 600 × 700 mm glass carrier 1.1 mm, WAL, release layer and
  seven RDL layers in five process steps, as a staged quarter model in warp.fem (Q2 hexahedra,
  element birth on the deformed shape, 11 solved stages). Stress-free temperatures fixed from the
  process as the paper states them (WAL 360 °C, release and dielectric 230 °C, Cu plated at 25 °C),
  not tuned. RM layers are Cu + dielectric fill in parallel inside the Fig. 5 regions. There is no
  die, mould or debond step in this case of the paper. Protocol hashed before any comparison run.
- **Checks.**
  - Closed-form staged check: ≤ 4.5e-5 at every stage.
  - scikit-fem cross-code: ≤ 3.0e-5 at every stage.
  - Mesh h = 50 → 12.5 mm: every value within 4.5e-5, converged; the differences are round-off, so
    no Richardson estimate applies.
  - Small deflection: w/h = 0.19 at step 1, then **2.5 to 11** (P) and up to 22 (paper settings).
    The linear result is not valid from step 2 on; no nonlinear solve was run.
  - A 3-D solid-film version was ill-conditioned (errors up to 0.5 between fp64 solvers). Thin layers
    are therefore plane-stress layers.
- **Against the 15 measured values: P fails.** None agrees within ±25 %. Ratios are 2.6 to 218;
  step-5 diagonal 12.66 mm against 0.460 mm (×27.5). At step 1, the only step in the linear range,
  the ratio is 2.6 to 4.7. Hand Stoney and laminate estimates give the same numbers within 1 %, so
  this is not a unit or input error: 9.1 µm of the stated dielectric (62.7 MPa) alone gives 3.05 mm,
  against 41.8 µm measured after step 2.
- **The paper's own simulations are not reproduced.** Rebuilt with converged elements, its three
  settings give 24.97 / 17.83 / 10.68 mm at step 5, against its 0.517 / 0.428 / 0.336 mm (32 to 48
  times). Fully integrated linear hexahedra at its mesh sizes give 0.89 / 1.11 / 1.37 mm and grow by
  ×1.539 from 10 to 8 mm; its results grow by ×1.545. That fits element locking (by reproduction, not
  proof). Its film stresses, a membrane quantity, are reproduced: RM1 298.5 / 180.0 against
  239.3 / 198.2 MPa. Judged on all 15 values, its own simulations agree with 3 to 4 measurements.
- **Calibration with hold-out fails.** Dielectric CTE fitted on steps 2–3: 6.66 ppm/K (read 65;
  outside the physical range). Steps 4–5: 2 of 6 within ±25 %.
- **Sensitivities** (step-5 D, % per %, tape-adjoint gradients, checked by finite differences to
  ≤ 5e-9 for the dielectric CTE and ≤ 1.1e-4 for the glass modulus):
  - dielectric CTE +1.08, cure temperature +1.02, dielectric modulus +1.01;
  - glass modulus −0.97, glass CTE −0.14, Cu coverage −0.08;
  - everything else |S| ≤ 0.055.
- **What explains the gap.**
  - The paper's simulated agreement: the discretisation.
  - Our model against the measurements: not an input error. The candidates are the unknown
    measuring method and support (the earlier rough gravity estimate was not re-run, §5.5),
    large deflection (untested) and non-elastic material behaviour. The published
    information cannot decide between them.
- **Not done:** a geometrically nonlinear solve; gravity and support; the molding-first and debond
  case (no measured values given in the paper); a run of the paper's own software.

## 1. Setup

**What the paper's RDL-first case is.** A 600 × 700 mm glass carrier, 1.1 mm, with a silicon nitride
warpage-control layer (WAL), a release layer and seven RDL layers built up in five process steps
(Fig. 9). The paper reports measured panel warpage after each step (who measured it, and how, is not stated) and simulates it in Moldex3D with three
choices of stress-free ("reference") temperature (Table 4). **There is no die, no mould and no debond
step in the RDL-first case**; those belong to the paper's molding-first case (680 × 680 mm steel
carrier), for which the paper reports no measured value (it says a steel-carrier case "was compared
against experimental results" but gives no number). So this rebuild has no
post-debond quantity, and the brief's debond items do not apply (§9).

**Inputs**, each with its source (all in `scripts/hu_foplp.py`):

| Input | Value | Source |
|---|---|---|
| Panel | 600 (x) × 700 (y) mm; quarter model x ≤ 300, y ≤ 350 | Fig. 5 |
| Stack, bottom to top (µm) | glass 1100 · WAL 0.91 · release 1.56 · RP1 9.1 · RM1 9.1 · RP2 3.9 · RM2 5.2 · RP3 3.9 · RM3 5.2 · RP4 3.9 (total 1142.8) | Fig. 6 |
| Cu regions | per quarter: x 0–129.5 and 160.6–269.1 mm, y 8.4–271.5 mm; top strips y 285.3–324.7 mm | Fig. 5 dimensions (30.9, 139.4, 170.5, 25.3, 64.7, 78.5, 341.6 mm) |
| Gap between the two middle top strips | 31.1 mm | **assumed** (not dimensioned; equals the column gap; scaling Fig. 5 by pixels gives 30.9) |
| Cu area ratio | RM1 26.6 %, RM2 10.43 %, RM3 5.39 %, RP 0 % | Table 1 |
| Copper | 120 GPa, 17 ppm/K, ν 0.36 | Table 3 |
| Dielectric | 3.5 GPa, 65 ppm/K, ν 0.30 | Table 3 |
| Release layer | 3.54 GPa, 3.78 ppm/K, ν 0.23 | Table 3 |
| WAL (SiN) | 112 GPa, 2.9 ppm/K, ν 0.24 | Table 3 |
| Glass carrier (Glass_1) | 77 GPa, 3.8 ppm/K, ν 0.22 ("verified CTE of 3.8 ppm/°C") | Table 3, text |
| RM1/RM2/RM3 equivalents | 34.23/15.30/9.40 GPa, 33.88/37.60/38.76 ppm/K, ν 0.316/0.306/0.303 | Table 3 (paper-setting runs only) |
| WAL + release equivalent layer | 43.5 GPa, 3.457 ppm/K, ν 0.234 | **computed here** with the paper's volume rule (eqs. 21–23); the paper does not print it |
| Process temperatures | WAL 360 °C; release 230 °C; dielectric cure 230 °C; Cu electroplated at room temperature | text, "Process temperature settings"; Fig. 8 |
| Room temperature | 25 °C (end of every Fig. 8 profile); measurement temperature **assumed** 25 °C | Fig. 8 |
| Table 4 temperatures | steps 3/4/5: actual 230/230/230, equivalent 68.03/125.36/159.62, average 149.02/177.68/194.81 °C | Table 4 |
| Boundary condition | bottom centre node fixed (here u_z = 0 there, plus the two symmetry planes) | Fig. 7 |
| Measured warpage; the paper's simulations | 15 measured values; 45 simulated | Fig. 12 data labels, Table 5 |

**Two inconsistencies in the paper's inputs, noted, not resolved.**

- **The Table 3 RM equivalents do not follow from the Table 3 constituents.** The equivalent CTE is
  exactly 17 f + 40 (1 − f) for all three layers (33.882 / 37.601 / 38.760 against 33.88 / 37.60 /
  38.76): a dielectric CTE of 40 ppm/K, not the 65 of Table 3. The rule of mixtures with 65 gives
  52.2 / 60.0 / 62.4, and Schapery's rule, which the text cites, 20.6 / 26.6 / 33.3. The equivalent
  moduli fit 117.1 f + 3.09 GPa; Voigt with Table 3 gives 34.49 / 15.65 / 9.78.
- **Table 4's equivalent reference temperatures follow eq. 24** with the Table 3 dielectric at 230 °C
  and Cu at 25 °C: 73.2 / 125.3 / 160.7 °C here against 68.03 / 125.36 / 159.62 (Table 4). RM1
  differs by 5 °C.

**Measurement points (Fig. 11, fixed in the protocol).** With the panel centre at x = y = 0 and w on
the glass bottom: L = w(±300, 0) − w(0, 0) (midpoints of the long edges), S = w(0, ±350) − w(0, 0)
(midpoints of the short edges), D = w(±300, ±350) − w(0, 0) (corners). The paper's values carry no
sign; comparisons are on magnitudes. This reading of Fig. 11 matches the paper's own simulations:
their L/S ratio, 0.72 (average setting, step 5), is that of a bowl under this reading
(300²/350² = 0.73).

## 2. Model

**Protocol model P** (`scenario_process()`): every constituent is stress-free at its own process
temperature, on the shape the assembly has at that moment (element birth on the deformed shape, as
in 03). Stages, each solved:

| Stage | T (°C) | Born on this stage's shape | Measured after |
|---|---|---|---|
| g360 | 360 | glass alone, free expansion (analytic); WAL born on it | |
| a_rel | 230 | release layer | |
| step1 | 25 | | step 1 |
| b_cure | 230 | RP1 (dielectric) | |
| step2 | 25 | RM1 copper (plated at room temperature) | step 2 |
| c_cure | 230 | RP2 and the RM1 dielectric fill | |
| step3 | 25 | RM2 copper | step 3 |
| d_cure | 230 | RP3 and the RM2 fill | |
| step4 | 25 | RM3 copper | step 4 |
| e_cure | 230 | RP4 and the RM3 fill | |
| step5 | 25 | | step 5 |

**Homogenisation (ours).** Inside the Fig. 5 regions an RM cell holds two parts in parallel
(iso-strain, Voigt): Cu with fraction f (Table 1) and the dielectric fill with 1 − f, each with its
own birth stage. Outside the regions an RM layer is dielectric only. The paper's eq. 24 approximates
this with one temperature per layer; here the two constituents keep their own histories. The Table 3
RM rows are not used in P.

**The paper's three settings** (`scenario_paper()`), for comparison with its own simulations: WAL +
release as one equivalent layer born at 360 °C, RP1 at 230 °C, and the RM equivalent (Table 3, inside
the regions) and dielectric (outside them, and the RP layer) of steps 3–5 at the Table 4 temperature.

**Discretisation.** Q2 (27-node) hexahedra on a `fem.Hexmesh`, one element through the glass and one
per thin layer, graded in x and y through the Fig. 5 region edges (element size close to h), 3 × 3 × 3
Gauss points (exact on these box cells), fp64, SuperLU in symmetric mode as in 03.

**A solver problem, and the change that fixed it (before the protocol).** With every layer as a 3-D
solid, the stiffness matrix of a 700 mm panel carrying 0.9 µm layers is close to singular in fp64
(condition number of order 1e16, estimated from the through-thickness stiffness of the thinnest layer
against the panel's softest bending mode). The closed-form check (§4.1) then failed by 2.9e-3
(h = 50 mm; the h = 25 mm value was not re-run in the re-run of 2026-12-11, §4.1), and the error moved with the solver: Jacobi scaling, iterative
refinement and dense Cholesky gave other errors, up to 0.52 (§4.1). The thin layers are therefore
**plane-stress layers**: in-plane σ = E/(1 − ν²)[(1 − ν) ε + ν tr ε], the exact law of a thin film
(σ_zz = 0), with decoupled transverse terms σ_zz = E_t ε_zz, σ_xz = E_t ε_xz, σ_yz = E_t ε_yz and
E_t = E_glass · t_layer / t_glass. The transverse terms carry no load in a thin film; they only set a
shear-lag length at free edges and region edges, under 0.1 mm here. E_t × 0.1 or × 10 moves the
step-5 values by ≤ 2.6e-4 (§6). The glass keeps the full 3-D law.

## 3. Protocol

`results/04-protocol.md`, written before any comparison run, SHA-256 `08cec662…43aa1b`
in `results/04/protocol.sha256` (hash without the written date); the file is unchanged since (same hash at the end of the work). It
states what was already known: a hand laminate estimate of about 28.8 mm corner warpage for the
paper's 'actual' setting, and a coarse smoke test of P (11.9 mm), so **the main comparison was not
blind**; the protocol fixes definitions and verdict rules, not ignorance. Its main points:

- **Quantities:** L, S, D at steps 1–5 (15 values), magnitudes compared, signs reported.
- **Agreement:** a value agrees if within ±25 % of the measured value. P "reproduces the
  measurements" only with ≥ 12 of 15 agreeing, step-5 D among them. Same rule for our runs of the
  paper's settings against the paper's own simulations.
- **Small deflection:** w/h > 0.3 at a step flags it as outside the linear range.
- **Calibration:** one parameter, the dielectric CTE, fitted on steps 2–3, predicting steps 4–5,
  unbounded but judged against a physical range of ±30 %.
- **Reporting mesh:** h = 12.5 mm.

**Run notes.** The re-run ran the h = 12.5 mm solves one at a time (6 threads), with measured peaks of
13.98 to 14.96 GB, and had no interruption. Memory handling:

- a forward solve now keeps one factorisation at a time (values unchanged; a gradient run still
  keeps all, because the adjoint needs them);
- the h = 12.5 mm runs go one at a time (6 threads in the re-run), peak memory measured with
  `/usr/bin/time -l`: 2.88 GB at h = 25 mm, 6.59 GB at h = 17.7 mm, so about 17 GB was expected at
  h = 12.5 mm (exponent 1.49 in the dof count) and 14.48 GB was measured;
- the runs were executed from the queue in `results/rerun-2026-12-11/` (`queue.log`, `jobs-*.txt`,
  `plan.md`); no run was killed by the memory guard (`results/rerun-2026-12-11/REPORT.md`).

## 4. Checks

### 4.1 Closed-form staged check (`scripts/hu_staged_check.py`)

**Case.** Model P with the RM mixture over the whole layer (no regions) and every ν = 0.30, so that
an exact closed form exists (03, §3: unequal ν add an edge-strip effect). **Closed form, no FEM:** in
the interior the exact linear solution is equibiaxial, ε = e₀ + κz, w = −κ(x² + y²)/2, with biaxial
modulus E/(1 − ν) per layer. Each born part carries α(T_s − T_birth) plus its birth strain e₀,b + κ_b z;
the glass carries α_g(T_s − 25 °C); unborn parts 1e-6 of their stiffness and no load. One 2 × 2 system
per stage, ten stages. **FEM:** κ from a least-squares fit of w − w(0) = −κr²/2 to the bottom vertices
with x ≤ 150, y ≤ 175 mm.

| Mesh | dofs | worst κ error, 10 stages | step 5: κ error | step 5: D FEM / closed-form paraboloid (µm) |
|---|---|---|---|---|
| h = 50 mm | 17,955 | 3.6e-5 | −1.6e-5 | 11,081.77 / 11,081.91 |
| h = 25 mm | 51,975 | 2.3e-5 | +1.5e-5 | 11,081.93 / 11,081.91 |
| h = 25 mm, 2 elements through the glass | 56,925 | 4.5e-5 | +3.0e-5 | 11,082.19 / 11,081.91 |
| *3-D solid films instead (h = 50 mm; h = 25 mm not re-run)* | | *2.9e-3* | | |

(`results/04/staged-check.{log,json}`. The 3-D solid-film run at h = 25 mm and the Jacobi-scaled SuperLU variant (`scaledLU`) of this check were not re-run in the
re-run of 2026-12-11: `scripts/hu_staged_check.py` has no option for these variants; the original run
used code that is not in the commit. The h = 50 mm solid-film value is from `solver-diag`, below.)

- **The staging is right**, to 2e-5 to 5e-5. That floor does not fall with refinement, so it is fp64
  round-off in a still poorly conditioned system, not discretisation; 03 reached 1e-7 on a 15 mm
  package. It is far below every input uncertainty here.
- **Solver dependence** (`scripts/hu_solver_diag.py`, `results/04/solver-diag.{log,json}`, h = 50 mm,
  worst κ error over the ten stages):

  | Thin layers | SuperLU, symmetric mode (used) | SuperLU, Jacobi-scaled | dense Cholesky (LAPACK), Jacobi-scaled |
  |---|---|---|---|
  | 3-D solid | 2.9e-3 | 1.0e-2 | 5.2e-1 |
  | plane stress (used) | 3.6e-5 | 3.2e-5 | 2.8e-3 |

  The plane-stress layers remove most of the problem, not all of it: the system is still poorly
  conditioned, and a dense factorisation, with far more operations, loses two more digits. The
  sparse solvers of warp (SuperLU, minimum degree) and of scikit-fem (SuperLU, COLAMD) agree with the
  closed form and with each other to ≤ 5e-5.

### 4.2 Mesh study (`results/04/runs/P-h*.json`)

| h (mm) | dofs | largest cell (mm) | step 1 D | step 2 D | step 3 D | step 4 D | step 5 D (µm) |
|---|---|---|---|---|---|---|---|
| 50 | 17,955 | 57.0 | −215.03 | +2,849.56 | +6,630.76 | +9,597.75 | +12,661.64 |
| 35.4 | 27,531 | 39.4 | −215.03 | +2,849.52 | +6,630.75 | +9,597.74 | +12,661.63 |
| 25 | 51,975 | 31.1 | −215.03 | +2,849.53 | +6,630.91 | +9,597.95 | +12,661.91 |
| 17.7 | 90,405 | 25.3 | −215.03 | +2,849.50 | +6,630.86 | +9,597.88 | +12,661.83 |
| **12.5** | 168,777 | 15.6 | **−215.03** | **+2,849.50** | **+6,630.96** | **+9,597.97** | **+12,661.87** |

- **Converged already at h = 50 mm.** Every one of the 15 values at every level is within 4.5e-5 of
  h = 12.5 mm (L and S included). The step-5 D differences between the three finest levels are
  +0.08 and −0.04 µm (6e-6, 3e-6), not monotone: round-off, so there is no observed order and a
  Richardson estimate does not apply; the h = 12.5 mm value stands.
- **Why so fast:** Q2 elements represent constant curvature exactly, the free panel bends almost
  uniformly, and the region edges lie on grid lines at every level.
- **Two elements through the glass** change step-5 D by +3e-5 (h = 25 mm, §6).
- **Contrast with the paper's study** (Fig. 10a): its diagonal warpage grows 0.369 → 0.517 → 0.570 mm
  from 10 to 8 mm, +54 % over a 20 % refinement, while its maximum stress moves 242.4 → 244.0 MPa. §5.3
  shows what that pattern points to.

### 4.3 Cross-code check against scikit-fem (`scripts/hu_crosscheck_export.py`, `scripts/hu_skfem_reference.py`)

scikit-fem 12.0.2 (physicsnemo venv, run with `PYTHONDONTWRITEBYTECODE=1`, nothing written there)
re-implements the staged solve independently: its own Q2 hexahedral mesh (`MeshHex.init_tensor` on
the same grid lines), assembly, birth strains from its own interpolated fields, the two-part cells,
the plane-stress thin-layer law, the analytic glass stage (by L2 projection) and the boundary
conditions. Only the per-cell material data (moduli, ν, eigenstrains, transverse moduli,
birth-stage selectors) come from the warp run. Model P, h = 50 mm, all 11 stages:

- **L, S, D agree to ≤ 3.0e-5 relative at every solved stage** (pass rule ≤ 1e-4), e.g. step 5:
  warp 5,335.46 / 7,270.83 / 12,661.64 µm against scikit-fem 5,335.36 / 7,271.01 / 12,661.73.
- **Vertex displacements** differ by at most 0.19 µm against displacements up to 12,662 µm (1.5e-5).
- The remaining difference is the same round-off floor as §4.1. scikit-fem took 68.3 s, warp 9.4 s.

(`results/04/skfem-ref-P-h50.{log,json}`, input `results/04/crosscheck-P-h50.npz`.)

### 4.4 Small deflection (w/h)

w = largest |w − w(centre)| on the bottom (always the corner), h = 1.1428 mm.

| Step | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| P | 0.19 | **2.49** | **5.80** | **8.40** | **11.08** |
| Paper 'actual' (ours) | 0.08 | **2.61** | **14.19** | **18.51** | **21.85** |
| Paper 'average' (ours) | 0.08 | **2.61** | **9.61** | **12.83** | **15.60** |
| Paper 'equivalent' (ours) | 0.08 | **2.61** | **5.04** | **7.15** | **9.35** |
| Measured (largest of L, S, D) | 0.04 | 0.04 | 0.03 | 0.19 | 0.40 |

- **From step 2 on, every model here is far outside the small-deflection range** (w/h up to 22
  against the 0.3 limit). A geometrically nonlinear solve is needed for these steps. **None was run**;
  warp provides no geometrically nonlinear solid solver ready-made. The linear magnitudes from step 2
  on are therefore not physical predictions; they are what the paper's inputs imply in linear
  elasticity, which is what the paper's own (linear) simulations also claim to compute.
- Only step 1 is inside the range for the models. The measured values themselves reach w/h = 0.40 at
  step 5.
- **A hint from the shapes.** Every linear model here is a bowl: L : S : D = 0.42 : 0.57 : 1 at every
  step (the paper's own simulations: 0.47 : 0.65 : 1 at step 5). The measured shapes are not: step 5 is
  0.94 : 0.55 : 1, steps 3–4 have L > D. Large deflection, gravity and the measuring support could
  each change the shape of a 600 × 700 × 1.1 mm sheet; none was modelled (an untested possibility,
  §5.5), and the paper does not say how the panel was measured.

## 5. Comparison

### 5.1 Protocol model P against the measurements (h = 12.5 mm)

| Step | L model / measured (µm) | ratio | S model / measured | ratio | D model / measured | ratio | w/h |
|---|---|---|---|---|---|---|---|
| 1 | −91.1 / 30.9 | 2.95 | −124.0 / 47.8 | 2.59 | −215.0 / 45.4 | 4.74 | 0.19 |
| 2 | +1,206.9 / 26.2 | 46.1 | +1,642.7 / 30.9 | 53.2 | +2,849.5 / 41.8 | 68.1 | 2.49 |
| 3 | +2,790.1 / 39.8 | 70.1 | +3,803.7 / 28.3 | 134 | +6,631.0 / 30.4 | 218 | 5.80 |
| 4 | +4,041.4 / 213.9 | 18.9 | +5,508.6 / 98.1 | 56.2 | +9,598.0 / 161.7 | 59.3 | 8.40 |
| 5 | +5,335.4 / 434.2 | 12.3 | +7,271.1 / 251.3 | 28.9 | +12,661.9 / 459.8 | **27.5** | 11.08 |

(Negative: corners down. Positive: corners up, the RDL side concave.)

- **Verdict (protocol): P does not reproduce the measurements.** 0 of 15 values agree; the model is
  2.6 to 218 times the measured value; the step-5 diagonal is 12.66 mm against 0.460 mm.
- **Step 1 is the only step in the linear range**, and there the model is 2.6 to 4.7 times the
  measured values (WAL deposited at 360 °C; release layer nearly CTE-matched).
- **The measured trend is not the model's.** The measurements stay at 26–48 µm through steps 1–3 and
  then rise; the model adds 2.8 mm at step 2 (9.1 µm dielectric) and 3.8 mm at step 3.
- **The inputs and the measurements disagree before any FE detail matters.** A one-line laminate
  (Stoney-type) estimate gives 2.85 mm of corner warpage for RP1 alone (9.1 µm of a 3.5 GPa,
  65 ppm/K dielectric cured at 230 °C on 1.1 mm of 77 GPa, 3.8 ppm/K glass, about 62 MPa of film
  stress), against 41.8 µm measured after step 2. The FE model agrees with that estimate (2,849.5 µm).

### 5.2 The paper's three settings, rebuilt (h = 12.5 mm)

Step-5 values; all 15 per setting are in `results/04/summary.txt`.

| Setting | Ours L / S / D (mm) | Paper's simulation L / S / D (mm) | ours / paper (D) | agree with the paper's simulation | agree with the measurements |
|---|---|---|---|---|---|
| actual (230 °C) | 10.88 / 14.71 / 24.97 | 0.244 / 0.336 / 0.517 | **48.3** | 1 / 15 | 2 / 15 |
| average (149–195 °C) | 7.75 / 10.48 / 17.83 | 0.202 / 0.279 / 0.428 | **41.7** | 1 / 15 | 2 / 15 |
| equivalent (68–160 °C) | 4.61 / 6.25 / 10.68 | 0.152 / 0.213 / 0.336 | **31.8** | 1 / 15 | 2 / 15 |

- **Verdict (protocol): none of the three rebuilt settings reproduces the paper's simulation.** From
  step 2 on ours is 22 to 63 times the paper's value in every direction. The one agreement in each
  is step-1 S; the two agreements with the measurements are step-1 L and S.
- **Step 1** (WAL + release equivalent layer at 360 °C): ours −36.4 / −49.6 / −86.0 µm, the paper's
  61 / 57 / 21 µm. Its D is smaller than its L, which a free plate under a uniform layer cannot do
  (a bowl has D = L + S); ours is a bowl.
- **The ranking of the settings is the same** (actual > average > equivalent), but the spread is not:
  ours 2.34 between actual and equivalent, the paper's 1.54.
- **The paper's agreement claim, by the same rule.** Its own simulations, judged on all 15 values with
  the ±25 % rule, agree with 3 (actual), 4 (average) and 3 (equivalent) of the 15 measured values; its
  23.8 % average error is over the three step-5 values of one setting, the one it selected.
- **Where our runs agree with the paper: the film stress.** Closed-form interior stress in RM1 after
  step 5 (equibiaxial, so von Mises = |σ|): 298.5 MPa (actual) and 180.0 MPa (average) against the
  paper's maximum von Mises 239.3 and 198.2 MPa (+25 %, −9 %). The equivalent setting does not
  (61.5 against 157.1 MPa). Film stress is set by the mismatch with the glass, not by how far the
  panel bends.

### 5.3 What the paper's numbers point to: the element (`results/04/runs/paper-actual-Q1-h*.json`)

The same 'actual' setting, the same stages and thin-layer law, but **linear hexahedra (Q1) with full
2 × 2 × 2 integration**, four elements through the glass, at the paper's three mesh sizes:

| Mesh (mm) | Q1, step-5 D (mm) | paper (mm) | Q1 / paper | converged Q2 (mm) | Q1 / Q2 |
|---|---|---|---|---|---|
| 10 | 0.890 | 0.369 | 2.41 | 24.97 | 0.036 |
| 9 | 1.105 | 0.517 | 2.14 | 24.97 | 0.044 |
| 8 | 1.370 | 0.570 | 2.40 | 24.97 | 0.055 |

- **Q1 grows by ×1.539 from 10 to 8 mm; the paper's results grow by ×1.545.** Both are close to
  (10/8)² = 1.56, the signature of shear locking: a fully integrated low-order element in bending is
  too stiff by a factor that grows with (element length / plate thickness)², here about (9/1.14)².
- **Q1 lands within 2.1–2.4× of the paper's magnitude and 18–28× below the converged value.** Q2
  does not lock this way; its result does not move with the mesh (§4.2).
- **Reading.** The paper's simulated warpage is consistent with a locked, unconverged discretisation,
  and its converged stress (242–244 MPa) with a membrane quantity that locking does not affect. This
  is a diagnosis by reproduction of two features (magnitude within a factor 2.4, growth within 0.4 %),
  **not proof**: the paper does not state its element type, and Moldex3D was not run here.
- **It changes how the paper's agreement reads.** Its simulations sit near the measurements because a
  stiff discretisation cancelled most of a 30–50× overprediction; the selected reference-temperature
  rule then closed the rest.

### 5.4 Calibration with hold-out (protocol §calibration)

Two forward runs (dielectric CTE 65 and 0 ppm/K) give every value exactly, because W is affine in it.

- **Fitted dielectric CTE: 6.66 ppm/K** against the read 65. **Outside the physical range**
  (45.5–84.5): it removes 95 % of the dielectric's mismatch with the glass (2.9 instead of 61.2 ppm/K).
- **Fit (steps 2–3):** residuals −4.2, −10.5, −30.0, −0.2, +25.8, +65.5 µm; step 2 now has corners down
  (the sign is not measured).
- **Hold-out (steps 4–5): 2 of 6 agree, so it fails** (needs 5). Predicted / measured: step 4 L/S/D
  93.8/213.9, 128.1/98.1, 225.1/161.7 µm; step 5 149.4/434.2, 203.9/251.3, 357.4/459.8 µm. The step-5
  S and D agree (−19 %, −22 %); L is 0.44 and 0.34 of the measured value.
- **Reading.** Even an unphysical dielectric that brings the magnitude down cannot give the measured
  shape (L ≈ D) or the size of the step 3 → 4 jump (×2.3 in the fit, ×5.3 measured for D). That points
  to the model form (linear, bowl-shaped, no support or gravity) or to the measurement, not to one
  input. (`results/04/summary.txt`.)

### 5.5 Post-hoc diagnostics (asked for after the comparison; not part of the protocol)

**(1) Hand estimates, to rule out a unit or input error** (`scripts/hu_hand_estimate.py`,
`results/04/hand-estimate.{log,json}`; SI units converted explicitly from µm, GPa, ppm/K). Stoney:
κ = 6 ΣN_i / (E'_g h_g²) with N_i = E'_i h_i (α_i − α_g)(T_ref,i − 25 °C), E' = E/(1 − ν). Laminate:
force and moment balance of the whole stack, no staging. Corner deflection κ(0.30² + 0.35²)/2.

| Case | Stoney κ (1/m) | Stoney D (µm) | laminate κ (1/m) | laminate D (µm) | FE D (µm) |
|---|---|---|---|---|---|
| P, step 1 | −2.03e-3 | −215.9 | −2.02e-3 (R = 494 m) | −215.0 | −215.0 |
| P (whole-layer mixture), step 5 | +0.1147 | +12,190 | +0.1154 (R = 8.7 m) | +12,265 | +12,315 |
| Paper 'actual', step 1 | −8.12e-4 | −86.3 | −8.10e-4 | −86.0 | −86.0 |
| Paper 'actual' (whole layer), step 5 | +0.2709 | +28,786 | +0.2719 (R = 3.7 m) | +28,891 | +28,890 |

- **No unit or input error in the FE model.** Three independent routes (Stoney, laminate, FE) agree to
  within 1 %; the 0.4 % between laminate and FE for P is the staging, which the laminate ignores.
- **The scale is plain arithmetic.** A dielectric cured at 230 °C carries 62.7 MPa at 25 °C
  (3.5 GPa/(1 − 0.30) × 61.2 ppm/K × 205 K); 9.1 µm of it (RP1 alone) gives a Stoney corner deflection
  of **3.05 mm** on 1.1 mm of glass over this panel. The measured value after step 2 is 41.8 µm.
- **The inputs are also consistent with the paper's own stresses** (§5.2: RM1 within −9 % and +25 % for
  two of three settings), so it is unlikely that the published moduli or CTEs were misread here.

**(2) What the reported warpage is (re-read of the paper).**

- **Region: the full 600 × 700 mm panel.** Fig. 11 marks the points on the outline of the whole panel
  (edge midpoints and the four corners) with the Fig. 5 Cu regions inside it; the text: "diagonal
  warpage focuses on the vertical (Z-direction) deformation at the four corners of the panel". Nothing
  points to a sub-area or a unit.
- **Quantity:** "Maximum z-direction displacement (µm)" (Fig. 12 axis), "Maximum warpage (µm)"
  (Table 5). In the simulation it is evaluated "by observing the displacement variation along the
  centerline" (L, S) and at the corners (D), with the bottom centre node fixed (Fig. 7).
- **Not stated:** the measuring method, the surface measured, the reference (centre, a fitted plane or
  a support plane), whether the panel was free, supported or held by vacuum, the temperature, and the
  number of panels. The data are not public.
- **One ambiguity:** the text calls L "the centerline … in the long-side direction", while Fig. 11 marks
  L at the midpoints of the long edges (the 600 mm centreline). Swapping L and S does not change any
  magnitude conclusion (§4.4: no linear bowl gives the measured ratios under either reading).
- **So the measured values could be something other than a free-panel deflection** (a supported or
  chucked panel, a different reference), but the paper gives no way to tell. A rough own estimate of a panel lying on a flat support under its own weight
  (1-D beam, glass only) was made in the original run; it was not re-run in the re-run of 2026-12-11
  (`scripts/hu_hand_estimate.py` does not compute it), so no value of it is quoted.

**(3) Geometric nonlinearity.** **The linear small-deflection result is not valid from step 2 on**
(w/h = 2.5 to 11 for P, up to 22 for the paper's 'actual' setting; limit about 0.3). No geometrically
nonlinear solve was run, and no published closed form for large-deflection thermal warpage of a free
plate was opened and checked here, so **the size of the nonlinear effect is untested**. The measured
shapes are not bowls (L ≈ D at step 5); whether large deflection, the support or the measuring
method makes them so was not tested.

**Which explanation fits best.**

- **For the paper's own simulations: the discretisation.** Low-order, fully integrated elements reproduce
  both their magnitude (within 2.1–2.4×) and their mesh dependence (×1.539 against ×1.545), §5.3.
- **For our model against the measurements: not an input or unit error** (ruled out above). The gap
  (27× at step 5, 68× at step 2) is left to the measurement definition and support (unknown; the
  gravity-on-a-flat-support estimate was not re-run in the re-run of 2026-12-11, so the earlier verdict
  that gravity alone removes only part of it is not re-evaluated), to large
  deflection (untested) and to material behaviour outside linear elasticity (stress relaxation in the
  dielectric or Cu; the fit in §5.4 needs a dielectric CTE of 6.7 ppm/K). Which of these dominates
  cannot be decided from the published information.

## 6. Variants of P (h = 25 mm, step 5)

| Variant | D (µm) | D / D(P) |
|---|---|---|
| P | 12,661.9 | 1 |
| Cu stress-free at 230 °C (relaxed in the cure, born with the fill) | 19,126.9 | 1.511 |
| RM mixture over the whole layer (Table 1 coverage panel-wide) | 12,314.9 | 0.973 |
| Paper 'actual', RM equivalent over the whole layer | 28,890.1 | 2.282 (laminate estimate in the protocol: 28.8 mm) |
| Paper 'actual', regions | 24,972.3 | 1.972 |
| Transverse modulus E_t × 0.1 / × 10 | 12,664.5 / 12,658.6 | 1.00020 / 0.99974 |
| Two elements through the glass | 12,662.3 | 1.00003 |

- **The Cu stress-free temperature matters most among the modelling choices** (×1.51): copper that
  relaxes at 230 °C (it would yield there in reality) carries mismatch stress after cooling; copper
  plated at 25 °C and kept elastic does not.
- **The region interpretation of Table 1** (inside the Fig. 5 rectangles vs panel-wide) moves D by
  2.7 %. The numerical choices (E_t, elements through the glass) by ≤ 2.6e-4.

## 7. Gradients (`scripts/hu_gradients.py`, P, h = 25 mm)

**Method**, as 03 §5, through all ten solved stages on one `wp.Tape`: θ → material tables (warp
kernel) → per-cell arrays → per-stage residuals (`fem.integrate`, struct snapshot after each) → SuperLU
solves outside the tape with adjoints by `tape.record_func`. The three outputs (step-5 L, S, D) come
from three backward passes over one recorded forward run. Mesh h = 25 mm; its step-5 values differ from
h = 12.5 mm by < 2e-5 (§4.2).

**Check against finite differences** (protocol: two inputs, central differences, relative steps 1e-2
and 1e-3; `results/04/gradients-P-h25.{log,json}`):

| Input | AD dD/dθ | FD h = 1e-2 (rel. diff.) | FD h = 1e-3 (rel. diff.) | 4th-order FD, step 5e-2 ² (rel. diff.) |
|---|---|---|---|---|
| dielectric CTE (load-type) | +2.10900886e+02 µm per ppm/K | +2.10900886e+02 (3.0e-10) | +2.10900887e+02 (−3.2e-09) | (−1.2e-10) |
| glass modulus (stiffness-type) | −1.60182710e+02 µm per GPa | −1.60147739e+02 (2.2e-04) | −1.57338898e+02 (1.8e-02) | −1.60167978e+02 (9.2e-05) |

Over L, S and D the worst differences are 5.4e-10 / 4.7e-9 (dielectric CTE) and 5.1e-4 / 2.4e-2 /
1.1e-4 (glass modulus).

- **The load-type gradient is exact** to round-off: W is affine in a CTE.
- **The stiffness-type gradient agrees to 1e-4**, limited by the finite differences, not by AD: each
  solve carries a round-off floor of about 2e-5 to 5e-5 relative (§4.1), so a two-point difference
  at h = 1e-3 cannot resolve better than about 1e-2, and the one at 1e-2 about 1e-3.
- ² **Disclosed addition, not in the protocol:** because of that floor, a 4th-order central stencil
  with a larger step (±5 % and ±10 %; truncation O(h⁴) ≈ 1e-6) was added. It agrees to ≤ 1.1e-4.

**Ranking**, normalised S = (θ/W)·dW/dθ, % change of the step-5 value per 1 % change of the input:

| Rank | Input | θ₀ | dD/dθ (µm per unit of θ) | S_L | S_S | S_D |
|---|---|---|---|---|---|---|
| 1 | dielectric CTE | 65 ppm/K | +2.1090e+02 | +1.0829 | +1.0829 | +1.0827 |
| 2 | dielectric cure temperature ¹ | 230 °C | +6.2814e+01 | +1.0171 | +1.0170 | +1.0170 |
| 3 | dielectric modulus | 3.5 GPa | +3.6525e+03 | +1.0097 | +1.0097 | +1.0096 |
| 4 | glass modulus | 77 GPa | -1.6018e+02 | -0.9733 | -0.9734 | -0.9741 |
| 5 | glass CTE | 3.8 ppm/K | -4.5400e+02 | -0.1366 | -0.1365 | -0.1363 |
| 6 | Cu coverage scale (Table 1) | 1  | -9.7151e+02 | -0.0820 | -0.0808 | -0.0767 |
| 7 | WAL CTE | 2.9 ppm/K | +2.3769e+02 | +0.0547 | +0.0546 | +0.0544 |
| 8 | WAL modulus | 112 GPa | -2.4492e+00 | -0.0217 | -0.0217 | -0.0217 |
| 9 | WAL deposition temperature ¹ | 360 °C | -6.4151e-01 | -0.0171 | -0.0170 | -0.0170 |
| 10 | Cu modulus | 120 GPa | -1.4333e+00 | -0.0144 | -0.0143 | -0.0136 |
| 11 | Cu CTE | 17 ppm/K | -2.3596e+00 | -0.0034 | -0.0033 | -0.0032 |
| 12 | release CTE | 3.78 ppm/K | +7.7734e+00 | +0.0023 | +0.0023 | +0.0023 |
| 13 | release modulus | 3.54 GPa | -9.6612e-01 | -0.0003 | -0.0003 | -0.0003 |
| 14 | release temperature ¹ | 230 °C | -5.9442e-04 | -0.0000 | -0.0000 | -0.0000 |

¹ For temperatures, S is per 1 % of (T − 25 °C), because °C has an arbitrary zero.

**Reading for a packaging engineer** (local slopes of a linear-elastic model at a state far outside
its small-deflection range, so relative effects, not predictions):

- **Four inputs act almost one-for-one**: dielectric CTE (+1.08), cure temperature (+1.02),
  dielectric modulus (+1.01) and glass modulus (−0.97). That is Stoney's formula: the warpage scales
  with the dielectric's thermal force E_d(α_d − α_g)(T_cure − 25) over the glass stiffness. L, S and D
  have the same S to 1e-3, because the shape stays a bowl.
- **Glass CTE −0.14**: about −0.06 through the dielectric's mismatch (3.8/61.2) and −0.07 through the
  WAL's, whose mismatch with the glass is only −0.9 ppm/K, so 1 % of the glass CTE changes it by 4 %
  (consistent with the WAL CTE's own +0.054).
- **More Cu coverage lowers the warpage (−0.08)**, because in P the Cu is plated at 25 °C and replaces
  stressed dielectric fill.
- **WAL, release and Cu properties barely matter** (|S| ≤ 0.055).
- **Cost:** AD (forward + three backward passes, all 14 gradients × 3 outputs) 94.3 s against a 50.1 s
  forward run (1.9×); the backward passes took 31.6 s. The 16 finite-difference runs for 2 inputs took
  825 s. Peak memory of the AD run 9.48 GB: it keeps all nine factorisations for the adjoint solves.

## 8. Cost and memory

| Run | dofs | factorisations | wall (s) | factorisation (s) | peak memory |
|---|---|---|---|---|---|
| P forward, h = 25 mm | 51,975 | 9 | 47.6 | 32.9 | 2.88 GB |
| P forward, h = 17.7 mm | 90,405 | 9 | 226.4 | 194.5 | 6.59 GB |
| P forward, h = 12.5 mm | 168,777 | 9 | 546.5 | 498.1 | 14.48 GB |
| Paper setting forward, h = 12.5 mm | 168,777 | 5 | 297.8 | 269.3 | 14.96 GB |
| scikit-fem P, h = 50 mm | 17,955 | 10 | 68.3 | | |
| warp P, h = 50 mm | 17,955 | 9 | 9.4 | 4.6 | |
| P gradients (AD, 14 inputs × 3 outputs), h = 25 mm | 51,975 | 9 (kept) | 94.3 | | 9.48 GB |
| 16 finite-difference runs, h = 25 mm | 51,975 | 9 each | 825 | | |

- **SuperLU dominates** (91 % of a forward run at h = 12.5 mm) and sets the memory. A forward run
  must not keep its factorisations: keeping all nine in six parallel h = 12.5 mm runs crashed the
  machine (§3; their peak memory was not re-run).
- **The mesh did not need h = 12.5 mm** (§4.2); the protocol fixed it before that was known.

## 9. Limits

- **Linear elastic and small-deflection, while w/h reaches 11 (P) and 22 (paper 'actual').** From
  step 2 on, the magnitudes are what the inputs imply in linear theory, not predictions of the real
  panel. No geometrically nonlinear solve was run; none is claimed. Gravity and the measuring support
  are not modelled.
- **Homogenised layers.** RM layers as Voigt mixtures of Cu and dielectric inside the Fig. 5 regions
  (ours); the paper's Table 3 equivalents are not consistent with its constituents (§1). No Cu
  plasticity (the Cu-at-230 °C variant brackets it, ×1.51), no viscoelastic or cure-dependent
  dielectric, perfect bonding.
- **Thin layers as plane-stress layers** with a reduced transverse modulus, to make the fp64 solve
  reliable (§2); sensitivity ≤ 2.6e-4.
- **The measurement is unknown**: method, support, temperature, sample count and scatter are not
  stated, and the data are "available from the corresponding author on reasonable request", not
  public. The step-1–3 values (26–48 µm on a 700 mm panel) may be near the method's resolution.
- **The diagnosis of the paper's simulations (§5.3) is by reproduction, not proof**: element type,
  integration and mesh of the Moldex3D model are not stated.
- **Assumed:** the 31.1 mm gap between the middle top strips; measurement at 25 °C; the measured
  points at the edge midpoints and corners as read from Fig. 11.
- **No debond, die or mould step**: the paper's RDL-first case has none, and its molding-first case
  (which has a debond step) has no measured values; it was not modelled.
- **Not checked against the paper's PDF**: tables and figures were read from the publisher's HTML
  pages and figure images (Fig. 12 data labels at 160 % zoom).

## 10. Visuals

- **`viz/hu-still.png`**: model P after step 5 at 25 °C, h = 12.5 mm.
  - The full panel is mirrored from the quarter, with the front quarter cut away.
  - Scales: displacement ×5, glass thickness ×10, the RDL build-up drawn as one 3 mm band. The Fig. 5
    Cu regions are orange on its top; the cut faces show glass and band. All scales are written on the
    frame.
  - The inset on the right shows the true layer stack with true thicknesses (0.91 µm to 1100 µm), not
    to scale.
  - Values on the frame: the model's diagonal warpage (12.66 mm), the paper's measured value in red
    (459.8 µm = 0.460 mm) and the w/h flag (11.08, small-deflection limit exceeded, nonlinear solve not
    run).
- **`viz/hu-process.mp4`** (24 fps, 360 frames, 15 s): the 11 solved stages in process order.
  - Stages: 360 °C WAL deposition, 230 °C release layer, step 1, then for each RDL step the 230 °C cure
    and the 25 °C state.
  - The inset adds each layer at its stage and marks it "추가" (added).
  - The measured diagonal value appears on the five 25 °C frames where the paper gives one.
  - At every 230 °C cure stage after step 2 the panel bows the other way (corners down, 4.9 to
    6.5 mm): the copper plated at 25 °C expands more than the glass when heated.
  - Between stages the displacement is interpolated linearly; this is stated on the frame. Labels are
    Korean, as in 03.
- **The shapes are this model's result, not the paper's figures**, and with w/h up to 11 they are
  linear-theory shapes outside their range of validity (§4.4).

## Files

- `results/04-protocol.md`, `results/04/protocol.sha256`.
- `scripts/hu_foplp.py`: inputs with sources, scenarios (P and the paper's settings), mesh, warp
  kernels and integrands (plane-stress thin layers, two parts per cell, ten birth fields), the staged
  solver with tape + adjoints and struct snapshots (pattern of `scripts/cheng_warp.py`).
- `scripts/hu_run.py`: forward runs → `results/04/runs/*.{json,log}`, peak memory in
  `results/04/runs/*.time`; the re-run's queue and job lists are in `results/rerun-2026-12-11/`
  (`queue.log`, `jobs-*.txt`, `plan.md`, `REPORT.md`).
- `scripts/hu_staged_check.py` → `results/04/staged-check.{log,json}`;
  `scripts/hu_solver_diag.py` → `results/04/solver-diag.{log,json}`.
- `scripts/hu_crosscheck_export.py`, `scripts/hu_skfem_reference.py` → `results/04/crosscheck-P-h50.npz`,
  `results/04/skfem-ref-P-h50.{log,json}`.
- `scripts/hu_compare.py` → `results/04/summary.{txt,json}` (every table of §4.2, §5, §6).
- `scripts/hu_hand_estimate.py` → `results/04/hand-estimate.{log,json}` (post-hoc, §5.5).
- `scripts/hu_gradients.py` → `results/04/gradients-P-h25.{log,json,time}`.
- `scripts/hu_export_render.py` → `viz/hu-render.npz` (from `viz/hu-field-P-h12.5.npz`);
  `scripts/render_blender_hu.py` → `viz/hu-still.png`, `viz/hu-process.mp4` (rendered alone, after the
  solves; frames deleted after encoding; logs `results/04/blender-*.log`).

## References

[1] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.

## Post-hoc note, 2026-12-01: input and referent uncertainty (campaign 14)

Added after campaign 14 (`results/14-uncertainty-03-04.md`; protocol `results/14-protocol.md`, amendments A1 and A2).
Nothing above is edited, and the verdict (none of 15 within 25 %) stands.

- Campaign 14 gave each of 40 inputs a range (39 assumed, most of them ±30 %) and propagated them through this linear
  model at h = 50 mm (step values within 4.5e-5 of h = 12.5 mm). The paper states no uncertainty for the measured values.
- **Dielectric stress-free temperature 168.5 to 230 °C** (amendment A1; Table 4's 68.03 °C is the equivalent temperature of
  the copper and dielectric mix, the paper's Eq. 24, which model P already carries as separate copper): step 1 "consistent";
  steps 2 to 5 "not decidable" by the protocol's rule. For steps 3 to 5 the overlap exists only in the linear sum of
  independent extremes: the model's own runs at the predicted minimum corners stay 1.6 to 16 times above the measured
  values (step-5 D 1,641 µm against 459.8 µm).
- With 68.03 °C as the lower end (the hashed protocol text), all 15 values overlap.
- The conclusions above stand: at nominal inputs the model computes what its inputs imply (Result, at the top), and from step 2 on the
  linear model is outside its small-deflection range, which campaign 14 did not address. At ranges this wide the
  protocol's rule cannot exclude input error, but with the corrected temperature the runs themselves do not reach the
  measurements from step 3 on.
