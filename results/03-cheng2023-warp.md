# 03: The Cheng et al. FCCSP case in warp.fem: staged 3-D model, gradients, calibration with a hold-out

Re-run 2026-12-11. Apple M5 Max (18 cores, 64 GB), CPU only, warp-lang 1.19.0, Python 3.12,
scipy 1.18.1, numpy 2.5.4. Nothing new was installed into the venv. Public paper only:
Cheng et al. [1]
(CC BY 4.0). **No company data.**

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result.**

- **Port.** The staged quarter model of the earlier scikit-fem rebuild
  (`physicsnemo/results/10-validation-cheng2023.md`, in the separate physicsnemo repository, not included) now runs in warp.fem. At the same mesh it
  reproduces every stage value of that model to **≤ 1.1e-6 relative**, for example
  102.0422 / 87.3614 / 74.7549 µm after mould cure. The largest vertex displacement difference is
  3.2e-5 µm.
- **Staged-solve check.** The element-birth staging has its first independent check, against a
  closed form for a three-layer plate. The curvature matches to **1.5e-6 at N = 12 and ≤ 2.1e-7 at
  N = 24**, with constant and with temperature-dependent moduli.
- **Mesh.** The final warpage converges, slowly (observed order ≈ 1). TV1 goes
  93.62 → 92.76 → 92.31 → 91.95 → 91.78 µm from N = 8 to N = 32 (N = 24 and N = 32: first run, not
  re-run, above 30 GB). The Richardson estimate is 91.3 µm, so N = 12 is 1.6 % high (from the first
  run's N = 24 and N = 32 values). With grid lines on the die edges the result is
  **92.76 µm, not the 102.04 µm of the scikit-fem mesh**, which rounded the die up to 8.75 × 8.75 mm.
- **Gradients.** The tape + hand-inserted adjoints through the three staged solves give all seven
  dW/dθ in one forward + adjoint pass: 55.0 s, 1.10× a forward run, against 302 s for central
  differences. They match central finite differences
  to **≤ 1.6e-5 relative** (best of two steps, every parameter and vehicle; ≤ 5.0e-5 at either step).
- **Sensitivity ranking**, % change of W per 1 % change of the input: die-attach temperature
  **+3.65** (per 1 % of the 217 → 25 °C cooling range), EMC CTE scale **−3.10**, EMC modulus scale
  **−1.01**, prepreg CTE +0.48, solder-mask CTE +0.14, prepreg modulus −0.07, bump fraction +0.04
  (TV1; same order for TV2 and TV3, and at N = 24: first run, not re-run, above 30 GB).
- **Calibration with hold-out**, by the protocol fixed beforehand (`results/03-protocol.md`): EMC CTE
  and EMC modulus scales, bounds ±30 %.
  - **Both splits fail.** Both fits push the **EMC modulus to its +30 % bound**, and the fit residuals
    stay at +2.6 / −2.6 µm and +4.9 / −4.5 µm.
  - **Hold-out errors.** TV3 is predicted at 25.5 µm against 38.0 (**−12.5 µm, −33 %**). TV1 is
    predicted at 59.4 µm against 49.4 (**+10.0 µm, +20 %**).
  - **Against the other models**, these errors are better than the uncalibrated model (+29.0 and
    +43.4 µm) and the paper's elastic FEM (−18.0 and −18.8 µm). They are clearly worse than the
    paper's viscoelastic FEM (−3.1 and +4.2 µm).
  - **Why.** The model's thickness trends are too steep. 20 µm more EMC lowers W by 13.3 to 13.8 µm
    in the model (8.2 µm measured), and 25 µm less die by 12.0 to 13.1 µm (3.2 µm measured). By the
    linearised step-4 gradients, no pair of inputs within ±30 % fixes that.

## 1. Setup

**Inputs.** All values are copied from the scikit-fem model's two files, read, not imported:
`physicsnemo/validation/cheng2023_fccsp.py` and `cheng2023_staged.py` (separate repository, not included).

- **Geometry.** Package 15 × 15 mm, die 8.6 × 8.2 mm, bump layer 40 µm. The substrate stack from the
  bottom is solder mask 16, Cu 16, prepreg 45, Cu 18, prepreg 45, Cu 18 and solder mask 10 µm. Above
  it come the bump layer, the die in two slabs and the overmould in two slabs: 12 slabs in all.
  TV1 has EMC 0.430 / die 0.200 mm, TV2 0.450 / 0.200 and TV3 0.450 / 0.175.
- **Materials.** Si 160 GPa / 2.8 ppm and Cu 121 GPa / 16.3 ppm come from the paper's text. EMC,
  prepreg and solder-mask modulus and CTE curves were read off its Figure 6 by eye and are
  interpolated linearly. The Poisson ratios are assumed: Si 0.28, Cu 0.34, EMC 0.30, prepreg 0.20,
  solder mask 0.35. The bump layer under the die is smeared: φ × Cu plus (1 − φ) × EMC after
  moulding, with φ = 0.15 assumed.
- **Process.** The substrate is stress-free at 145 °C. Die and bumps are born at an effective
  217 °C (assumed), the EMC at 175 °C (mould cure), and room temperature is 25 °C.

**Staged solve**, as in the scikit-fem model:

- **Stages.** S0 bare substrate at 25 °C; S1 substrate at 217 °C; S2 25 °C with the die and bumps
  born at S1; S3 175 °C; S4 25 °C with the EMC born at S3.
- **Stress in a group.** Each material group g is stress-free when added, on the shape the assembly
  has then: σ_g = C_g(T_s) : (ε(u_s) − ε(u_birth,g) − ε_th,g(T_ref,g → T_s) I). The modulus is taken
  at the stage temperature and ε_th is the integral of the CTE curve.
- **Unborn groups** keep 10⁻⁶ of their 25 °C stiffness and carry no load.

**Discretisation.** Q2 (27-node) hexahedra on a `fem.Hexmesh`, quarter symmetry (u_x = 0 on x = 0,
u_y = 0 on y = 0, u_z = 0 at the bottom centre) and fp64. Every slab boundary is a mesh plane.
Integration uses 3 × 3 × 3 Gauss points, which is exact on these box cells; the same holds in
scikit-fem. Per-cell material data are read through `s.element_index`, with up to two parts per cell,
because the bump layer under the die holds both Cu and EMC.

**Two mesh families.**

- **'compat'** is the scikit-fem mesh: an N × N uniform quarter grid, with the die taken as the cells
  whose centroid lies inside it. At N = 12 this gives a die of 8.75 × 8.75 mm instead of 8.6 × 8.2.
- **'aligned'** has grid lines on the die edges (x = 4.3, y = 4.1 mm) and an element size close to
  7.5/N. It is used from step 3 on.

**Warpage.** W = w(centre) − w(corner) on the substrate bottom, in µm. It equals the bottom
peak-to-valley (ptp), the earlier report's definition, whenever the extremes are the centre and the
corner. That holds at the baseline for every vehicle and mesh here (checked at every run). It does not
hold near the calibrated inputs (§6).

**Uncertain inputs θ**, with their baseline values:

| θ | Baseline | Read from | What it scales |
|---|---|---|---|
| EMC CTE scale | 1 | Figure 6 | the EMC thermal strain 175 → 25 °C ("CTE/shrinkage scale" of the earlier report) |
| EMC modulus scale | 1 | Figure 6 | EMC modulus at every temperature |
| prepreg CTE scale | 1 | Figure 6 | prepreg thermal strain from 145 °C |
| prepreg modulus scale | 1 | Figure 6 | prepreg modulus |
| solder-mask CTE scale | 1 | Figure 6 | solder-mask thermal strain from 145 °C |
| bump area fraction φ | 0.15 | assumed | Cu φ, EMC (1 − φ) in the bump layer under the die |
| die-attach temperature | 217 °C | assumed | S1 temperature and the die's stress-free temperature |

## 2. Step 1: cross-code check against scikit-fem (`scripts/cheng_crosscheck.py`)

The scikit-fem model was re-run unchanged, from this repo with `PYTHONDONTWRITEBYTECODE=1` and the
physicsnemo venv (`scripts/cheng_skfem_reference.py`). The run gives unrounded stage values and the
vertex displacements (`results/03/skfem-ref-n12.{log,npz}`), and it writes nothing under
`physicsnemo/`. Its `git status` was the same before and after, and no file there is newer than this
run, apart from the `.git` directory entry that `git status` itself touches.

The warp model ran on the compat mesh N = 12, one element per slab (46,875 dofs, the same as the
15,625 nodes of the earlier report), with φ = 0.15. For this comparison the material tables were
computed exactly as `cheng2023_staged.py` does: `np.interp` plus a 2001-point trapezoid for the CTE
integrals.

| Stage (W, µm) | scikit-fem TV1 / TV2 / TV3 | warp TV1 / TV2 / TV3 | warp − skfem, relative |
|---|---|---|---|
| S0 bare substrate, 25 °C | 25.1088 / 25.1097 / 25.1075 | 25.1088 / 25.1097 / 25.1074 | −6.1e-7 / −6.1e-7 / −5.8e-7 |
| S1 217 °C | 3.4578 / 3.4585 / 3.4568 | 3.4578 / 3.4585 / 3.4568 | −1.0e-6 / −1.1e-6 / −1.0e-6 |
| S2 after die attach, 25 °C | 355.4333 / 355.4329 / 386.1830 | 355.4333 / 355.4328 / 386.1830 | −8.2e-8 / −7.5e-8 / −8.4e-8 |
| S3 175 °C | 76.2852 / 76.2845 / 83.6876 | 76.2851 / 76.2845 / 83.6876 | −1.2e-7 / −1.2e-7 / −1.3e-7 |
| S4 after mould cure, 25 °C | 102.0422 / 87.3614 / 74.7549 | 102.0422 / 87.3614 / 74.7549 | −8.3e-8 / −9.4e-8 / −1.3e-7 |

(`results/03/crosscheck-n12.{log,json}`.)

- **Vertex displacements.** The largest difference over all vertices and stages is
  **3.2e-5 µm**, against displacements of up to 387 µm.
- **Material tables.** With the warp material kernel instead (exact integrals of the
  piecewise-linear CTE curves, used from here on), S4 moves by a further −8e-8 to −1.2e-7 relative.
- **Source of the remaining 1e-7 to 1e-6.** Most likely round-off in a poorly conditioned system,
  not a modelling difference. Changing only the sparse direct solver's ordering and pivoting, from
  symmetric-mode minimum degree to scipy's default COLAMD with partial pivoting, moves the warp
  values by 1.0e-8 to 1.2e-7 (`results/03/solver-roundoff-n12.log`). That is the same order, but up
  to 10 times smaller than the largest cross-code difference, which is on the smallest stage value
  (S1, 3.5 µm). Two sources make the system
  poorly conditioned: the 10⁻⁶ unborn stiffness, and 10 µm layers under 0.625 mm cells. The relative
  residuals are 7.5e-14 to 3.3e-12.
- **Speed.** One vehicle, all five stages: warp **26.4 to 43.9 s** (TV3 26.4, TV1 42.4, TV2 43.9 s),
  against **85.4 to 182.2 s** for scikit-fem (TV3 85.4, TV2 97.6, TV1 182.2 s). Both ran in parallel
  with other jobs of the re-run.

## 3. Step 2: independent check of the staged solve (`scripts/cheng_staged_check.py`)

**Case.** A square three-layer plate, 15 × 15 mm, as a quarter model with the same symmetry
conditions. It uses the same `Staged` class, integrands, birth logic and solver as the package.

| Layer | t (mm) | E at T1 / at T2 (MPa) | α (1/K) |
|---|---|---|---|
| a (substrate-like) | 0.168 | 17,500 / 24,000 ('tdep') or 17,500 / 17,500 ('const') | 15e-6 |
| b (Si) | 0.200 | 160,000 | 2.8e-6 |
| c (EMC-like) | 0.190 | 20,700 | 10e-6 |

**Staging.** Stage A: a + b are born at T0 = 217 °C and solved at T1 = 175 °C, with c unborn.
Stage B: c is born at T1 on the curved a + b, and everything is cooled to T2 = 25 °C.

**Closed form, no FEM.** In the interior of a free plate under uniform temperature, the exact linear
3-D solution is equibiaxial: ε_xx = ε_yy = e₀ + κz and w = −κ(x² + y²)/2, with modulus E/(1 − ν) in
each layer. Force and moment balance give a 2 × 2 system for (e₀, κ) at each stage.

- **Stage B** uses the code's total-strain form. Layers a and b carry α(T2 − T0) at E(T2). Layer c
  carries α_c(T2 − T1), plus the stage A strain e₀,A + κ_A z as its birth strain.
- **The 10⁻⁶ unborn layer** is included in stage A.
- **Constant moduli.** The result equals the superposition κ_ab(T1 − T0) + κ_abc(T2 − T1) of two
  one-step multilayer curvatures to 1.3e-7. The difference is the 10⁻⁶ layer. The a + b one-step
  curvature equals 01's Timoshenko formula (biaxial moduli) to all 11 printed digits.

**FEM side.** κ comes from a least-squares fit of w − w(0) = −κr²/2 to the bottom vertices with
x, y ≤ 3.75 mm.

| Case (all ν = 0.3) | Mesh | κ_A rel. error | κ_B rel. error | fit rms (µm) |
|---|---|---|---|---|
| const | N = 12, 1 element/layer | +1.5e-6 | +7.1e-7 | ≤ 5.9e-6 |
| const | N = 12, 2 elements/layer | +1.2e-6 | +4.5e-7 | ≤ 4.4e-6 |
| const | N = 24, 1 element/layer | +2.1e-7 | −9.6e-8 | ≤ 7.1e-7 |
| tdep | N = 12, 1 | +1.5e-6 | +5.5e-7 | ≤ 5.9e-6 |
| tdep | N = 12, 2 | +1.2e-6 | +3.4e-7 | ≤ 4.4e-6 |
| tdep | N = 24, 1 | +2.1e-7 | −2.6e-8 | ≤ 7.1e-7 |

Closed forms: κ_A = 1.2399171034e-3, κ_B = 1.8230947187e-3 (const) and 2.6551776675e-3 (tdep), all
in 1/mm (`results/03/staged-check.{log,json}`).

- **The staging is right.** It agrees with the closed form to the 1e-7 level, and the error falls
  with refinement.
- **The corner differs from the interior paraboloid.** The corner value of W departs from κ·r²/2 by
  +1.4e-3 to +3.6e-3 in stage B, and by more on finer meshes. That is the free-edge boundary layer,
  a real 3-D effect that the paraboloid lacks. It is also why W at the corner converges more slowly
  than the curvature (§4).
- **A finding: the closed form is exact only for equal Poisson ratios.** With ν = 0.20 / 0.28 /
  0.30, the 3-D plate departs from it by +5.0e-4 to +5.9e-4 (stage A) and +2.1e-3 to +2.4e-3
  (stage B), and refining does not remove it. A one-stage bilayer control
  (`scripts/cheng_poisson_edge.py`, `results/03/poisson-edge.log`) gives:
  - +5.0e-4 for the 15 mm plate and +1.8e-4 to +2.5e-4 for a 30 mm plate;
  - +1.5e-6 with equal ν, and −4.4e-9 with ν = 0.
- **Mechanism.** Within about one thickness of a free edge, σ_n → 0, so the edge strip carries
  uniaxial instead of biaxial stress. Its excess edge-parallel stress resultant is
  −Σ∫ν_i σ_int,i dz, which is zero only when all ν are equal. The resulting edge-line moment bends
  the whole plate by an amount ∝ thickness/size. Plate formulas that use E/(1 − ν) per layer
  therefore miss a few 1e-4 of the 3-D answer at these aspect ratios. That is far below the input
  uncertainties here.

## 4. Step 3: mesh study (`scripts/cheng_mesh_study.py`, `scripts/summarize_03_mesh.py`)

TV1, baseline inputs, aligned meshes (`results/03/mesh-study-a.{log,json}`,
`results/03/mesh-summary.txt`). Rows marked * are from the first run of campaign 03 and were not re-run
(N = 24 and N = 32: extrapolated peak memory about 33 GB and about 73 GB, above the 30 GB limit; N = 12
with 2 elements per slab: estimated about 12.6 GB, above the 12 GB per-solve budget); they are in
`results/03/first-run/`.

| Mesh | dofs | max cell (mm) | S0 | S2 | S3 | **W (S4)** | change | wall (s) |
|---|---|---|---|---|---|---|---|---|
| aligned N = 8 | 21,675 | 1.067 | 25.109 | 343.67 | 73.51 | **93.618** | | 7.0 |
| aligned N = 12 | 46,875 | 0.680 | 25.108 | 341.15 | 72.75 | **92.756** | −0.862 | 28.6 |
| aligned N = 16 | 81,675 | 0.486 | 25.111 | 340.07 | 72.34 | **92.309** | −0.447 | 90.2 |
| aligned N = 24 * | 180,075 | 0.320 | 25.123 | 339.19 | 71.98 | **91.946** | −0.364 | 357.9 |
| aligned N = 32 (S1, S3, S4 only) * | 316,875 | 0.241 | | | 71.80 | **91.776** | −0.170 | 519.9 |
| aligned N = 12, 2 elements per slab * | 91,875 | 0.680 | 25.108 | 341.15 | 72.75 | **92.756** | +0.0001 vs 1 | 95.3 |
| compat N = 12 (die 8.75 × 8.75 mm) | 46,875 | 0.625 | 25.109 | 355.43 | 76.29 | **102.042** | | 28.8 |

- **The final warpage converges, slowly.** The three finest levels (N = 16, 24, 32; the last two are the first run, not re-run, above 30 GB) give an observed order of
  **1.05** in the largest cell size and a Richardson estimate of **W∞ = 91.28 µm**. N = 12 is
  +1.62 % above it, N = 24 +0.73 % and N = 32 +0.54 %. The die-edge and free-edge singularities
  limit the rate. The order rests on three points with unequal size ratios (the graded grids).
  Assuming an order between 1 and 2, extrapolating from the two finest meshes gives
  91.26 to 91.55 µm. The N = 8 to N = 16 rows were re-run and reproduced.
- **Through the thickness it is converged.** Two elements per slab change W by 1e-4 µm (first run; the 2-element row is not re-run).
- **The die-edge rounding of the earlier mesh was a 10 % effect.** It moves W by +9.3 µm, about
  six times the discretisation error at N = 12. The earlier 102 / 87 / 75 µm become
  92.76 / 78.99 / 66.99 µm (N = 12) and 91.95 / 78.19 / 66.14 µm (N = 24, first run, not re-run) with the die at its real
  size.
- **N = 12 is used for gradients and calibration.** Its error (+1.6 %, nearly the same for all three
  vehicles: N = 12 / N = 24 = 1.0088 / 1.0102 / 1.0128, N = 24 from the first run) is small next to the 40 µm gap to the
  measurements.

## 5. Step 4: gradients (`scripts/cheng_gradients.py`)

**Method**, extending 02 §2 to a chain of solves, all on one `wp.Tape`:

1. a warp kernel maps θ to per-stage material tables: piecewise-linear modulus, exact integral of the
   CTE curve, and the scales;
2. a kernel maps those to per-cell arrays (with φ);
3. per stage, one `fem.integrate` of the residual R_s = f_s + Σ_born K_g(θ) u_birth,g − K_s(θ) u_s.

It is recorded at u_s = 0, so its value is the load.

**The solves.** Each solve is scipy SuperLU outside the tape. Its adjoint is a `tape.record_func`
that solves K_sᵀ λ_s = (∂W/∂u_s) with the forward factors.

**What the backward pass does.** It runs S4 → S3 → S1. The adjoint of R_4 also pushes K_emcᵀλ_4
and K_dieᵀλ_4 into the gradients of the birth fields u_3 and u_1. Those then become the right-hand
sides of the S3 and S1 adjoint solves. So the pass yields λ_4ᵀ∂R_4/∂θ + λ_3ᵀ∂R_3/∂θ + λ_1ᵀ∂R_1/∂θ
for all seven inputs. Only S1, S3 and S4 are solved, because W does not depend on S0 or S2.

**FD.** Central differences, relative steps h = 1e-2 and 1e-3, with the die-attach temperature
stepped by h × 217 °C. At ±2.2 °C it stays inside the 200 to 220 °C table segment.

**TV1, aligned N = 12, W = 92.7561 µm** (`results/03/gradients-n12-TV1.{log,json}`):

| θ | AD dW/dθ (µm per unit θ) | FD h = 1e-2 (rel. diff.) | FD h = 1e-3 (rel. diff.) | S = (θ/W)·dW/dθ |
|---|---|---|---|---|
| EMC CTE scale | −2.87679269e+02 | −2.87679269e+02 (−1.5e-12) | −2.87679269e+02 (+9.6e-12) | −3.1015 |
| EMC modulus scale | −9.37186696e+01 | −9.37210903e+01 (−2.6e-05) | −9.37186380e+01 (+3.4e-07) | −1.0104 |
| prepreg CTE scale | +4.44770637e+01 | +4.44770642e+01 (−1.2e-08) | +4.44770661e+01 (−5.4e-08) | +0.4795 |
| prepreg modulus scale | −6.42424956e+00 | −6.42432810e+00 (−1.2e-05) | −6.42398554e+00 (+4.1e-05) | −0.0693 |
| solder-mask CTE scale | +1.28104831e+01 | +1.28104831e+01 (−8.0e-10) | +1.28104827e+01 (+3.0e-08) | +0.1381 |
| bump fraction φ | +2.35324885e+01 | +2.35326857e+01 (−8.4e-06) | +2.35328719e+01 (−1.6e-05) | +0.0381 |
| die-attach temperature (µm/°C) | +1.76519830e+00 | +1.76519687e+00 (+8.1e-07) | +1.76519799e+00 (+1.8e-07) | **+3.6539** ¹ |

¹ For the temperature, S = ((T_bond − 25 °C)/W)·dW/dT_bond: % change of W per 1 % of the cooling
range, because °C has an arbitrary zero. With θ = 217 instead, S = 4.13.

**How the AD and FD columns compare:**

- **The CTE scales.** W is exactly linear in the three CTE scales, since they enter only the loads.
  FD there is exact up to round-off (1e-12 to 5e-8).
- **The stiffness-type inputs** (moduli, φ). FD carries truncation error at h = 1e-2 and round-off
  at 1e-3; smaller steps were worse on the N = 4 test mesh. AD agrees with the better of the two steps
  to ≤ 1.2e-5 (prepreg modulus).
- **The same holds for TV2 and TV3** (`results/03/gradients-n12-TV{2,3}.*`). The worst best-step
  differences are 1.2e-5 (TV2, prepreg modulus) and 1.6e-5 (TV3, φ). At either single step the worst
  is 5.0e-5 (TV3, prepreg modulus, h = 1e-3).

**Ranking**, by |S|:

| Rank | θ | S, TV1 | S, TV2 | S, TV3 | S, TV1 at N = 24 (first run) |
|---|---|---|---|---|---|
| 1 | die-attach temperature | +3.65 | +4.29 | +5.52 | +3.65 |
| 2 | EMC CTE scale | −3.10 | −3.67 | −4.68 | −3.13 |
| 3 | EMC modulus scale | −1.01 | −1.18 | −1.41 | −1.02 |
| 4 | prepreg CTE scale | +0.48 | +0.54 | +0.65 | +0.48 |
| 5 | solder-mask CTE scale | +0.14 | +0.15 | +0.18 | +0.14 |
| 6 | prepreg modulus scale | −0.069 | −0.063 | −0.070 | −0.071 |
| 7 | bump fraction φ | +0.038 | +0.044 | +0.050 | +0.037 |

The N = 24 values are from AD only (`results/03/first-run/gradients-n24-TV1-adonly.{log,json}`); first run, not re-run (above 30 GB). They differ
from N = 12 by ≤ 2.5 %, and the order is unchanged.

**Reading for a packaging engineer** (local slopes at this baseline of a linear-elastic model; not
design rules):

- **The die-attach temperature matters most.** +1.77 µm per °C: the temperature at which the die
  becomes bonded sets how much die–substrate mismatch is locked in before moulding.
- **EMC CTE.** 1 % more EMC CTE takes 2.9 µm off W, because the EMC shrinkage counteracts the
  die-attach bow. This agrees with the earlier report's slope of 29 µm per 0.1 of EMC scale (N = 8,
  compat).
- **Why |S| grows from TV1 to TV3.** W is the small difference of two large opposing effects, and
  it is smallest for TV3.
- **The bump fraction**, which the paper does not give, barely matters (0.04).

## 6. Step 5: calibration with hold-out (`scripts/cheng_calibrate.py`)

**Protocol.** `results/03-protocol.md`, written before the first calibration run, with
SHA-256 `26e2481a…e392e0` in `results/03/protocol.sha256` (hash of the file without its written date; applied unchanged by the re-run).
Its main points:

- **Inputs fitted:** the EMC CTE scale and the EMC modulus scale, the two Figure 6 inputs with the
  largest |S|, bounds [0.7, 1.3].
- **Fit:** least squares on W in µm, scipy `least_squares` ('trf') with the AD Jacobian, mesh
  aligned N = 12.
- **Verdict rule:** the hold-out passes if its error is ≤ 10 % of the measured value.

The protocol also recorded, before any run, that a bound would probably be active and that every
input pair is ill-conditioned (condition number 408 for split A).

**Deviation, disclosed.** The first attempt of both splits aborted at the solver's first trial step.
The evaluation wrapper asserted ptp = |W|, and at that trial point the bottom extremes were no longer
at the centre and the corner (the aborted logs are not kept in `results/03/`). The assertion was
replaced by logging ptp next to W, which is what the protocol says ("checked"). Both splits were then
re-run once with identical settings; the protocol was not edited.

| | Split A: fit TV1 + TV2 → predict **TV3** | Split B: fit TV2 + TV3 → predict **TV1** |
|---|---|---|
| Fitted EMC CTE scale | 1.0549 | 1.0303 |
| Fitted EMC modulus scale | **1.3000 (upper bound)** | **1.3000 (upper bound)** |
| Fit residuals (µm) | TV1 +2.57, TV2 −2.56 | TV2 +4.86, TV3 −4.52 |
| Relative Jacobian condition at the fit | 206 | 85 |
| Evaluations (forward + adjoint, both vehicles), wall time | 14, 691 s | 15, 736 s |
| **Hold-out W, calibrated** | **25.51 µm vs 38.0 measured** | **59.36 µm vs 49.4 measured** |
| Hold-out error, calibrated | **−12.49 µm (−32.9 %)** | **+9.96 µm (+20.2 %)** |
| Hold-out error, uncalibrated model (same mesh) | +28.99 µm (+76.3 %) | +43.36 µm (+87.8 %) |
| Hold-out error, paper's elastic FEM | −18.0 µm (−47.4 %) | −18.8 µm (−38.1 %) |
| Hold-out error, paper's viscoelastic FEM | −3.1 µm (−8.2 %) | +4.2 µm (+8.5 %) |
| Verdict (protocol) | **fails** (12.5 > 3.8 µm), **bound-limited** | **fails** (10.0 > 4.9 µm), **bound-limited** |

(`results/03/calib-{A,B}.{log,json}`.)

**Calibration only works by pushing a parameter to a bound, and even so neither the fit nor the
hold-out is good.** Specifically:

- **The fit cannot close.** Both splits drive the EMC modulus to +30 % and still leave a residual on
  each fitted vehicle, of opposite signs. TV1 and TV2 differ only by 20 µm of mould cap, so every
  input moves them almost in proportion. The fit can lower both by about 40 µm, but it cannot bring
  the model's TV1 − TV2 difference (13.3 to 13.8 µm) down to the measured 8.2 µm.
- **The hold-out tests a different trend, and the model gets it wrong.** Split A predicts the die
  thickness effect. In the model TV2 → TV3 lowers W by 13.1 µm (38.64 → 25.51); measured, by 3.2 µm
  (41.2 → 38.0). Split B predicts the EMC thickness effect and over-predicts it in the same way
  (+13.3 µm against +8.2).
- **Where the fit stops does not matter.** A post-hoc check, outside the protocol
  (`scripts/cheng_valley_posthoc.py`, `results/03/valley-posthoc.{log,json}`), shows the
  least-squares valley is flat. Along the solver's path from EMC modulus 1.10 to 1.30, the residual
  sum of squares falls from 18.6 to 13.2 µm² (split A). The TV3 prediction stays at
  25.1 to 25.9 µm, and TV1 (split B) at 59.4 to 61.1 µm.
- **The comparison with the paper.** The calibrated model is better than the uncalibrated one and
  better than the paper's elastic FEM in magnitude. It is much worse than the paper's viscoelastic
  FEM, which itself lands within 8.5 % on both vehicles. That is consistent with the missing
  physics: cure shrinkage and the viscoelastic EMC act after moulding. Two elastic scale factors on
  EMC curves read by eye cannot stand in for them.
- **The warpage definition matters near the fitted values.** There the bottom surface is no longer a
  simple bowl, and ptp exceeds W. At the split A fit, ptp is 53.36 / 41.88 / 31.94 µm against
  W = 51.97 / 38.64 / 25.51. Measured against ptp instead, the TV3 error would be −6.1 µm (−16 %), a
  post-hoc observation that does not change the verdict. The paper's own definition was not checked
  here.

**Robustness on N = 24** (first run, not re-run (above 30 GB); protocol §robustness; forward only with the fitted values;
`scripts/cheng_forward.py`, `results/03/first-run/forward-n24-{baseline,calib-A,calib-B}.{log,json}`; TV1
baseline from the mesh study):

| W (µm), aligned N = 24 | TV1 | TV2 | TV3 | Hold-out error |
|---|---|---|---|---|
| Uncalibrated | 91.95 | 78.19 | 66.14 | TV3 +28.14, TV1 +42.55 |
| Split A values (1.0549, 1.3) | 51.19 (+1.79) | 37.86 (−3.34) | **24.68** | **TV3 −13.32 µm (−35 %)** |
| Split B values (1.0303, 1.3) | **58.58** | 45.28 (+4.08) | 32.66 (−5.34) | **TV1 +9.18 µm (+18.6 %)** |
| Measured | 49.4 | 41.2 | 38.0 | |

The values in brackets are the residuals on the fitted vehicles. The finer mesh moves every number
by under 1 µm, and the verdicts stand.

## 7. Step 6: cost (CPU)

All runs below solve the three stages W needs (S1, S3, S4). The timing run
(`scripts/cheng_timing.py`, `results/03/timing-n12-TV1.json`) and the step 4 run ran in the re-run
alongside other jobs (up to three at once on the 18 cores; each job is essentially single-threaded),
so no run here is clean.

| TV1 | N = 12, timing run | N = 12, step 4 run | N = 24, AD only (first run, not re-run, above 30 GB) |
|---|---|---|---|
| dofs | 46,875 | 46,875 | 180,075 |
| Forward only | 49.9 s (factorisation 37.6, K assembly 9.0, residuals 2.7) | 16.0 s | 242.0 s (factorisation 222.9) |
| AD: forward + adjoint, all 7 gradients | **55.0 s** | 19.9 s | 255.9 s |
| of which backward pass / adjoint solves | 9.0 s / 0.35 s | 3.8 s / 0.18 s | 21.3 s / 3.4 s |
| AD ÷ forward | **1.10** | 1.24 | 1.06 |
| Central FD, 7 parameters, one step (14 forward runs) | **302.1 s** | 219.7 s and 224.1 s | not run |
| FD ÷ AD | **5.5** | 11.1 | |

The N = 24 column is the first run's (concurrent with other jobs), not re-run (extrapolated peak memory
about 33 GB, above the 30 GB limit), so it is not comparable with the re-run columns.

- **AD costs about one forward run plus a tenth to a quarter.** The adjoint solves reuse the SuperLU
  factors (0.35 s for three solves against 37.6 s of factorisation in the timing run). The rest of the
  backward pass, 8.6 s, is the adjoint of the three residual integrates and of the small material and
  cell kernels. It is more than the forward residuals (2.7 s), because it differentiates through three
  discrete fields per cell.
- **FD grows with the parameter count, AD does not.** 7 parameters cost 14 forward runs. With two
  steps, as in step 4, that is 28 runs, against one AD pass.
- **Calibration.** Each least-squares evaluation was one AD pass per fitted vehicle, about 42 s for
  two vehicles. A split took 14 to 15 evaluations (691 to 736 s).
- **Other timings.** All five stages, compat N = 12: warp 26.4 to 43.9 s against scikit-fem 85.4 to 182.2 s
  (§2). Kernel compilation is cached: the first AD pass of a fresh process took 62.0 s against 55.0 s
  for a warm one (timing run). JIT compilation from an empty cache was not timed for this model.
- **The factorisation dominates and grows fastest.** It is 75 % of a forward run at N = 12 (timing
  run) and 86 % of the solve at N = 16 (77.6 of 90.2 s in the mesh study); in the first run it was
  92 % at N = 24 and N = 32 took 485 s of factorisation for three stages (first run, not re-run). On this CPU, a better sparse
  solver (a multithreaded Cholesky, or warp CG on a GPU) is the first thing to change; neither was
  tried.

## 8. Warp: what was easy, what was awkward

**Easy:**

- **The 3-D port was short.** `fem.Hexmesh` with `grid_to_hexes`, a Q2 vector space,
  `RegularQuadrature(order=4)`, and per-cell material arrays read via `s.element_index`. The two
  integrands are 01's, lifted to 3-D, plus birth-strain fields. The cross-code check passed on the
  first full run.
- **Several fields in one integrand.** Discrete fields as extra integrand arguments (u, u_birth,1,
  u_birth,2) worked. The backward pass of a linear-form integrate returns correct gradients with
  respect to their dof values: ±Kᵀλ to 8e-16 (`scripts/check_field_grad.py`,
  `results/03/check-field-grad.log`). That is what makes a staged chain differentiable.
- **The material law sits on the tape.** Piecewise-linear interpolation and exact CTE integrals in a
  warp kernel, with constant-bound loops so they unroll, gave correct dW/dT_bond, including the
  stage temperature and the die's reference temperature.

**Awkward, and one serious pitfall:**

- **`fem.integrate` reuses one cached struct instance per integrand kernel** for the field and value
  arguments, and refills it on every call. The tape records a reference to it. So with several taped
  integrates of the same integrand (one per stage), the backward of every one but the last reads the
  last call's fields and values.
  - **The failure is silent.** The forward is correct and W is correct; only the gradients of inputs
    that act before the last stage are wrong.
  - **How wrong:** 15 % to over 100 % (`scripts/cheng_struct_pitfall.py`,
    `results/03/struct-pitfall.log`).
    The die-attach temperature gradient came out −0.07 instead of +1.84 µm/°C on the N = 4 test
    mesh; the EMC CTE gradient (last stage only) was right.
  - **A trap for the first test.** The very first integrate in a process uses its own struct, so a
    two-stage test run first can pass.
  - **The fix:** `snapshot_struct_args()` in `scripts/cheng_warp.py` deep-copies the struct
    arguments of the newly recorded launches after each taped integrate. With it, repeated runs give
    identical gradients that match FD (worst 2.7e-5 at N = 4).
  - **What it means for others:** 02's single-solve tape could not show this. Any multi-solve
    warp.fem adjoint (time stepping, staging, optimisation loops) needs the copy or one integrand per
    use.
- **Array stores zero their gradient in the adjoint.** In warp, the adjoint of `a[i] = x` adds
  a.grad[i] to x's gradient and then clears a.grad[i] (`adj_array_store`, `native/array.h`). After
  `tape.backward`, intermediate arrays such as the material tables therefore read as zero gradient.
  Read θ.grad, or keep the intermediate as a leaf.
- **Default assembly cost.** The default quadrature order is the sum of the field degrees, which is 8
  for an integrand with four Q2 fields. Passing `RegularQuadrature(order=4)` keeps 27 points per cell.
- **On CPU the direct solver dominates.** SuperLU, single-threaded, takes 60 to 86 % of a solve
  from N = 8 to N = 16 (mesh study, `factor_s` against `s`; §7). warp's CPU CG was not tried here; 02 already showed it is slower than SuperLU on CPU.

## 9. Limits

- **Linear elastic, small deflection.** No viscoelasticity, no cure-shrinkage model beyond the
  reading of the CTE curve, no plasticity in the solder or copper, no large deflection. The paper's
  own FEM moves from 30.6 to 53.6 µm (TV1) when its EMC is made viscoelastic, a 23 µm effect of
  physics this model does not have.
- **Figure 6 read by eye.** The EMC, prepreg and solder-mask curves are approximate. The "scales"
  multiply whole curves, so they cannot change their shape (for example the glass-transition
  region).
- **Assumptions not in the paper.** The Poisson ratios; full copper sheets for the metal layers; the
  die bonded at an effective 217 °C; a smeared bump layer with φ = 0.15; perfect bonding; unborn
  material at 10⁻⁶ stiffness.
- **Three data points, no measurement uncertainty given.** Each split fits 2 parameters to 2 points
  and tests on 1. A pass would not have been a validation. The failure points to the model form
  (elastic EMC, no cure shrinkage), not only to the two inputs.
- **Calibration ≠ validation.** The fitted EMC values (CTE ×1.03 to 1.05, modulus ×1.3) are best
  read as compensating factors for missing physics, not as material properties.
- **The warpage definition.** W = centre − corner on the substrate bottom, as fixed in the protocol.
  The paper's measured definition was not checked, and near the fitted values ptp and W differ by up
  to 6.4 µm.
- **Mesh.** Gradients and calibration ran at N = 12, which is +1.6 % against the Richardson estimate
  (§4; from the first run's N = 24 and N = 32, not re-run); convergence is slow (order ≈ 1).
- **CPU only, single runs**, some of them concurrent with other jobs (§7). There is no GPU on this
  Mac.

## Files

- `scripts/cheng_warp.py`: inputs (copied), mesh builder (compat / aligned), material and cell
  kernels, integrands, the `Staged` solver with tape + adjoints, and `snapshot_struct_args`.
- `scripts/cheng_skfem_reference.py`: re-runs the scikit-fem model read-only →
  `results/03/skfem-ref-n12.{log,npz}`.
- `scripts/cheng_crosscheck.py` → `results/03/crosscheck-n12.{log,json}`;
  `scripts/cheng_solver_roundoff.py` → `results/03/solver-roundoff-n12.log`.
- `scripts/cheng_staged_check.py` → `results/03/staged-check.{log,json}`;
  `scripts/cheng_poisson_edge.py` → `results/03/poisson-edge.log`.
- `scripts/cheng_mesh_study.py`, `scripts/summarize_03_mesh.py` →
  `results/03/mesh-study-a.{log,json}`, `results/03/mesh-summary.txt` (re-run rows); the first run's
  `mesh-study-{a,b}.{log,json}` and `mesh-summary.txt` with the N = 24 and N = 32 rows are in
  `results/03/first-run/`.
- `scripts/cheng_gradients.py` → `results/03/gradients-n12-TV{1,2,3}.{log,json}`,
  `results/03/first-run/gradients-n24-TV1-adonly.{log,json}` (first run);
  `scripts/cheng_struct_pitfall.py` → `results/03/struct-pitfall.log`.
- `results/03-protocol.md`, `results/03/protocol.sha256`.
- Queue and job lists and the event log of the re-run: `results/rerun-2026-12-11/` (`queue.log`,
  `jobs-*.txt`, `plan.md`, `REPORT.md`).
- `scripts/cheng_calibrate.py` → `results/03/calib-{A,B}.{log,json}`;
  `scripts/cheng_valley_posthoc.py` (post hoc) →
  `results/03/valley-posthoc.{log,json}`.
- `scripts/cheng_forward.py` → `results/03/first-run/forward-n24-{baseline,calib-A,calib-B}.{log,json}` (first run, not re-run);
  `scripts/cheng_timing.py` → `results/03/timing-n12-TV1.json`.
- `scripts/cheng_export_render.py` → `viz/cheng-field.npz`; `scripts/render_blender_cheng.py` →
  `viz/cheng-still.png` and `viz/cheng-process.mp4`. These show TV1 at the baseline inputs,
  aligned N = 12, as a half package cut at the centre, with displacement ×10 and thickness ×5
  (stated on the image). Parts appear in process order, and between stages the frames are linearly
  interpolated. The shapes are our result, not the paper's figure.

## References

[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.

## Post-hoc note, 2026-12-01: input and referent uncertainty (campaign 14)

Added after campaign 14 (`results/14-uncertainty-03-04.md`; protocol `results/14-protocol.md`). Nothing above is edited by this note (the record above was updated from the re-run of 2026-12-11, `results/rerun-2026-12-11/REPORT.md` section 8; the notes below were not), and
the hold-out verdict under `results/03-protocol.md` (fail) stands.

- **The paper does state a measured range.** Sec. 9 says no measurement uncertainty is given. Cheng et al. [1] print, beside
  each measured average (49.4, 41.2 and 38.0 µm), a "Warpage range" of 42.0 to 58.0, 35.0 to 49.0 and 34.0 to 42.0 µm. The
  number of units and what the range is (unit scatter or instrument) are not stated.
- **Model form is not established as the cause.** Campaign 14 gave every one of 38 inputs a range (most of them an assumed
  ±30 %, not a sourced one) and propagated them. The model interval contains all three measured values, and the measured
  thickness trends (compared as averages, 8.2 and 3.2 µm); forward runs reach them, not only linear sums. The trends overlap
  once the assumed ranges are at 0.40 (mould) and 0.26 (die) of their size. So "the failure points to the model form" in
  Sec. 9 is one possible cause, not the established cause: input uncertainty at these ranges is not excluded. The largest
  single contribution is the assumed ±30 % on copper's CTE (±107 µm on W), which no source here supports; sourced, narrower
  ranges could change the result.
- The paper's own viscoelastic FEM (TV1 30.6 → 53.6 µm, Sec. 9) still makes model form a likely cause. Campaign 14 does
  not decide between the two.

## Post-hoc note, 2026-12-01: the paper's viscoelastic mould compound added (campaign 16)

Added after campaign 16 (`results/16-cheng-ve.md`; protocol `results/16-protocol.md`). Nothing above is edited by this note (the record above was updated from the re-run of 2026-12-11, `results/rerun-2026-12-11/REPORT.md` section 8; the notes below were not), and the
hold-out verdict under `results/03-protocol.md` (fail) stands.

- **Relaxation of the EMC is not the missing physics.** Campaign 16 added the paper's viscoelastic EMC (the Table 3 Prony
  series and the shift of its Eq. 4; E0 and the reference temperature read twice from Figs. 7 and 6a; cooling time assumed,
  10 min to 6 h) with every other input as in this campaign's primary, no calibration and no cure shrinkage. W rises to
  143.2 / 130.4 / 123.4 µm at the primary inputs, 2.9 to 3.25 times the measured means (the elastic model above: 1.8 to
  1.9 times); at each of the nine settings of the readings and the cooling time it lies above the elastic value, at 2.7 to
  3.5 times the measured means. About four fifths of the rise is the relaxation, the rest the paper's lower
  glassy modulus. This holds under that campaign's assumptions: one tensile relaxation function with a constant Poisson
  ratio, E0 independent of temperature, the cooling time in the assumed range.
- The paper's own FEM rises too (TV1 30.6 → 53.6 µm, Sec. 9), but from an elastic baseline three times lower than ours, so
  the gap between the two models lies in the elastic model (inputs, die-attach temperature, staging), not in the
  viscoelastic part.
- The thickness trends move towards the measured ones (die 12.0 → 7.0 µm against 3.2; mould 13.8 → 12.7 µm against 8.2).
  Under campaign 16's trend rule (new there, fixed before its runs) the mould trend passes and the die trend is not decidable.
- What remains of Sec. 9's diagnosis: cure shrinkage (not in the paper, not tested) and the inputs (campaign 14: not
  excluded at assumed ranges).
