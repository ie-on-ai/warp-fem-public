# 02: Gradients of the bilayer curvature in warp (tape + adjoint) vs Timoshenko's exact derivatives

Re-run 2026-12-11. Apple M5 Max, CPU only, warp-lang 1.19.0, Python 3.12, scipy 1.18.1, sympy 1.14.0
(added to this venv for the exact derivatives). All data is synthetic, with the illustrative values of
01; **no company data**.

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result:** warp's tape, with the adjoint of the linear solve inserted by hand, gives dκ/dθ for all
material and load parameters and for every mesh vertex from **one forward and one adjoint solve**.
Against the exact derivatives of Timoshenko's plane-stress formula, the relative error is
**2.3e-11 to 2.0e-8** for the four requested parameters across five meshes (510 to 104,130
unknowns), and at most 1.2e-9 up to 26,466 unknowns. That is the round-off level of the forward κ
itself (01). Central finite differences of the same forward model have worst-case errors 300 to
160,000 times larger, depending on mesh and step (1.9e-7 to 2.3e-4), and cost 2 forward solves per
parameter: at 104,130 unknowns,
**10.3 s for the 4 parameters against 3.28 s for AD (3.2×)**, or 33.4 s for all 9 parameters AD
returns (10×). Per 1 % change, κ moves **+1.35 % for α_EMC, +1.00 % for ΔT, +0.59 % for t_EMC,
+0.54 % for E_EMC**.

## 1. Setup

The model of 01 (`scripts/bilayer_timoshenko.py`, `results/01-bilayer-timoshenko.md`) unchanged:

- Si 0.5 mm (E 130,000 MPa, ν 0.28, α 2.6e-6 /K) under EMC 0.3 mm (E 20,000 MPa, ν 0.30,
  α 10e-6 /K), ΔT = −100 K, L = 20 mm; values from `physicsnemo/stage1/check_timoshenko.py:13` (separate repository, not included).
- Plane stress, Q2 (9-node quads), interface on a mesh line, pin at the bottom-left corner, roller at
  the bottom-right corner, fp64.
- κ = 2c of the least-squares parabola fitted to the bottom-surface u_y over the middle 50 %.
  Timoshenko, plane stress: κ = +7.137344208069e-04 1/mm.
- Meshes: levels 1 to 5 of 01, i.e. k = 1, 2, 4, 8, 16 rows per layer and 25k columns.

**Parameters.** The four requested, at the baseline: α_EMC, E_EMC, ΔT (material and load) and t_EMC
(geometry). The same backward pass also returns E_Si, α_Si, ν_Si, ν_EMC and, through a second
velocity field, t_Si; they are reported as extras.

The differentiable forward code reuses 01's `layer_props`, `lame`, `thermal_modulus`,
`build_geometry` and `bsr_to_scipy` unchanged. Only the two integrands are new, because they read
(E, ν, α) and ΔT from an array instead of from launch constants. At every level its κ equals 01's
`solve_strip` κ to ≤ 7e-13 relative (`results/02-main.log`, "01 model").

## 2. Method

**What is differentiated.** κ(θ), where u solves K(θ) u = f(θ) on the free dofs:

- **κ = g · u.** The fit is linear in the bottom-surface u_y, so ∂κ/∂u is a fixed weight vector g:
  row 0 of the pseudo-inverse of [x², x, 1] over the window nodes, times 2.
- **Adjoint identity.** With Kᵀλ = g on the free dofs (λ = 0 on the 3 constrained dofs),
  dκ/dθ = λᵀ (∂f/∂θ − ∂K/∂θ · u).

**How the tape is built.** The pattern follows `warp/examples/fem/example_elastic_shape_optimization.py`
(the part commented "Record adjoint of linear solve"). The tape holds three entries:

1. **Residual.** One `fem.integrate` of the linear form R(v) = ∫ c·α·ΔT div v − σ(u):ε(v), with the
   discrete field u. It is recorded while u = 0, so its value is f. Its inputs are
   - `prm`, a float64 array [E_Si, ν_Si, α_Si, E_EMC, ν_EMC, α_EMC, ΔT] with `requires_grad`;
   - the `Quadmesh2D` vertex positions X, also with `requires_grad`.
2. **Adjoint of the solve, via `tape.record_func`.** The forward solve is outside the tape: scipy
   SuperLU on the free dofs, the same solver as 01's reference. The recorded backward function
   - reads ∂κ/∂u from `u.grad`;
   - solves K_ffᵀ λ_f = g_f **once**, reusing the forward LU factors (`lu.solve(..., trans="T")`);
   - writes λ into R's gradient and clears `u.grad`.
3. **κ.** A small warp kernel, κ = Σ g_i u_y(node_i).

`tape.backward(loss=κ)` then runs the adjoint of R's integrate. That adjoint reads the **solved** u
(the arrays are read at backward time), so it produces λᵀ ∂R/∂θ, i.e. the formula above, for every
`prm` entry and every vertex coordinate at once. No derivative was written out by hand.

**t_EMC, as a shape derivative.** The tape gives dκ/dX for every vertex, as in the example. It is
contracted with the velocity V = dX/dt_EMC of a parameterised mesh mapping:

- **"stretch"** (the reported value): the EMC rows scale uniformly, the interface stays fixed and the
  top surface moves by 1. It is the same mapping that `build_geometry` uses when t_EMC changes, and
  so the same one the finite differences see.
- **"top-only"** (a check): only the top-surface vertices move, and the top row of cells absorbs it.
  It agrees with "stretch" to ≤ 4e-11 relative at every level (0 to 3.9e-11; §3).
- **t_Si** (an extra): the Si rows scale and the EMC rows shift up with the interface.

The material switch is a branch, `y < y_int`, on the quadrature point's y. It contributes no
derivative. That is correct here only because the interface is a mesh line, so no quadrature point
ever crosses it.

**Exact reference.** sympy differentiates the plane-stress formula of 01 (`fem.py:31-35` with E and α
unmodified) symbolically. It is evaluated at the baseline with rational inputs to 30 digits
(`exact_derivatives` in the script). ν does not appear in the formula, so the exact dκ/dν is 0.

**Finite differences.** Central differences with relative steps h = 1e-3 and 1e-5. Each perturbed
value is a full forward run through the same code without the tape; a thickness change builds a new
mesh.

**Warp-only cross-check (level 1).** Forward and adjoint both use warp's Jacobi-preconditioned
`bsr_cg` (tol 1e-12) with 01's hand-built projector, as the example does, instead of SuperLU.

## 3. Gradients vs exact (`results/02-main.{log,json}`; tables by `scripts/summarize_02.py`, copy in `results/02-summary.txt`)

**Level 3: 4 + 4 rows × 100 columns, 6,834 unknowns** (κ FEM vs formula: −1.1e-09)

| Parameter | Warp AD dκ/dθ | Exact dκ/dθ | AD rel. error | FD h=1e-3 (rel. error) | FD h=1e-5 (rel. error) | (θ/κ)·dκ/dθ |
|---|---|---|---|---|---|---|
| α_EMC (1/K) | +9.6450597295e+01 | +9.6450597406e+01 | −1.2e-09 | +9.645060e+01 (−1.2e-09) | +9.645060e+01 (−3.6e-09) | **+1.3514** |
| E_EMC (MPa) | +1.9361465157e-08 | +1.9361465164e-08 | −3.7e-10 | +1.936148e-08 (+5.6e-07) | +1.936216e-08 (+3.6e-05) | **+0.5425** |
| ΔT (K) | −7.1373441999e-06 | −7.1373442081e-06 | −1.1e-09 | −7.137344e-06 (−1.4e-09) | −7.137344e-06 (+3.0e-08) | **+1.0000** |
| t_EMC (mm) | +1.4005380290e-03 | +1.4005380287e-03 | +2.0e-10 | +1.400538e-03 (−1.3e-07) | +1.400549e-03 (+8.0e-06) | **+0.5887** |
| *extra:* E_Si | −2.9786869410e-09 | −2.9786869484e-09 | −2.5e-09 | −2.978686e-09 (−3.5e-07) | −2.978392e-09 (−9.9e-05) | −0.5425 |
| *extra:* α_Si | −9.6450597293e+01 | −9.6450597406e+01 | −1.2e-09 | −9.645060e+01 (−1.1e-09) | −9.645059e+01 (−4.6e-08) | −0.3514 |
| *extra:* t_Si | −2.2677916525e-03 | −2.2677916588e-03 | −2.8e-09 | −2.267793e-03 (+4.0e-07) | −2.267823e-03 (+1.4e-05) | −1.5887 |
| *extra:* ν_Si | −3.5e-16 | 0 | (abs.) | −2.5e-09 | −3.2e-07 | −1.4e-13 |
| *extra:* ν_EMC | −2.4e-15 | 0 | (abs.) | −1.1e-09 | −2.3e-08 | −1.0e-12 |

Units of dκ/dθ: 1/mm per unit of θ.

**Level 5: 16 + 16 rows × 400 columns, 104,130 unknowns** (κ FEM vs formula: −2.0e-08)

| Parameter | Warp AD dκ/dθ | Exact dκ/dθ | AD rel. error | FD h=1e-3 (rel. error) | FD h=1e-5 (rel. error) |
|---|---|---|---|---|---|
| α_EMC | +9.6450595482e+01 | +9.6450597406e+01 | −2.0e-08 | +9.645060e+01 (−2.0e-08) | +9.645060e+01 (−2.0e-08) |
| E_EMC | +1.9361465044e-08 | +1.9361465164e-08 | −6.2e-09 | +1.936139e-08 (−3.9e-06) | +1.936596e-08 (+2.3e-04) |
| ΔT | −7.1373440649e-06 | −7.1373442081e-06 | −2.0e-08 | −7.137344e-06 (−2.1e-08) | −7.137345e-06 (+5.5e-08) |
| t_EMC | +1.4005380342e-03 | +1.4005380287e-03 | +3.9e-09 | +1.400551e-03 (+8.9e-06) | +1.400476e-03 (−4.4e-05) |
| *extra:* E_Si | −2.9786868196e-09 | −2.9786869484e-09 | −4.3e-08 | −2.978698e-09 (+3.6e-06) | −2.981410e-09 (+9.1e-04) |
| *extra:* α_Si | −9.6450595513e+01 | −9.6450597406e+01 | −2.0e-08 | −9.645060e+01 (−2.2e-08) | −9.645058e+01 (−1.7e-07) |
| *extra:* t_Si | −2.2677915479e-03 | −2.2677916588e-03 | −4.9e-08 | −2.267793e-03 (+7.4e-07) | −2.267850e-03 (+2.6e-05) |

**AD relative error vs exact, every level**

| Level | Unknowns | κ itself | α_EMC | E_EMC | ΔT | t_EMC ("stretch") | t_EMC ("top-only") | worst extra (E_Si, α_Si, t_Si) |
|---|---|---|---|---|---|---|---|---|
| 1 | 510 | +1.2e-10 | +1.2e-10 | −8.7e-11 | +1.2e-10 | +6.2e-10 | +6.2e-10 | 1.4e-10 |
| 2 | 1,818 | +7.6e-11 | +7.4e-11 | +2.5e-11 | +7.6e-11 | −2.3e-11 | −2.3e-11 | 1.9e-10 |
| 3 | 6,834 | −1.1e-09 | −1.2e-09 | −3.7e-10 | −1.1e-09 | +2.0e-10 | +2.0e-10 | 2.8e-09 |
| 4 | 26,466 | −4.9e-10 | −5.0e-10 | −1.7e-10 | −4.9e-10 | +8.1e-11 | +7.5e-11 | 1.2e-09 |
| 5 | 104,130 | −2.0e-08 | −2.0e-08 | −6.2e-09 | −2.0e-08 | +3.9e-09 | +3.9e-09 | 4.9e-08 |

**Worst FD relative error over the four parameters:** 1.9e-7, 4.3e-7, 5.6e-7, 1.9e-6, 8.9e-6
(h = 1e-3) and 3.4e-6, 5.4e-6, 3.6e-5, 8.0e-5, 2.3e-4 (h = 1e-5), levels 1 to 5.

How to read these:
- **AD inherits the forward round-off.** κ is linear in ΔT, and α_EMC enters only through f. For
  both, the AD error is essentially κ's own error at every level (both −2.0e-8 at level 5, −4.9e-10
  and −5.0e-10 at level 4). For E_EMC and t_EMC, which change K, it is of the same order
  (2.3e-11 to 6.2e-9).
- **ν checks the zeros.** AD gives |dκ/dν| ≤ 3.0e-13 against an exact 0, and the normalised values
  are ≤ 1.2e-10 in magnitude.
- **FD has the usual trade-off.** At h = 1e-3 it is truncation-limited for parameters that change K.
  At h = 1e-5 it is round-off-limited: κ's ~1e-9 to 1e-8 round-off is divided by 2h, and gets worse
  as the mesh grows. A step sweep from 1e-2 to 1e-7 at levels 2 and 3 (`results/02-fd-step-sweep.log`)
  shows the classic V-shape:
  - **E_EMC and t_EMC:** 1.2e-5 to 2.1e-5 at h = 1e-2, best around 1e-3 to 1e-4 (1.3e-7 to 3.0e-6),
    and 2.2e-3 to 3.7e-3 at h = 1e-7.
  - **α_EMC and ΔT:** they leave K and its factorisation unchanged, so the round-off largely
    cancels. FD stays at 2e-12 to 4e-8 for h = 1e-2 to 1e-6, close to κ's own floor, and reaches
    2.6e-7 to 1.4e-6 only at h = 1e-7.
- **The warp-only path agrees.** At level 1, CG forward + CG adjoint gives all non-ν gradients to
  ≤ 6.2e-10 of exact (`results/02-main.log`, last block).

## 4. Cost (CPU, warm, single runs; `results/02-summary.txt`)

AD = one forward run (mesh, assembly, factorisation, solve) + one adjoint solve + one backward pass
over the residual kernel. FD = 2 forward runs per parameter and per step size.

| Level | Unknowns | Forward only (s) | AD total (s) | of which: factorisation / adjoint solve / backward kernels (s) | AD over forward | FD, 4 parameters, one step size (s) | FD, all 9 (s) | FD(4) / AD |
|---|---|---|---|---|---|---|---|---|
| 1 | 510 | 0.0024 | 0.0035 | 0.0004 / 0.00004 / 0.0007 | +44 % | 0.022 | 0.062 | 6.5 |
| 2 | 1,818 | 0.0080 | 0.0260 | 0.0035 / 0.0001 / 0.0134 | +225 % | 0.108 | 0.238 | 4.2 |
| 3 | 6,834 | 0.0540 | 0.0628 | 0.0086 / 0.0004 / 0.0209 | +16 % | 0.353 | 0.686 | 5.6 |
| 4 | 26,466 | 0.2752 | 0.3121 | 0.1023 / 0.0036 / 0.0742 | +13 % | 1.421 | 3.536 | 4.6 |
| 5 | 104,130 | 2.6119 | **3.2796** | 2.2217 / 0.0542 / 0.3881 | +26 % | **10.345** | **33.416** | **3.2** |

FD columns are the mean of the two step sizes; doing both, as here, doubles them. The re-run ran up to three jobs at a time, so these CPU times carry that load.

- **With a direct solver the adjoint solve is almost free.** It reuses the forward LU factors
  (0.054 s against 2.2 s of factorisation at level 5). The extra cost is the backward pass over the
  residual integrate, about 0.75× an assembly (0.39 s against 0.51 s at level 5).
- **AD's cost does not depend on the number of parameters.** The same 3.28 s yields all 7 `prm`
  gradients and dκ/dX for all 13,233 vertices (26,466 coordinates). FD's cost grows linearly with the parameter
  count: 33.4 s for 9 parameters at one step size.
- **With an iterative solver there are no factors to reuse.** The adjoint then costs a full solve.
  Warp CG at level 1, warm (`scripts/time_cg_adjoint.py`, `results/02-cg-adjoint-timing.log`, 3 runs):
  forward 2.651 to 2.744 s, adjoint 2.558 to 2.701 s, 700 iterations each. AD there is ≈ 2 solves for
  any number of parameters, still against 2 per parameter for FD. In the main run the CG adjoint took
  2.64 s, in line with the warm runs.
- **JIT compile.** With an empty kernel cache, the warm-up, which compiles the forward and adjoint
  kernels, took 3.73 s (`results/02-cold-compile.log`); that run compiled 16 modules in all, 01's two
  integrands among them. With a warm cache the warm-up takes 0.07 s.

## 5. Sensitivity ranking

Normalised sensitivity S = (θ/κ)·dκ/dθ, the % change of κ per 1 % change of θ. The values are the
same at every level to the digits shown.

| Rank | Parameter | S |
|---|---|---|
| 1 | α_EMC | +1.3514 |
| 2 | ΔT | +1.0000 |
| 3 | t_EMC | +0.5887 |
| 4 | E_EMC | +0.5425 |
| *extra* | t_Si | −1.5887 |
| *extra* | E_Si | −0.5425 |
| *extra* | α_Si | −0.3514 |
| *extra* | ν_Si, ν_EMC | 0 (≤ 1e-10) |

**For a packaging engineer:** a 1 % change in the mould compound's CTE moves warpage more (1.35 %)
than a 1 % change in the temperature swing itself (1.00 %). EMC thickness (0.59 %) and EMC modulus
(0.54 %) follow. Among the EMC choices, CTE matching to silicon is the strongest lever, and the extra
gradients show that die thickness (−1.59 %) is stronger still. These are local slopes at this
baseline of a two-layer, plane-stress, linear-elastic strip, not a design rule.

The AD values satisfy the formula's homogeneity (Euler) identities at level 5:
- S_α,Si + S_α,EMC = 1.000000000 (κ ∝ α_Si − α_EMC);
- S_E,Si + S_E,EMC = +2.0e-8 (κ depends only on the modulus ratio, so the sum is 0);
- S_t,Si + S_t,EMC = −0.99999994 (κ ∝ 1/thickness at a fixed ratio, so the sum is −1);
- S_ΔT = 1.000000000.

S_α,EMC = α_EMC/(α_EMC − α_Si) = 10/7.4 = 1.351 explains rank 1: a CTE change acts on the mismatch,
which is smaller than the CTE.

## 6. One use: Newton on t_EMC to halve κ

κ = 0 cannot be reached through t_EMC. For every t_EMC > 0, κ keeps the sign of (α_Si − α_EMC)·ΔT,
because the formula's denominator is positive. So the target was κ = κ₀/2 = +3.5686721040e-04 1/mm,
at level 3. Each step is one forward + adjoint run, t ← t − (κ(t) − κ₀/2)/(dκ/dt), with dκ/dt from
the tape (`results/02-main.log`, last block):

| Step | t_EMC (mm) | κ (1/mm) | (κ − target)/target | dκ/dt_EMC from AD |
|---|---|---|---|---|
| 0 | 0.300000000000 | +7.1373441999e-04 | +1.00 | +1.400538e-03 |
| 1 | 0.045192774343 | +1.2658802214e-04 | −0.645 | +2.843449e-03 |
| 2 | 0.126178631859 | +3.5272648346e-04 | −1.16e-02 | +2.666960e-03 |
| 3 | 0.127731233828 | +3.5686144565e-04 | −1.62e-05 | +2.659512e-03 |
| 4 | **0.127733401425** | +3.5686721000e-04 | **−1.1e-09** | +2.659501e-03 |

- **The first step overshoots.** κ(t_EMC) is concave here, so the single gradient step lands at
  0.045 mm, where κ is 0.18 κ₀.
- **Convergence is quadratic after that.** Step 4 reaches the FEM round-off floor; a fifth step only
  moves within it (+1.5e-9).
- **The forward solve confirms it, and it matches the exact root.** Step 4 is itself a forward solve
  at the new t_EMC. Its t_EMC differs from the formula's root (sympy `nsolve`, 0.127733401425 mm) by
  4e-13 mm.
- **Reading.** Halving this strip's curvature needs EMC 0.128 mm instead of 0.300 mm, all else fixed.
  A second root must exist above the thickness of maximum κ, since κ is still rising at 0.3 mm and
  the formula goes to 0 as t_EMC grows. It was not solved for, and this start does not approach it.

## 7. Warp: what was easy, what was awkward

Easy:
- **Parameters on the tape in one line each.** A float64 `wp.array` with `requires_grad`, passed
  through `values`, gets its gradient from `fem.integrate`'s adjoint. 01's `wp.func`s needed no
  change.
- **Shape derivatives come free.** The `Quadmesh2D` positions array with `requires_grad` gives
  dκ/dX for every vertex from the same backward pass. Any thickness or geometry parameter is then a
  dot product with a velocity field, and two different fields for t_EMC agreed to ≤ 4e-11.
- **fp64 adjoints worked first time,** with no extra literal fixes beyond 01's.
- **`tape.record_func` takes any Python callback.** Putting scipy's SuperLU, with factor reuse via
  `trans="T"`, into the backward pass took about 10 lines.

Awkward:
- **The linear solve is not differentiable by the tape.** You must know the adjoint identity, write
  the callback, zero λ on the constrained dofs yourself, and rely on a subtle point: the residual is
  recorded at u = 0, but its adjoint reads u after the solve (the example's comment says so; nothing
  enforces it).
- **Branches give silent zero derivatives.** The layer switch (`wp.where` on y) contributes no
  gradient. That is right only because the interface is a mesh line. With an interface that cuts
  cells, moving it would give a wrong t_Si gradient without any warning.
- **Unused derivatives are noise, not zeros.** dκ/dν came back as 3e-13 to 3e-16 rather than 0, and
  dκ/dX_x is up to 1e-4. A sensitivity screen needs a threshold.
- **CPU CG for the adjoint is as slow as for the forward** (2.6 s at 510 unknowns, 700 iterations).
  On CPU, use a direct solver and reuse its factors.
- **Correction to 01 §7.** In warp 1.19, `wp.config.quiet = True` has no effect: the init and
  module-load lines still print (`scripts/check_log_quiet.py`, `results/02-check-log-quiet.log`:
  7 stdout lines with or without it). `wp.config.log_level = wp.LOG_WARNING` silences them, and the
  02 script uses it.

## 8. Limits

- **Linear and smooth problem.** κ(θ) is smooth and u is linear in f. The adjoint is then exact, and
  so is the comparison. Contact, friction, plasticity, delamination or other history- and
  switch-dependent behaviour make the response non-smooth. There, tape gradients are unreliable or
  zero across switches and need regularisation or special treatment. None of that was tested.
- **Derivatives of the discrete model.** AD gives the derivative of the FEM κ, including its
  discretisation error. It equals the formula's derivative here only because Q2 reproduces this
  far-field solution exactly (01). In general AD and the exact derivative differ by the derivative of
  the discretisation error.
- **Shape derivatives without remeshing.** They are valid for smooth mesh motion with a fixed
  topology and no element inversion. Large thickness changes in an optimisation loop would need
  remeshing (the example's quality term exists for that reason). The Newton loop here rebuilt the mesh
  at each iterate.
- **The 01 model limits all still apply:** 2-D plane stress, two layers, uniform ΔT,
  temperature-independent linear elastic materials, perfect bond, small deflection.
- **CPU only, single-run timings.** GPU behaviour, including whether warp CG becomes competitive
  there, was not tested (no CUDA on this Mac).

## Files

- `scripts/bilayer_gradients.py`: the differentiable forward model, tape + adjoint, exact sympy
  derivatives, FD, warp-only CG cross-check (`--cg-level1`) and Newton (`--newton-level`). Run here as
  `--levels 1,2,3,4,5 --cg-level1 --newton-level 3 --out results/02-main.json`.
- `scripts/summarize_02.py`: the tables above, from `results/02-main.json` (`results/02-summary.txt`).
- `scripts/time_cg_adjoint.py`: warm CG forward/adjoint timing (`results/02-cg-adjoint-timing.log`).
- `scripts/check_log_quiet.py`: the logging-flag check (`results/02-check-log-quiet.log`).
- `results/02-main.{log,json}`: main run.
- `results/02-fd-step-sweep.log`: the FD step sweep, levels 2 and 3, steps 1e-2 to 1e-7.
- `results/02-cold-compile.log`: the empty-kernel-cache warm-up timing.
