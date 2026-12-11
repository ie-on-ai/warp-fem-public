# 01: Bi-material strip under thermal mismatch in warp.fem vs Timoshenko

Re-run 2026-12-11. Apple M5 Max, CPU only, warp-lang 1.19.0, Python 3.12, scipy 1.18.1 (added to
this venv for the reference direct solve). All data is synthetic, with illustrative material values;
**no company data**.

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result:** the warp.fem plane-stress model reproduces Timoshenko's curvature to a relative error of
**7.6e-11 at best and 2.0e-8 at worst** across five mesh levels from 510 to 104,130 unknowns. With
quadratic elements and the interface on a mesh line there is no discretisation error left to converge
away. What remains is fp64 round-off, which grows slowly with mesh size. Real convergence shows up in
two control studies: bilinear elements (second order, −41 % to −0.068 %) and quadratic elements whose
cells the interface cuts (about first order, still −2.1 % at 107k unknowns). The peak deflection is
**0.0446 × the total thickness**, so the small-deflection assumption holds.

Primary source: Timoshenko, "Analysis of Bi-Metal Thermostats"
[1].

## 1. Setup

| Item | Value | Source |
|---|---|---|
| Bottom layer "Si" | t = 0.5 mm, E = 130,000 MPa, ν = 0.28, α = 2.6e-6 /K | `physicsnemo/stage1/check_timoshenko.py:13` (separate repository, not included) |
| Top layer "EMC" | t = 0.3 mm, E = 20,000 MPa, ν = 0.30, α = 10e-6 /K | same line |
| ΔT | −100 K, uniform | same line |
| Strip length L | 20 mm, so L/h = 25 with h = 0.8 mm | plate edge `lx` in `physicsnemo/stage1/fem.py:38` |
| Closed form | the expression of `fem.py:31-35`, evaluated with each 2-D model's effective E and α | Timoshenko [1] |
| Curvature fit window | middle 50 %, the same margin of 0.25 as `fem.py:89` | |

`check_timoshenko.py:3-4` labels these values "illustrative textbook-order numbers … NOT company data".

**Model: plane stress, the main case.** Timoshenko's derivation treats a narrow beam carrying only
the axial stress σ_xx. Plane stress (σ_zz = 0) is that beam: each layer keeps its own E and α. Far
from the ends, the exact 2-D plane-stress solution has σ_xx linear through each layer and
σ_yy = σ_xy = 0. That is the beam solution itself, so for this 2-D model the formula is the exact
far-field answer, not an approximation. The other models get the same formula with effective
properties:

| Model | Effective E, α in the formula | κ Timoshenko (1/mm) |
|---|---|---|
| plane stress (narrow strip), **main case** | E, α | +7.137344e-04 |
| plane strain (wide strip, ε_zz = 0), checked in §3 | E/(1−ν²), (1+ν)α | +9.392842e-04 |
| biaxial plate (what the earlier 3-D check used, `fem.py:32`) | E/(1−ν), α | +7.246544e-04 |

The biaxial value matches the earlier report's closed form, +7.24654e-04
(`physicsnemo/results/02-stage1-synthetic.md:17`, in the separate physicsnemo repository, not included). So the formula code and the inputs are the same
as in the earlier check.

**Mesh and elements.**
- Tensor-product `fem.Quadmesh2D` with fp64 positions and k equal rows in each layer. The rows are
  0.5/k mm high in Si and 0.3/k mm in EMC, so the interface always lies on a mesh line.
- One shared mesh and one displacement field, so the bond is perfect.
- Equal columns along the length.
- Elements: `fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2d)`, the default (Lagrange) basis,
  i.e. 9-node quadratic quads (Q2). The count of 510 unknowns for 1 + 1 rows × 25 columns confirms
  the full tensor-product node set.
- The integrands pick the layer's (E, ν, α) from the quadrature point's y coordinate.
- Everything is fp64. The quadrature is warp.fem's default (its order was not inspected).

**Load.** RHS = ∫ σ_th : ε(v), with σ_th = c·α·ΔT·I. The factor c is E/(1−ν) in plane stress and
E/(1−2ν) in plane strain.

**Supports.** Only rigid-body motion is removed, with 3 constraints, so the problem is statically
determinate and expansion and bending stay free:
- the bottom-left corner node is pinned (u_x = u_y = 0);
- the bottom-right corner node is on a roller (u_y = 0).

**Solvers.** Each level is solved twice from the same warp.fem assembly:
- **Direct (the reference):** warp's BSR matrix converted to CSR, constrained rows and columns
  removed, then scipy `spsolve` (SuperLU).
- **Warp only:** `fem.project_linear_system` with a projector built by hand, then the examples'
  `bsr_cg` with a Jacobi preconditioner, tol 1e-12. It was run on levels 1 to 3 only (see §5).

## 2. Method: curvature

Fit w(x) = a + b·x + c·x² by least squares to the vertical displacement of the bottom-surface nodes
in the middle 50 % of the length (x = 5 to 15 mm). Then κ = d²w/dx² = 2c. Positive means the ends
curl up (+y), the convention of `fem.py:28`. The rigid-body rotation and translation only change a
and b.

Three checks on the fit:
- The same fit on the top-surface nodes, which must agree in the far field.
- A middle-80 % fit, to show how far the end disturbance reaches.
- The fit's RMS residual.

## 3. Mesh study (plane stress, Q2, refined through the thickness and along the length together)

Script `scripts/bilayer_timoshenko.py --levels 1,2,4,8,16 --cg-max-k 4`; raw results in
`results/01-main-ps-q2.{json,log}`. "Wall, direct path" covers mesh + space + assembly + direct solve
+ fit, warm (after the warm-up solve), single run.

| Level | Rows (Si + EMC) × columns | Cells | Unknowns | κ FEM, bottom (1/mm) | Rel. error, bottom | Rel. error, top | Assembly (s) | Direct solve (s) | Wall, direct path (s) | Warp CG: iterations / time (s) / rel. error |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 + 1 × 25 | 50 | 510 | +7.137344e-04 | +1.2e-10 | +3.0e-10 | 0.001 | 0.001 | 0.003 | 600 / 0.76 / +1.2e-10 |
| 2 | 2 + 2 × 50 | 200 | 1,818 | +7.137344e-04 | +7.6e-11 | +7.5e-11 | 0.003 | 0.002 | 0.005 | 1300 / 6.90 / +4.2e-11 |
| 3 | 4 + 4 × 100 | 800 | 6,834 | +7.137344e-04 | −1.1e-09 | −1.1e-09 | 0.008 | 0.008 | 0.018 | 2800 / 48.71 / −8.4e-10 |
| 4 | 8 + 8 × 200 | 3,200 | 26,466 | +7.137344e-04 | −4.9e-10 | −5.0e-10 | 0.038 | 0.063 | 0.103 | not run |
| 5 | 16 + 16 × 400 | 12,800 | 104,130 | +7.137344e-04 | −2.0e-08 | −2.0e-08 | 0.152 | 0.931 | 1.087 | not run |

Timoshenko, plane stress: κ = +7.137344e-04 1/mm.

Supporting numbers, all from the same runs:
- The middle-80 % fit gives the same κ to 7 digits at every level.
- The fit RMS is 8e-15 to 3e-12 mm.
- The direct solve's relative residual is 1e-13 to 1e-11.
- K is symmetric to ≤ 2.4e-16.
- Warp CG's displacements match the direct solve to 5e-12 to 2.5e-10 (max nodal difference / max
  displacement).

**Why the error does not fall with refinement.** With the interface on a mesh line, the exact
far-field displacement is quadratic within each layer:
- u_x = κxy + ε₀x;
- u_y = −κx²/2 + g(y), where g is quadratic in each layer.

That field lies inside the Q2 space, so even level 1 is exact up to round-off, and the error grows
slightly with the number of unknowns as the system gets worse conditioned. Two checks support this:
- Iterative refinement of the direct solve does not change the error (`scripts/check_roundoff.py`,
  `results/01-check-roundoff.log`: −2.01e-8 becomes −1.91e-8 at level 5).
- The estimated condition number of the constrained matrix is 4.6e9 at level 5.

This exactness is specific to this test. It is not a general property of warp.fem.

**Studies that do converge** (raw results in `results/01-*.json`; tables printed by
`scripts/summarize_01.py`, copy in `results/01-summary.txt`):

| Study | Meshes | Relative error of κ |
|---|---|---|
| Plane strain, Q2 (vs. the formula with E/(1−ν²) and (1+ν)α) | levels 1 to 5 as above | +2.1e-10, +4.0e-10, −1.3e-09, −9.3e-09, −1.7e-08 |
| Q1 (bilinear), plane stress | levels 1 to 5, plus 32 + 32 × 800 (104,130 unknowns) | −41.2 %, −14.9 %, −4.20 %, −1.08 %, −0.273 %, −0.0684 %; successive ratios 2.76, 3.55, 3.87, 3.97, 3.99, i.e. second order |
| Q1, rows refined only (50 columns) | 1 + 1 … 8 + 8 rows | −17.7 %, −14.9 %, −14.2 %, −14.0 %: stuck. Refining through the thickness does not cure locking. |
| Q1, columns refined only (1 + 1 rows) | 5 … 100 columns | −99.2 %, −80.4 %, −41.2 %, −17.7 %, −8.5 %. The cell length controls the locking. |
| Q2, columns refined only (1 + 1 rows) | 5, 10, 25, 50, 100 columns | −5.8e-4, −4.4e-7, then round-off (≤ 2e-10) |
| Q2, rows refined only (50 columns) | 1 + 1 … 8 + 8 rows | round-off at every level (≤ 5.2e-9) |
| **Q2, uniform rows, so the interface cuts cells** | 3 rows × 25 … 33 rows × 400 (714 to 107,334 unknowns) | +38.9 %, −18.8 %, −7.5 %, −4.1 %, −2.1 %; last ratios 1.86, 1.92, about first order |

How to read the Q2 rows:
- **Long cells (5 columns, 4 mm per cell).** The end disturbance spreads over a whole cell into the
  fit window. The fit RMS rises to 5e-9 mm, and the middle-80 % fit gives −1.4e-3.
- **Interface inside cells.** This costs the most. A uniform `Grid2D` puts the 0.5/0.3 mm interface
  on a mesh line only when the row count is a multiple of 8. Otherwise the quadratic elements lose
  their accuracy: still 2 % off at 107k unknowns.

## 4. Peak deflection over thickness, and a thin case

| Case | h (mm) | L/h | Rows × columns | κ FEM vs. formula | Peak w (mm) | **w/h** | End slope κL/2 |
|---|---|---|---|---|---|---|---|
| Base (§3, level 5) | 0.8 | 25 | 16 + 16 × 400 | −2.0e-08 | 0.035642 | **0.0446** | 7.14e-3 rad (0.41°) |
| Thin (both thicknesses × 0.1: 0.05 + 0.03 mm) | 0.08 | 250 | 4 + 4 × 1000 | +2.7e-06 | 0.356864 | **4.46** | 7.14e-2 rad (4.09°) |

The thin case also ran at 1 + 1 × 250 and 2 + 2 × 500. Its errors were +1.1e-6, +3.2e-6 and +2.7e-6,
with no trend. `check_roundoff.py` attributes them to fp64 round-off: iterative refinement leaves
them at 0.9 to 3.3e-6, and the estimated condition number is 2.0e11 to 7.3e11, against 4.6e9 for the
base case. In the formula, κ scales as 1/h, so w/h scales as 1/h².

- **Base case:** w/h = 0.045 and the end slope is 0.4°, so the small-deflection (linear) assumption
  holds comfortably.
- **Thin case:** w/h = 4.5. For a free 2-D strip, though, the relevant measure is the rotation, and
  it is only 4°. A circular arc with the FEM curvature has a sag 4.2e-4 (relative) smaller than the
  linear parabola. That is a geometric post-calculation from the FEM κ in `scripts/summarize_01.py`,
  not a nonlinear solve.
  - *Assumption (beam theory, not tested here):* a free strip under a uniform thermal moment has no
    membrane coupling. A geometrically nonlinear solve would give the same curvature, and the linear
    solver would miss only that end-rotation geometry (the arc versus the parabola, and the in-plane
    pull-in of the ends).
  - *Assumption (plate theory, not tested here):* w/h ≳ 1 is the warning sign for **plates**. A plate
    cannot take a doubly curved shape without stretching its mid-plane, so once w approaches h the
    membrane forces stiffen it. A linear plate solve then over-predicts the warpage and misses the
    bifurcation to a cylindrical shape (see e.g. Finot & Suresh [2]; the
    reference was checked against Crossref on 2026-11-30, its content not re-read here). A 2-D strip model cannot show this at all.
  - *For follow-up, not checked:* the earlier 3-D synthetic dataset reached a peak-to-valley warpage
    of 292.4 µm with layer stacks of 0.3 to 0.9 mm (`02-stage1-synthetic.md:33-36`). Its largest
    samples may sit in that range.

No nonlinear solve was run.

## 5. Timings (CPU, single runs, not benchmarks)

- **JIT compile, cold** (empty kernel cache, via the script's `--kernel-cache` option): the warm-up
  solve took **5.60 s**, CG kernels included; the log shows 27 modules compiled over the whole run.
- **Warm-up, warm cache:** 0.04 to 0.13 s for the Q2 path without CG, and 0.04 to 0.05 s for the Q1
  runs, whose kernels were already cached in the re-run.
- **Direct path per level:** 0.003 s (510 unknowns) to 1.09 s (104,130 unknowns). At the finest
  level, assembly took 0.15 s and SuperLU 0.93 s.
- **Main-study process:** 63.3 s in total, about 56 s of it warp CG.
- **Warp CG on CPU is the bottleneck.** It took 600, 1300 and 2800 iterations (roughly doubling per
  refinement) and 0.76, 6.90 and 48.71 s. At 6,834 unknowns that is about 6,100 times the direct
  solve.
  - `scripts/profile_cg.py` (`results/01-profile-cg.log`, 3,417 nodes): one CG iteration costs
    17.4 to 18.8 ms, one warp sparse matvec 0.15 ms, and one scipy matvec 0.074 ms.
  - Of 3.90 s for 200 iterations, 3.78 s went to the CG's dot-product reductions
    (`warp/_src/optim/linear.py:1082 compute`) and 0.05 s to the matvecs.
  - The `check_every` setting made little difference (17.4 to 18.8 ms per iteration). Running CG on levels 4 and 5 would have taken several
    minutes to an hour (an estimate from the trend, not run), so CG was capped at level 3.

## 6. Comparison with the earlier 0.02 % check

| | Earlier: scikit-fem 3-D plate | This run: warp.fem 2-D strip |
|---|---|---|
| Model | 20 × 20 mm plate, 27-node hexahedra, 16 × 16 × 2 per layer | 20 mm strip, 9-node quads, plane stress |
| Formula moduli | biaxial E/(1−ν) | E (plane stress); E/(1−ν²), (1+ν)α (plane strain) |
| κ formula | +7.24654e-04 | +7.137344e-04 (plane stress), 1.5 % below the biaxial value |
| κ FEM | +7.24505e-04 | +7.137344e-04 |
| Relative error | 0.02 % (2e-4) | 7.6e-11 to 2.0e-8 (plane stress), 2.1e-10 to 1.7e-8 (plane strain) |

The input values, the formula code and the fit window are the same, and `timoshenko_curvature(...,
"biaxial")` here reproduces the earlier closed form exactly. The error levels are not like for like,
though. The 2-D far-field solution is exactly representable by Q2, so only round-off remains. A
finite square plate has 3-D edge and corner regions, and the earlier run had a coarse in-plane mesh.
*Assumption:* those explain the earlier 0.02 %; this trial did not investigate it. Both solvers pass
the 2 % criterion of the earlier plan by a wide margin.

## 7. warp.fem: what worked, what was awkward

Worked:
- **Per-layer material in a few lines.** The integrands test the quadrature point's y (`wp.where`),
  so stiffness and thermal load are one integrand each. Plane stress and plane strain share the code
  through an integer flag.
- **fp64 end to end.** The mesh, field and material vectors are all fp64.
- **Assembly is fast:** 0.15 s for 104k unknowns on the CPU, warm.
- **Arbitrary meshes.** `Quadmesh2D` takes arbitrary vertex coordinates, which put the interface on a
  mesh line, the decisive accuracy factor.
- **Its own projection + CG solve is correct.** It agrees with SuperLU to 2.5e-10.

Awkward:
- **No point constraints.** The examples only project boundary sides. A pin and a roller needed a
  node lookup through `space.node_positions()` and a projector built by hand with
  `warp.sparse.bsr_from_triplets`.
- **fp64 is strict about types** (`scripts/check_fp64_literals.py`, `results/01-check-fp64-literals.log`):
  - `2.0 * x` with a float64 `x` fails to compile ("Input types must be the same, got ['float32',
    'float64']").
  - `wp.identity(n=2, dtype=float) * x` fails too.
  - Every literal needs `wp.float64(...)`, so the float32 sketch had to be rewritten, not retyped.
- **No direct solver.** Getting a reference solution meant converting the BSR internals (`offsets`,
  `columns`, `values`, `nnz_sync()`) to scipy by hand.
- **CPU CG is slow** for an ill-conditioned bending problem, because of its dot-product kernels (§5).
  Use a direct solver on CPU. GPU behaviour was not tested (no CUDA on this Mac).
- **No values out of the examples.** Deflections had to be read from `node_positions()` and the
  solution array.
- **Compile log noise.** Every kernel prints a "Module … load" line unless `wp.config.quiet = True`.

## 8. Limits

- **Linear, small strain and small rotation.** No geometric or material nonlinearity.
- **Linear elastic materials only.** Properties do not depend on temperature, and there is no
  viscoelastic compound, cure shrinkage or plasticity.
- **Perfect bond.** No interface compliance, delamination or adhesive layer.
- **2-D.** Plane stress is a narrow strip and plane strain a wide one. Neither captures the biaxial
  or anticlastic plate behaviour, the 3-D free-edge stresses, or the plate bifurcation discussed in
  §4.
- **Uniform ΔT and two layers.** The curvature comes from a far-field fit and says nothing about the
  stress singularity where the interface meets the free end.
- **fp32 not tested.** *Assumption:* condition numbers of 5e9 to 7e11 suggest fp32 (ε ≈ 6e-8) would
  not be adequate here.
- **Timings are single runs on the CPU.**

## Files

- `scripts/bilayer_timoshenko.py`: model, solve, fit, mesh study (CLI flags: `--levels`, `--nx`,
  `--degree`, `--model`, `--uniform`, `--thin`, `--cg-max-k`, `--kernel-cache`, `--out`).
- `scripts/summarize_01.py`: the tables above, from the JSON files (`results/01-summary.txt`).
- `scripts/check_roundoff.py`, `scripts/profile_cg.py`, `scripts/check_fp64_literals.py`: the side
  checks in §3 to §7.
- `results/01-*.json` and `results/01-*.log`: raw output of every run quoted here.
- `scripts/sketch_thermal_rhs.py` is unchanged. The new script uses fp64 and splits the plane-stress
  and plane-strain constitutive laws.

## References

[1] S. Timoshenko, "Analysis of Bi-Metal Thermostats," *J. Opt. Soc. Am.*, vol. 11, no. 3, p. 233, Sep. 1925, doi: 10.1364/JOSA.11.000233.

[2] M. Finot and S. Suresh, "Small and large deformation of thick and thin-film multi-layers: Effects of layer geometry, plasticity and compositional gradients," *J. Mech. Phys. Solids*, vol. 44, no. 5, pp. 683–721, May 1996, doi: 10.1016/0022-5096(96)84548-0.
