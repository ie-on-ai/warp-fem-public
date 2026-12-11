# warp.fem feasibility on Apple M5 Max (CPU only), re-run 2026-12-11

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

## Setup
- `uv venv --python 3.12` -> CPython 3.12.12; `uv pip install --python .venv/bin/python warp-lang==1.19.0 numpy` -> warp-lang 1.19.0, numpy 2.5.4. uv 0.13.4.
- Install time: not re-run in the re-run of 2026-12-11 (the environment install was not part of the re-run, so no install time is quoted). A cold download time was not measured; the wheel is a single prebuilt macOS arm64 package, so it should be seconds.
- Incident: the shell had `VIRTUAL_ENV` pointing at another project's virtual environment, so the first `uv pip install` (without `--python`) put warp-lang into that other venv. It was uninstalled right away (`uv pip uninstall warp-lang`, same venv, numpy untouched). Always pass `--python .venv/bin/python` or `unset VIRTUAL_ENV`.
- `wp.__version__` = 1.19.0. Device: cpu (no CUDA). Kernels are JIT-compiled with LLVM on first use and cached afterwards.

## Shipped examples (`warp/examples/fem/`)
- example_diffusion.py: 2D Poisson/diffusion, Dirichlet on vertical edges (closest to heat conduction).
- example_diffusion_3d.py: same in 3D with Neumann on horizontal sides.
- example_diffusion_mgpu.py: diffusion with domain decomposition over several devices (needs multiple GPUs).
- example_deformed_geometry.py: 2D diffusion on a curved, deformed mesh.
- example_convection_diffusion.py / _dg.py: transport-diffusion of a scalar, semi-Lagrangian or discontinuous Galerkin.
- example_burgers.py: inviscid Burgers equation, DG with slope limiter.
- example_shallow_water.py, example_taylor_green.py, example_kelvin_helmholtz.py: fluid flows (no header text; named after the problems).
- example_navier_stokes.py, example_stokes.py, example_stokes_transfer.py: incompressible / weakly compressible flow.
- example_apic_fluid.py, example_apic_fluid_multi_env.py: APIC particle fluid on NanoVDB grids.
- example_adaptive_grid.py: adaptive grid refinement near a collider.
- example_streamlines.py: 3D streamline tracing with `fem.lookup`.
- example_magnetostatics.py: 3D curl-curl magnetostatics, H(curl) space.
- example_darcy_ls_optimization.py: level-set shape optimization of Darcy flow.
- example_distortion_energy.py: Newton minimization of surface parameterization distortion.
- **example_mixed_elasticity.py**: nonlinear (Neo-Hookean) static elasticity, mixed displacement-stress, 2D.
- **example_nonconforming_contact.py**: two linear-elastic bodies (plane stress, Voigt matrix E) coupled across a contact line.
- **example_cantilever_topology_optimization.py**: 3D linear elasticity cantilever, SIMP topology optimization (needs `nlopt`, not installed).
- **example_elastic_shape_optimization.py**: 2D elastic bridge shape optimization with autodiff.
- Closest to linear elasticity: nonconforming_contact (plain Hooke + Voigt E, easiest to read), cantilever (3D, per-cell material density). Closest to heat diffusion: example_diffusion(.py/_3d). No shipped example couples temperature and strain; none has thermal strain.

## Runs (CPU, headless; all via `.venv/bin/python <path>`)
| Example | Arguments | Mesh | Wall time | Output |
|---|---|---|---|---|
| example_diffusion.py | `--headless --device cpu --resolution 50 --degree 2` | Grid2D 50x50 = 2500 quad cells, P2 | 2.1 s first run, 2.0 s second run (kernels already cached in the re-run) | CG converged in 70 iterations, residual 6.4e-3 (tol 2.1e-2). No field values printed. |
| example_mixed_elasticity.py | `--headless --device cpu --resolution 25 --degree 2 --quiet` | Grid2D 25x25 = 625 cells, S2 displacement + stress | 31.6 s first run, 32.3 s second run (kernels already cached in the re-run) | "Area gain: 1.00636 (Poisson ratio 0.99)". Slow: Newton loop with many CG solves. |
| example_nonconforming_contact.py | `--headless --device cpu --resolution 32 --num-steps 2` | two Grid2D 32x32 (2048 cells total), S2 | 54.2 s for 2 steps (~27 s/step; kernels cached) | prints only step numbers. The default 50-step run: not re-run in the re-run of 2026-12-11 (the original run was killed with no result). 5 steps completed in 181.7 s. |
| example_cantilever_topology_optimization.py | not run | | | needs `nlopt` (ModuleNotFoundError); skipped, optimization is not our problem anyway |
Logs in `results/run-*.log`. The examples print solver convergence but no deflection/stress values; results are only in the viewer (`Plot`, `--headless` suppresses it).
Timings are single runs, not benchmarks; CPU solves are unoptimized CG, so the contact example is slow mainly because of its staggered iteration, not the mesh.

## Thermal-strain plan (bi-material strip)
Reading the contact example: elasticity is `stress_form` = `ddot(tau, E : D(u))`, with `E` a Voigt `mat33` passed through `values=` (uniform per `fem.integrate` call; one call per body). Displacement space `fem.make_polynomial_space(geo, degree, dtype=wp.vec2)`; clamping through `fem.project_linear_system` with a boundary-projector integrand; solved with `fem_example_utils.bsr_cg`.
Plan:
1. Single mesh `fem.Grid2D(res, bounds_lo, bounds_hi)` over the whole strip (or `Trimesh2D`), one displacement space. Layers are defined by position: inside the integrand `fem.position(domain, s)[1] < y_int` selects `(E, nu, alpha)`. That is a few lines of `wp.func`. (Alternative: two `fem.Subdomain` / cell masks, assembled separately and summed, or a per-cell array; the position test is simplest when the interface lies on a cell boundary, which a grid aligned to the interface guarantees.)
2. Stiffness integrand: `ddot(C(E,nu) : D(u), D(v))`, per-layer material from step 1.
3. Thermal load (new term): RHS `f = integral of (C : eps_th) : D(v)`, `eps_th = alpha*dT*I`, using the same layer lookup. One extra integrand with a scalar `dT` value. For plane stress, in-plane eps_th = alpha*dT*I; for plane strain use (1+nu)*alpha*dT.
4. Boundary conditions: free bending strip needs only rigid-body fixing (pin one point and one more DOF), or clamp one end as a cantilever. Projector integrand as in the examples; a point constraint needs a small custom projector (the examples only do boundary-side projection).
5. Post-process: tip/centre deflection from `u_field` evaluated at points (`fem.lookup` or nodal values) and compare to Timoshenko [1]: curvature 1/rho = 6 (alpha2-alpha1) dT (1+m)^2 / [h (3(1+m)^2 + (1+mn)(m^2 + 1/(mn)))], m = t1/t2, n = E1/E2. Both layers need the same width and plane-stress/beam assumption, plus a mesh fine enough through thickness (>= 4-8 cells per layer at degree 2).
Difficulty: **small to moderate**, a modest change. `scripts/sketch_thermal_rhs.py` (about 25 lines) already compiles and assembles the two-layer stiffness `K` (2754 DOFs for 40x8 P2 cells) and the thermal load `f` (norm 0.519 for the test parameters) on CPU in about 0.3 s (re-run, kernels already cached). Not yet done: boundary conditions, the solve and the deflection extraction (the sketch was deliberately not taken further). Risks: (a) Warp's rank-2 tensor helpers (`wp.ddot`, `fem.D`) worked, but plane stress vs. plane strain needs to be chosen explicitly; (b) no shipped example prints displacement values, so we must extract deflection ourselves; (c) precision: default float32, examples offer `--fp64` / `scalar_type=wp.float64` which should be used for comparison with a formula at the percent level.

## What needs CUDA
- Not needed for any step above; CPU works for diffusion, elasticity and our sketch.
- GPU-only or GPU-preferred: example_diffusion_mgpu.py (multi GPU), the APIC fluid and kelvin_helmholtz / shallow_water / taylor_green / navier_stokes examples (heavy on speed, they ran CPU-capable but are not tested here), and anything relying on CUDA graphs/tiles (`warp.fem` tiled assembly options). Not tested on CPU: apic, kelvin_helmholtz, shallow_water, taylor_green, magnetostatics, streamlines. For a 2D strip of a few thousand DOFs, CPU is sufficient.

## References

[1] S. Timoshenko, "Analysis of Bi-Metal Thermostats," *J. Opt. Soc. Am.*, vol. 11, no. 3, p. 233, Sep. 1925, doi: 10.1364/JOSA.11.000233.
