# 08 protocol: geometrically nonlinear 3-D solid of the Chen et al. 2022 wafer, check of 07's plate

Written 2026-11-27, before any run of the nonlinear solid code (none exists yet), so before every comparison
run. Not changed after the first such run; its SHA-256 is in `results/08/protocol.sha256`. Public paper only:
C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, L. Cao, *Materials* 15(5):1683 (2022), doi:10.3390/ma15051683,
CC BY 4.0. No company data.

## Question

07 found that geometric nonlinearity lowers the free wafer's W after moulding and grinding by 20 % / 15 % (VE),
24 % / 18 % (EL), with a von Karman laminated plate that was checked against 05's 3-D solids in the linear limit
only. **Does a geometrically nonlinear 3-D solid of the same model P give the same W at steps 1-3?** If yes,
07's numbers and its section 7 stand. If not, the solid's values are the record and the decision on an
amendment to 07 is Kay's.

## What was known when this was written (nothing below is blind)

- 05 (`results/05-chen2022-fowlp.md`, linear solids, n = 16, W = max - min over the outer face of carrier 1,
  mm): EL 0.159977 / 1.759595 / 1.158724; VE 0.128437 / 1.492728 / 1.005786. Mesh variation of the linear solid
  n = 8 ... 24 is 4e-4 relative (EL step 2: 1.759091 / 1.759287 / 1.759595 / 1.760063).
- 07 (`results/07-chen-nonlinear.md`, `results/07/summary.json`, free wafer, no gravity, plate mesh h = 7.5 mm),
  copied here as the plate values to be compared:

  | W (mm) | step 1 | step 2 | step 3 |
  |---|---|---|---|
  | plate, EL, free | 0.158654 | 1.337052 | 0.948244 |
  | plate, VE, free | 0.127951 | 1.192260 | 0.850708 |

  07's plate mesh scatter is 1.3e-3 relative at most (h = 15 ... 5 mm); its K2/K1 is 0.999 at steps 2 and 3.
  Its disc check: bifurcation at e_cr = 1.474 (plate), published 1.479 (Ritz, US 6,781,702 B2 eq. 48) and
  1.381 (Masters-Salamon / Freund, eq. 50, as quoted in that patent; the journal papers were not opened).
- Nothing of the nonlinear solid has been run. The code is written after this protocol is hashed.

## Model S (fixed): `scripts/chen_nls_*.py`, importing `scripts/chen_fowlp.py` (05, not edited)

- **Model P of 05, unchanged**: quarter wafer, O-grid of Q2 hexahedra (inner square 0.55 R, n elements along its
  side), element rows (carrier 1, films, mould 0-250 um, mould 250-500 um), sub-layer quadrature, package map
  (98 per quarter), iso-strain homogenisation, f_Cu = 0.30 (assumed in 05), materials of Tables 7 and 8,
  stress-free temperatures from the process (PI 120 C; dies, bump/underfill, EMC 125 C; SiO2, Cu and carrier
  25 C, assumed in 05), 05's `history_P` (10-min heatings, 3-h coolings, grinding at 25 C by removal), the
  symmetry conditions of 05. Nothing is tuned to the measurements or to 07.
- **Kinematics and law**: total Lagrangian from the flat reference at 25 C, F = I + grad u, Green-Lagrange
  strain E = (F^T F - I)/2. Second Piola-Kirchhoff stress S = C : (E - E_b - E_th) per constituent, with
  05's law functions applied to the strain tensor E (plane-stress in-plane law with the decoupled transverse
  terms in the film and mould rows, 3-D Hooke in the carrier), i.e. St Venant-Kirchhoff. E_th is 05's thermal
  strain (integrated CTE, EMC switch at Tg) used as a Green-Lagrange eigenstrain. Unborn and removed parts
  carry 1e-6 of their stiffness and no load (05's rule), here as S = 1e-6 C : E so that residual and tangent
  are consistent. No gravity, no supports (free wafer).
- **Staged birth**: a group born on the deformed shape takes the Green-Lagrange strain E_b = E(u_birth) at its
  material points as reference, S = C : (E - E_b - E_th). Error order of this rule: it is exact for any rigid
  rotation after birth and at the instant of birth (S = 0 there); against the exact strain relative to the
  birth configuration, F_b^-T (E - E_b) F_b^-1, the stress increment has a relative error of first order in
  the birth strain E_b (the stretch of the birth configuration) and, through the material axes, in the
  rotation of the birth configuration for the z-anisotropic constituents only (bump/underfill transverse
  moduli and the decoupled transverse terms), which carry little load. The largest |E_b| at each birth is
  reported.
- **Viscoelastic (VE)**: 05's recursive Prony / WLF update applied to the in-plane components of
  E - E_b - E_th and to S (same coefficients, constant Poisson ratio, transverse terms elastic at E0);
  120 steps per 3-h cooling, 6 per heating. **Elastic (EL)**: Table 7 moduli; temperature substeps <= 10 C,
  halved on failure of Newton.
- **Solution**: Newton with the consistent tangent (material part C acting on delta E = sym(F^T grad du), plus
  the geometric part S : grad du^T grad dv), assembled at every iteration; linear systems by SuperLU
  factorisation or CG preconditioned with a stale factorisation (05's pattern). Converged when the maximum
  increment is <= 1e-9 mm. These numerical controls (tolerance, substep size, refactorisation rule) may be
  changed for convergence only, with the change logged; the model, quantities and thresholds may not.
- **Symmetry**: the quarter with the symmetry planes u_x = 0 on x = 0 and u_y = 0 on y = 0 holds the bowl and
  the cos 2 theta cylinder mode (both even about x and y). Modes odd about an axis (for example cos theta,
  sin 2 theta and tilt-type modes) are **not represented**; 07's full-wafer plate with a 1-um imperfection
  found no bifurcation (K2/K1 = 0.999, no negative pivot).
- **Stability**: at every converged EL substep and every 5th VE step, and at every record, the number of
  negative pivots of the symmetric LDL^T of the tangent (SuperLU, symmetric permutation, 07's method); at
  every record the lowest three eigenvalues of K phi = lambda M phi over the active dofs (M the lumped L2 mass,
  unit density), reported relative to step 1. A negative pivot is reported and not hidden.
- **Strain size**: at every record the largest |E_ij| component and the largest principal Green-Lagrange
  strain over the active material points. St Venant-Kirchhoff is called **adequate** if the largest
  principal |E| is <= 0.02 at every record.

## Quantities (fixed)

- **W** exactly as 05/07 define it: max - min of the vertical displacement u_z over the nodes of the outer face
  of carrier 1 (z = 0, radius 150 mm, 25 C at the end of each step), signed + when w(edge) > w(centre)
  (the paper's crying face with carrier 1 on top). w/t = |W| / total thickness (0.794 / 1.294 / 1.044 mm).
- **Profiles at step 2**: w(x) on y = 0 and w along the diagonal x = y on the same face (u_z, centre fixed at
  0), compared with the plate's w along the same lines (from `results/07/runs/nl-{el,ve}-h7.5.npz`, q_step2,
  by the plate's own Hermite interpolation): maximum |w_plate - w_solid| over the line, in mm and as a share
  of W_solid.
- Also reported: principal curvature ratio K2/K1 of a quadratic fit of w over r <= 75 mm (as 07), peak
  residual, Newton iterations.

## Agreement rule, plate against solid (fixed, never changed after a comparison run)

- At each of steps 1, 2 and 3 the plate **agrees** with the solid if |W_plate / W_solid - 1| <= 1 %, with
  W_solid at the reporting mesh **n = 16** and W_plate the 07 value in the table above (same material
  model, EL with EL, VE with VE).
- The mesh error of W_solid at n = 16 is stated beside each ratio: EL from the three finest levels of the
  mesh study (observed order p and Richardson limit when the sequence is monotone, else the largest
  difference among them); VE as |W_16 - W_12| (and W_24 where run). A step whose decision would flip if
  W_solid moved by its mesh error is marked **not robust**; the decision itself stays on n = 16.
- **Verdict**: the plate **is confirmed** if the VE comparison agrees at all three steps (VE is the primary
  case, as in 07). It is **confirmed in full** if EL agrees at all three steps as well. Otherwise it is **not
  confirmed**, the solid's values are the record and Kay decides on an amendment to 07. Nothing is tuned.
- **Secondary, report only**: W_solid against the measured 0.160 / 0.887 / 0.620 mm under 05's +-25 % rule,
  and against the paper's own FE (EL 0.175 / 2.247, VE 0.172 / 1.473 / 1.022).

## Mesh and time (fixed)

- Reporting mesh **n = 16**. Mesh study, EL: n = 8, 12, 16, 24. VE: n = 12 and 16; **n = 24 only if** its
  estimated peak is <= 12 GB (the per-solve budget) and its estimated wall time ends before 05:00 on
  2026-11-28, otherwise it is reported as not run with the estimate.
- VE time steps: 120 per cooling (05's); one check with 240 per cooling at n = 12. EL substeps: <= 10 C; one
  check with <= 5 C at n = 8.
- Through-thickness check: mould rows doubled (two elements in each mould row, `nel_mould = 2`) at n = 12,
  EL; VE as well if the run plan has room, else reported as not run.

## Verification ladder (fixed; before the comparison is read)

1. **Tangent by central finite differences** on a small mesh (n = 4) in a random, large state:
   (R(u + h v) - R(u - h v)) / 2h against K v for h = 1e-4, 1e-5, 1e-6; passes if the
   best relative error is <= 1e-6. Tangent symmetry reported.
2. **Quadratic convergence of Newton** on one large step (the 125 C -> 25 C cooling of the elastic case in
   one step at n = 8): the residual norms of successive iterations are printed; passes if the error exponent
   (log r_{k+1} / log r_k) is >= 1.8 over the last iterations before the tolerance.
3. **Small-load limit**: all CTEs x 1e-3 (EL and VE, n = 8): W / 1e-3 of the nonlinear solid against 05's
   linear solid at the same mesh and CTEs, all steps; passes if the relative difference is <= 1e-3.
4. **Closed form**: 07's free Si disc (R = 150 mm, h = 0.775 mm, nu = 0.28) with a 5-um film of the same
   material and an equibiaxial eigenstrain e, built as 3-D solid rows; the bifurcation load e_bar =
   e * 3 R^2 h_f E_f / (2 h^3 E) is located by continuation and bisection on the first negative pivot of the
   quarter-disc tangent; reported against 1.479 (Ritz) and 1.381 (Masters-Salamon / Freund) as quoted
   by 07 (US 6,781,702 B2 eqs. 47-50), and against 07's plate 1.474. Passes if within 2 % of 07's plate value
   at the finest disc mesh (a failure is reported as a failed check).
5. **Mesh study, through-thickness check, substep and time-step checks** as above.
6. **w/t at every step.**
7. **Linear-limit check of the geometry**: before any warp assembly, E(u) of a rigid rotation is zero
   (|E| <= 1e-12) and the SVK uniaxial stretch stress equals the closed form.

## Memory and runs (fixed)

Peak RSS measured with `/usr/bin/time -l` on the coarsest mesh and extrapolated before every finer one; no
run is started above the 12 GB per-solve budget; the run plan is in `results/08/runplan.md`. A guard kill is a
failed run, logged, and the run is reduced. Every run is logged in `results/08/runs/queue.log`.

## Not allowed after the first comparison run

Changing model S, model P, the history, the stress-free temperatures, the reporting mesh, the quantities,
the agreement rule, the verdict rule, the secondary-report definitions or the verification list; dropping a
reported item. A comparison run is any run of the nonlinear solid along 05's history P (EL or VE, any mesh,
including the small-load limit). Anything else that becomes necessary is a proposed amendment, reported, not
applied.
