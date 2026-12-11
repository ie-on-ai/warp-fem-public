# 06: The Hu et al. FOPLP panel with geometric nonlinearity, gravity and support

Re-run 2026-12-11. Apple M5 Max, CPU only, Python 3.12, numpy 2.5.4, scipy 1.18.1 (SuperLU, ARPACK),
Blender 5.3.0. Nothing installed. Public paper only: Hu et al. [1]
(CC BY 4.0). **No company data.** Phase A
(`results/04-hu2026-foplp.md`, `results/04-protocol.md`) stays the record for the linear model P.

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result.**

- **Model.** Model P's layer stack (same layers, properties, regions, stress-free temperatures) as a
  classical laminated plate with von Kármán kinematics, element birth on the deformed shape,
  C1 Bogner–Fox–Schmit elements, Newton with temperature stepping through all ten process stages, and
  a stability check (inertia of the tangent at every step, lowest eigenvalues). Own numpy/scipy code,
  not Warp (warp.fem has no C1 element). Protocol `results/06-protocol.md` hashed before any nonlinear
  run of the panel.
- **Verification.** (a) Without the von Kármán terms it reproduces phase A's 3-D FE at all 15 values
  within 9e-5, and with them it tends to it as the load goes to zero (2.9e-5). (b) A published
  large-deflection result (US 6,781,702 B2 [2], the Suresh group's analysis, quoted in §3.2): the code
  reproduces the patent's closed-form bifurcation curvature exactly when restricted to its displacement
  family (ratio 1.0000000); the unrestricted FE bifurcates at 1.30 × the Ritz load (curvature not
  uniform), and reaches the published plane-strain limit (1 + ν) to 0.1 %. (c) Mesh h = 40 → 5 mm: every
  step-5 value within 0.10 % between h = 10 and 5 mm; quarter and full panel agree (≤ 0.22 %).
- **It bifurcates.** The free panel is a dish through step 2 (w/h 2) and turns, continuously, into a
  cylinder bent along the 700 mm side during the cooling of step 3 (edge curvature about 0.025 1/m, the
  patent's Ritz value for this rectangle 0.0248 1/m); the lowest symmetric-mode eigenvalue of the
  tangent dips there to 0.42 of its flat-panel value and recovers (an imperfect bifurcation, never
  zero). Stable at every step, quarter and full panel, with and without an imperfection. From step 4 a second stable state exists (post-hoc search): a
  cylinder bent along the 600 mm side, the orientation the measured L > S suggests, with 1 % more
  elastic energy; the process path does not reach it; its step-5 D is 6.90 mm.
- **Step-5 corner warpage D against 0.460 mm measured and 12.66 mm linear:**
  - free, no gravity: **8.96 mm** (× 19.5 the measured value; × 0.71 the linear one);
  - flat table, RDL up (assumed): **4.14 mm** (× 9.0);
  - flat table, RDL down (assumed): **2.05 mm** (× 4.5), after a snap-through under its own weight;
  - four corner pins, RDL up / down (assumed): **21.4 / 0.41 mm**; the 0.41 mm is a near-cancellation
    of the 9 mm turned-over cylinder and 12 mm of sag at the centre, with the edge midpoints 2.7 and
    1.5 mm off; at step 1 corner pins read 12 mm against 45 µm measured.
- **Verdict (protocol): neither explains the gap.** No case agrees with more than 1 of the 15 measured
  values; pins-down matches the final value only (a coincidence, above). On a log scale nonlinearity
  closes 10 % of the gap and the more favourable flat-table support another 45 % (RDL down). At step 3
  every case is 10 to 560 × the measured 30 µm. Nonlinearity and support change the shape and the
  magnitude by factors of 1.4 to 52, so a panel-level simulation needs both; with the paper's inputs
  they do not bring it to the measured values.
- **Peak memory** 0.2–2.0 GB per run up to h = 10 mm, 5.16 GB at h = 5 mm (quarter, 52,704 dofs);
  the re-run ran up to three solves at a time; no memory-guard kill.
- **Not done:** the real measuring set-up (not in the paper; all supports assumed); non-elastic film
  behaviour (relaxation, cure shrinkage, Cu plasticity); a nonlinear 3-D solid check (the plate was
  checked against phase A's 3-D solids only in the linear limit); the solve in Warp (no C1 element);
  the molding-first case (no measured
  values in the paper).

## 1. Question and what the paper says about the measurement

Phase A's linear staged FEM of the paper's RDL-first panel (600 × 700 mm glass, 1.1 mm; WAL, release
layer, seven RDL layers in five steps) gave a step-5 corner warpage of 12.66 mm against 0.460 mm
measured (27.5 ×), with w/h from 2.5 (step 2) to 11 (step 5). Hand Stoney and laminate estimates agree
with it within 1 %, so the inputs are solved correctly. Open: does geometric nonlinearity, or gravity
with the support used at measurement, explain the gap?

The paper was re-read for the measurement set-up (publisher's HTML, re-fetched 2026-12-11; the earlier
text copy in the scratchpad had been cleared). For the RDL-first measurements it states **no method, no
support, no orientation, no temperature and no sample count**. The only words near it: "Based on
experiment measurements, panel warpage is classified into three directions: long-direction,
short-direction, and diagonal" (Fig. 11). Gravity appears only in its molding-first simulation ("The
gravitational acceleration was set to − 980.6 cm/s2"). Its RDL-first simulation is a free panel: "To
accomplish the RDL fabrication process on a perfectly flat platform, the boundary condition was
defined by constraining the displacements in all three directions at the central bottom mesh node".
Densities are in its Table 3 (glass 2.4, copper 8.92, dielectric 1.39, release 0.9, WAL 3.2 g/cm³).
So the support at measurement is unknown, and every support case below is **assumed**.

## 2. Model NL (`scripts/hu_nl_plate.py`)

**Solver path: numpy/scipy with an own Newton solver, not Warp.** A Kirchhoff (thin) plate needs C1
continuity of w, and warp.fem offers only C0 Lagrange spaces; a Mindlin plate in warp.fem would need a
locking-free formulation (phase A traced the paper's own results to locking of low-order elements). So
the plate is a separate code (no Warp kernels), checked against phase A's warp.fem solids (§3).

- **Layers, properties, stress-free temperatures: exactly model P** (imported from
  `scripts/hu_foplp.py`, not copied): glass 1100 µm (77 GPa, 3.8 ppm/K, ν 0.22), WAL 0.91 µm (112 GPa,
  2.9 ppm/K, 0.24, stress-free at 360 °C on the glass expanded at 360 °C), release 1.56 µm (3.54 GPa,
  3.78 ppm/K, 0.23, 230 °C), RP1 9.1 µm dielectric (3.5 GPa, 65 ppm/K, 0.30, 230 °C), RM1/2/3 9.1/5.2/5.2
  µm and RP2/3/4 3.9 µm each. Inside the Fig. 5 Cu regions an RM layer is Cu (f = 0.266 / 0.1043 /
  0.0539, 120 GPa, 17 ppm/K, 0.36, plated at 25 °C) in parallel with dielectric fill (1 − f, cured at
  230 °C with the next RP layer); outside, fill only. Every part is stress-free in the configuration
  the panel has when it is born (element birth on the deformed shape, as P).
- **Classical lamination theory.** Reference plane z = 0 at the glass bottom (w = bottom deflection,
  as in phase A). For each birth group g and each region type: A_g, B_g, D_g from the plane-stress
  stiffness of its layers (times their Voigt fraction) and the thermal resultant per kelvin
  Θ_g = Σ (Q α t, Q α z̄ t). Generalised stress s = Σ_g [C_g (e − e_g) − Θ_g (T − T_g)], with e_g the
  generalised strain of the panel when g was born. The stack per measured step is in
  `results/06/laminate.{json,log}` and §2.1.
- **von Kármán kinematics** (moderate rotations): ε⁰ = ½(∇u + ∇uᵀ) + ½ ∇w ⊗ ∇w, κ = −∇∇w.
- **Elements:** Bogner–Fox–Schmit rectangles (bicubic Hermite, C1) for u, v and w, 12 dofs per node
  (f, f_x, f_y, f_xy), 4 × 4 Gauss points, mesh lines on the Fig. 5 region edges (graded as phase A).
- **Newton with the consistent tangent** (material + geometric stiffness), backtracking line search
  when needed, tolerance 1e-9 on the residual relative to the thermal load vector.
- **Load stepping in temperature** through model P's ten stages (start 10 °C, adaptive 0.02–25 °C,
  secant predictor). The panel is free during the process (no gravity), as in the paper's model.
- **Stability:** after every converged temperature step, the number of negative pivots of the tangent
  (SuperLU in symmetric mode with diagonal pivots, so rows and columns are permuted alike and the pivot
  signs are the inertia; checked against numpy, §3); at stage ends also the three lowest eigenvalues of
  K φ = λ M φ (M the L2 mass of u, v, w; ARPACK shift-invert), and in two diagnostic runs the lowest
  eigenvalue at every step. An unstable state would be perturbed along the lowest eigenvector (both
  signs) and re-solved; none occurred.
- **Gravity and support** (§5): uniform load from the Table 3 densities of every born layer
  (2.70 kg/m² at step 5, 98 % glass), ramped 0 → 1 g over 16 levels at the frozen 25 °C state of each
  measured step, with snap-through handling (§4). Flat table: unilateral contact by a penalty (Winkler
  at the Gauss points, k = 1 N/mm³; the reported flat values use k = 10, §3.3). Corner pins: w fixed at
  the four corners.
- Full panel (rigid modes removed at the centre: w, w_x, w_y, u, v, u_y) or quarter (symmetry
  conditions on x = 0 and y = 0).

### 2.1 The stack per measured step (CLT, reference plane = glass bottom, x-components)

N*, M*: the thermal and birth-strain resultants at 25 °C (N = A ε⁰ + B κ − N*); κ_lin: the
small-deflection curvature of a free laminate of that stack (+ = corners up). Outside / inside the
Fig. 5 Cu regions.

| Step | Region | A11 (N/mm) | A12 (N/mm) | B11 (N) | D11 (N·mm) | D12 (N·mm) | N* (N/mm) | M* (N) | κ_lin (1/m) | mass (kg/m²) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | outside | 8.91220e+04 | 1.96091e+04 | 4.90798e+04 | 3.60379e+04 | 7.93104e+03 | +0.0405 | +0.0445 | -0.00202 | 2.6443 |
| 1 | inside | 8.91220e+04 | 1.96091e+04 | 4.90798e+04 | 3.60379e+04 | 7.93104e+03 | +0.0405 | +0.0445 | -0.00202 | 2.6443 |
| 2 | outside | 8.91570e+04 | 1.96196e+04 | 4.91186e+04 | 3.60808e+04 | 7.94390e+03 | -0.5304 | -0.5874 | +0.02682 | 2.6570 |
| 2 | inside | 8.91570e+04 | 1.96196e+04 | 4.91186e+04 | 3.60808e+04 | 7.94390e+03 | -0.5304 | -0.5874 | +0.02682 | 2.6570 |
| 3 | outside | 8.92070e+04 | 1.96346e+04 | 4.91745e+04 | 3.61433e+04 | 7.96265e+03 | -1.3458 | -1.4991 | +0.06867 | 2.6750 |
| 3 | inside | 8.95314e+04 | 1.97519e+04 | 4.95366e+04 | 3.65475e+04 | 8.10884e+03 | -1.2006 | -1.3371 | +0.06021 | 2.6933 |
| 4 | outside | 8.92420e+04 | 1.96451e+04 | 4.92140e+04 | 3.61880e+04 | 7.97604e+03 | -1.9166 | -2.1436 | +0.09840 | 2.6877 |
| 4 | inside | 8.96391e+04 | 1.97887e+04 | 4.96580e+04 | 3.66844e+04 | 8.15563e+03 | -1.7396 | -1.9457 | +0.08751 | 2.7100 |
| 5 | outside | 8.92770e+04 | 1.96556e+04 | 4.92538e+04 | 3.62333e+04 | 7.98964e+03 | -2.4874 | -2.7933 | +0.12849 | 2.7003 |
| 5 | inside | 8.97116e+04 | 1.98128e+04 | 4.97405e+04 | 3.67783e+04 | 8.18678e+03 | -2.2936 | -2.5763 | +0.11591 | 2.7248 |

- A, B, D barely change with the build-up (A11 +0.2 to +0.7 %, D11 +0.5 to +2.0 % from step 1 to 5): the glass carries
  the stiffness. N* and M* grow from 0.04 to 2.5 N/mm and 0.04 to 2.8 N: the dielectric's mismatch
  force. κ_lin reproduces phase A's curvatures (step 1 −0.00202 1/m, step 5 0.116–0.128 1/m, regions
  in between).

## 3. Verification before comparison

### 3.0 Code checks (`scripts/hu_nl_selftest.py`, `results/06/selftest.json`)

Coarse full panel in a random state, model P's layers with random birth strains, gravity and contact on:

- residual = central finite difference of the total energy: worst relative error 1.7e-7 (u 7e-9, v 9e-9,
  w 1.7e-7, w_x 9e-10, w_xy 2e-8);
- tangent = finite difference of the residual: 2.1e-6 / 2.1e-8 / 2.1e-10 at steps 1e-4 / 1e-5 / 1e-6
  (the O(h²) of a central difference, so the tangent is exact); symmetric to 1e-16;
- inertia: 113 negative pivots from SuperLU on a 300 × 300 symmetric indefinite test matrix, 113
  negative eigenvalues from numpy; row and column permutations identical.

### 3.1 (a) Small-load limit

| Check | Result |
|---|---|
| Plate code in linear mode (no von Kármán terms), quarter, h = 25 mm, against phase A's 3-D Q2 FE of P (h = 12.5 mm), all 15 values | worst relative difference **8.9e-5** (step 5 D: 12,661.4 against 12,661.9 µm) |
| Plate code in linear mode, phase A's closed-form case (RM mixture over the whole layer, every ν = 0.30), against phase A's closed-form staged laminate, D at all ten solved stages | worst **3.6e-5** (a 3 nm difference at the two 230 °C stages before the dielectric), all others ≤ 2.1e-7; step 5: 11,081.914 against 11,081.914 µm (6e-10) |
| Nonlinear code with every CTE × 1e-3 / × 1e-4, against the linear plate × 1e-3 / × 1e-4, all 15 values | worst **2.9e-5 / 4.0e-6** (falls with the load, as it must) |
| Step 1 (w/h 0.19), nonlinear against linear, same mesh | D −214.4 against −215.0 µm (−0.3 %): the nonlinear effect at step 1 is small |
| Stoney / laminate (phase A hand estimate) at step 1 | −215.9 / −215.0 µm |

(`results/06/lin-P-q-h25.json`, `results/06/lin-Pwhole-nu03-q-h25.json`, `results/06/nl-P-q-h25-alpha1e-3.json`,
`results/06/nl-P-q-h25-alpha1e-4.json`, `results/06/nl-full-h20.json`.)
The plate model with von Kármán terms switched off is phase A's model to 1e-4, so the CLT stack, the
regions and the staging are the same; with them switched on it tends to it as the load goes to zero.

### 3.2 (b) A published large-deflection result

**Source opened and quoted:** US patent 6,781,702 B2 [2],
"Determining large deformations and stresses of layered and graded structures to include effects of
body forces", text at patents.google.com/patent/US6781702B2 and the equation images from
patentimages.storage.googleapis.com (`…-M00030.png` etc.), read 2026-12-11. It is the large-deformation
analysis of the Suresh group (Masters & Salamon; Finot & Suresh [3]; Freund [4] are cited in it); the
journal papers themselves are not open. Quoted exactly:

- eq. (40), square plate of side L, homogeneous substrate: "|K_cr| = (h / L²) √(120(1 − ν))", and "Note
  again that the critical curvature is independent of gravity and of the geometric and material
  properties of the film."
- eq. (36), rectangle: "|K_cr| = √( |A4 − A5| / (A3 (Lx⁴ + Ly⁴)) )" with eq. (39) "A5 = νA4 = νE_pe h³/6,
  A3 = h E_pe/1440".
- eq. (43), critical eigenstrain: "|e|_cr = |α − α_f| ΔT_cr = E(1 − ν_f) / (E_f (1 − ν²)) · h³/(3L² h_f) ·
  √(120(1 − ν))", "The above result is identical to that of Masters and Salamon in J. Appl. Mech., volume
  61, page 872 (1994)."
- its displacement family, eqs. (4)–(5): "w_o = ½(K1 x² + K2 y²)", "u_o = c1 x − (1/6) K1² x³ − (1/4) K1 K2
  x y², v_o = c2 y − (1/6) K2² y³ − (1/4) K1 K2 y x²" ("Following Harper and Wu").
- eq. (37), far beyond bifurcation: "K1 ≈ −f_e/A4, K2 ≈ 0. … which is the expected result from plane
  strain beam analysis"; and "Finot and Suresh … verified the predictions of Salamon and Masters … that
  the curvature of a rectangular plate under residual stresses is not uniform over the length or the
  width of the plate. They further showed that, for Lx > 6√(h/|Kcr|), the solution of the generalized
  plain strain problem gives a good approximation for the curvature in the longer direction".

These are Rayleigh–Ritz results with uniform curvature. Three checks (`scripts/hu_nl_verify.py`,
`results/06/verify-square.{json,log}`), glass 1.1 mm (Hu's Glass_1) with a 9.1 µm film (Hu's dielectric)
carrying an equibiaxial eigenstrain e:

1. **The patent's own displacement family, evaluated with this code's energy** (Hermite dofs set from
   eqs. 4–5, film stiffness × 1e-6 with the eigenstrain × 1e6 for the thin-film limit; symmetric branch
   by Newton in (K, c), bifurcation where the 4 × 4 Hessian loses definiteness, 40 bisections): K_cr =
   **0.029562 1/m against eq. (40) 0.029562 1/m (ratio 1.0000000)**; e_cr 0.021030 against eq. (43)
   0.021204 (0.992; eq. 43 is the thin-film approximation of the same model). So the energy, strain
   measure and lamination of this code reproduce the published closed form exactly.
2. **The full FE of the same square plate (600 mm, quarter) bifurcates later than the Ritz model.**
   Located two ways: the inertia of the tangent on the symmetric path of the perfect plate (one
   negative pivot appears; 14 bisections), and the imperfect plate (stress-free saddle 1 µm) whose
   curvature anisotropy (K1 − K2)/(K1 + K2) jumps from 2.3 % at e = 0.0265 to more than 10 % at
   e = 0.0276:

   | Mesh h (mm) | dofs | e_cr (inertia) | centre curvature at e_cr (1/m) | corner D at e_cr (µm) | e_cr / eq. (43) | K_cr / eq. (40) |
   |---|---|---|---|---|---|---|
   | 50 | 588 | 0.027625 | 0.02549 | 3,538.9 | 1.303 | 0.862 |
   | 25 | 2,028 | 0.027624 | 0.02543 | 3,538.9 | 1.303 | 0.860 |
   | 12.5 | 7,500 | 0.027624 | 0.02541 | 3,538.9 | 1.303 | 0.860 |

   Converged to 5 digits. The 30 % later bifurcation and the 14 % lower centre curvature are the
   limitation the patent itself names: the curvature is not uniform (here the corner deflection at
   bifurcation corresponds to an average curvature of 0.039 1/m against 0.025 1/m at the centre); a
   uniform-curvature field cannot relax the membrane strain that way, so the Ritz dish turns unstable
   earlier. So the FE does not reproduce the Ritz bifurcation load (30 % apart; the patent's statement "The
   analytical results were within 7% of the computed results, even for moderately thick plates" is
   made in its section on the gravity-loaded glass panels, a different comparison). Check 1 is the code check against the published formula; check 2 measures the Ritz
   approximation.
   Beyond bifurcation the imperfect square follows a stable cylinder: at e = 0.0636 (2.3 e_cr), K1 =
   0.1453 1/m and K2 = −0.0039 1/m against the linear 0.1463 1/m, i.e. "one principal curvature
   returning to the small strain Stoney's estimate and the other approaching zero", as the patent
   describes for |e|/|e|_cr > 2.
3. **The plane-strain limit, eq. (37)** (imperfect plates, centre curvature in the bending direction
   over the linear curvature; the limit is 1 + ν = 1.22):

   | Plate (mm) | K_lin (1/m) | boundary layer 3.066 √(h/K1) against half-width | K1/K_lin | K2/K_lin |
   |---|---|---|---|---|
   | 600 × 200 | 1.0 | 96 against 100 mm | 1.114 | −0.039 |
   | 1200 × 600 | 0.3 | 172 against 300 mm | 1.160 | +0.007 |
   | 1200 × 600 | 1.0 | 93 against 300 mm | 1.190 | −0.000 |
   | 1200 × 600 | 3.0 | 53 against 600 mm (bent along the 600 mm side) | **1.219** | −0.000 |

   The centre curvature approaches the plane-strain value as the edge boundary layer (patent appendix B,
   "3.066 √(h/K1)" for ν = 0.33) becomes narrow compared with the plate, to 0.1 % in the last row. In
   that row the plate bent along its short side (curvature along y), not the long one; the plane-strain
   value is reached either way.

**Reading.** The code reproduces the published closed form exactly where it is restricted to the same
assumptions, and the published asymptotic limit where that applies; the unrestricted FE differs from
the Ritz bifurcation point by 30 % in load, which is the Ritz model's uniform-curvature assumption. The
FE values are mesh-converged.

### 3.3 (c) Mesh convergence, quarter vs full panel

Quarter model, step-5 values (µm), k = 1 N/mm³; free case and the four supports
(`results/06/nl-q-h*.json`):

| h (mm) | dofs | free L / S / D | flat-up D | flat-down D | pins-up D | pins-down D | wall (s) ² | peak memory |
|---|---|---|---|---|---|---|---|---|
| 40 ¹ | 1,440 | +189.5 / +7,446.9 / +8,962.5 | +4,140.0 | +2,084.3 | +21,356.3 | +408.3 | 48 | 0.21 GB |
| 20 | 3,876 | +189.5 / +7,447.0 / +8,962.7 | +4,139.8 | +2,089.3 | +21,356.4 | +408.2 | 303 | 0.35 GB |
| **10** | 13,392 | +189.5 / +7,447.0 / +8,962.7 | +4,139.8 | +2,097.9 | +21,356.4 | +408.2 | 1,613 | 1.38 GB |
| 5 | 52,704 | +189.5 / +7,447.0 / +8,962.7 | +4,139.9 | +2,100.1 | +21,356.4 | +408.2 | 5,176 | 5.16 GB |

¹ run before the snap-through handling was added; it passed the limit points by itself.
² re-run timings; up to three solves ran in parallel (`results/rerun-2026-12-11/queue.log`).

**Largest change of any step-5 value from h = 10 to h = 5 mm: 0.10 %** (flat-down); the free values
are identical to 0.1 µm. Converged by the protocol rule (< 1 %); the h = 10 mm values are reported.
(h = 5 mm computed the supports at step 5 only, the step the rule is stated on.)

- **The free panel is converged at h = 40 mm** (0.2 µm on 8,963 µm): C1 bicubic elements carry the
  smooth cylinder exactly enough; phase A's linear Q2 solids converged as fast.
- **The flat table, RDL down, moves most** (2,084 → 2,089 → 2,098 → 2,100 µm from 40 to 5 mm): the
  panel touches the table along its edges, where the contact pressure concentrates.
- **Penalty** (protocol rule: k = 10 must change the flat cases' step-5 values by < 1 %): flat-up
  changes by 0.02 %, flat-down by **2.4 %** (D 2,097.9 → 2,048.4 µm; L and S by 0.4 %). With k = 1 the
  edge contact penetrates up to 82 µm at the corner. So, per the protocol, **the flat-case values
  reported in §5–6 are those of k = 10** (`results/06/nl-q-h10-kc10-all.json`, all steps). With k = 10
  the flat-up ramp also needed the snap handling once (at 0.42 g) and ended in the same state.
- **Quarter against full panel** (h = 20 mm, `results/06/nl-full-h20{,-imp}.json`): without the
  imperfection the full panel stays exactly doubly symmetric and equals the quarter to 0.00 % at all
  15 values; with the 1 µm imperfection the four corners spread by ±0.3 % at step 1 (the smallest
  values) and by ≤ ±0.07 % from step 2 on, and the means differ from the quarter by ≤ 0.22 % (step 1) and
  ≤ 0.05 % from step 2 on. No negative
  pivot at any step in either run, no switch needed. By the protocol rule, **the quarter model is the
  reporting model.**

## 4. Protocol

`results/06-protocol.md`, written and hashed (SHA-256 `ea875512…8fad54`, `results/06/protocol.sha256`, hash without the written date)
after the verification runs above and before any nonlinear run of the Hu panel. It
states what was known (phase A, verification, an own hand estimate that a fully developed cylinder
would give 6.5 or 8.9 mm, so nonlinearity alone was expected to remove a factor 1.4–2), and fixes the
model, the path rules, the reporting mesh (h = 10 mm), the quarter-or-full rule, the four assumed
support cases, the agreement rule (±25 %, ≥ 12 of 15 with step-5 D) and the verdict rules. Changes made
after it, all solver-side and disclosed:

- **Snap-through handling in the gravity ramp.** The turned-over panel (flat-down, pins-down) reaches a
  limit point under its own weight at steps 4–5 (g ≈ 0.14 and 0.25 of full gravity); plain load
  control cannot pass it. The ramp now looks for the stable state beyond the limit point (Newton from
  the state perturbed along the two lowest eigenvectors, and from the shape inverted about the centre;
  the stable state of lowest energy is kept) and continues from there. All reported support runs use
  it. At h = 40 mm the old code had passed the same limit points by
  itself and gave the same values.
- **Diagnostics added** (no verdict): a per-step lowest-eigenvalue trace of the full panel, a search
  for a second stable branch, gravity and supports on the full panel, and the central-region curvature
  fit.
- **Rules applied as written:** the penalty rule failed for flat-down (2.4 % > 1 %), so the flat-case
  values reported are from a k = 10 run of all steps; the h = 5 mm level and the first k = 10 run
  computed the supports at step 5 only, since the convergence and penalty rules are stated on step-5
  values.
- **Scheduling:** the re-run of 2026-12-11 ran the solves with a memory-budgeted scheduler, up to three
  at a time (job lists, plan and event log in `results/rerun-2026-12-11/`: `jobs-06.txt`, `plan.md`,
  `queue.log`); all 22 runs and the two corrected re-runs ended with rc = 0.
- **Runs that did not complete:** in the original session the first h = 20 mm support run (three
  support cases stopped at limit points) and the first h = 10 mm and k = 10 runs were stopped when the
  snap handling was added; they are not part of the re-run, which ran the final code only. No run was
  killed by the memory guard (`results/rerun-2026-12-11/footguard.log`); peak memory per run 0.2–2.0 GB up
  to h = 10 mm, 5.16 GB at h = 5 mm.

## 5. Results

### 5.1 Case (i): free panel, no gravity — the dish turns into a cylinder

Quarter, h = 10 mm (`results/06/nl-q-h10.json`); central fit = least-squares quadratic over
|x| ≤ 150, |y| ≤ 175 mm. Positive: corners up (RDL side concave).

| Stage | T (°C) | L (µm) | S (µm) | D (µm) | central Kx / Ky (1/m) | w/h | linear P D (µm) | D / linear |
|---|---|---|---|---|---|---|---|---|
| step 1 | 25 | −90.7 | −123.5 | −214.4 | −0.0020 / −0.0020 | 0.19 | −215.0 | 0.997 |
| step 2 | 25 | +878.7 | +1,239.1 | +2,241.2 | +0.0183 / +0.0192 | 1.96 | +2,849.5 | 0.787 |
| c_cure (RP2 cure) | 230 | −1,304.5 | −1,956.9 | −3,309.9 | −0.0327 / −0.0326 | 2.90 | −4,921.7 | 0.672 |
| step 3 | 25 | +747.2 | +3,125.2 | +4,485.0 | +0.0103 / +0.0487 | 3.92 | +6,631.0 | 0.676 |
| d_cure | 230 | −1,229.4 | −2,509.2 | −3,858.7 | −0.0309 / −0.0419 | 3.38 | −5,993.7 | 0.644 |
| step 4 | 25 | +368.1 | +5,356.0 | +6,714.3 | +0.0004 / +0.0859 | 5.88 | +9,598.0 | 0.700 |
| e_cure | 230 | −1,057.9 | −3,031.6 | −4,260.0 | −0.0269 / −0.0511 | 3.73 | −6,547.8 | 0.651 |
| step 5 | 25 | **+189.5** | **+7,447.0** | **+8,962.7** | −0.0036 / **+0.1205** | 7.84 | +12,661.9 | **0.708** |

- **Steps 1–2: a dish** (Kx ≈ Ky), 21 % below linear at step 2 (w/h 2).
- **Step 3 onwards: a cylinder bent along the 700 mm side** (y): at step 5 the long-edge midpoints (L)
  sit only 0.19 mm above the centre, the short-edge midpoints (S) 7.45 mm, the corners 8.96 mm. The
  central curvature is 0.1205 1/m along y and ≈ 0 along x; the linear curvature of the step-5 stack is
  0.116–0.128 1/m (§2.1), so the cylinder carries about the linear curvature in one direction and none
  in the other, as the patent describes for |e| > 2 |e|_cr (§3.2).
- **The transition is continuous** (the rectangle and the Cu regions break the dish's symmetry, so the
  bifurcation is imperfect). On cooling in step 3 the edge curvatures 2L/300² and 2S/350² stay within
  10 % of each other down to 65 °C; the x-curvature then peaks at 0.0253 1/m (55 °C) and falls while
  the y-curvature keeps growing — the dish turns into the cylinder between about 65 and 35 °C. The
  patent's Ritz value for this rectangle, eq. (36), is 0.0248 1/m. **Stability check:** the lowest
  eigenvalue of the tangent in the doubly symmetric modes (quarter, every step,
  `viz/hu-nl-render-path.json`) falls from 1.49 to 0.42 of its flat-panel value between 90 and 40 °C,
  exactly there, and recovers to 0.65 at 25 °C: a dip that does not reach zero, the signature of an
  imperfect bifurcation (its minimum over the whole path, 0.39, is at the hot dishes of the RM2/RP3 and
  RM3/RP4 cures). On the full panel (`results/06/nl-full-h20-eig.json`, every step) the lowest
  eigenvalue, a twisting mode, stays between 0.76 and 1.10 of its flat value.
- **Stable everywhere:** no negative pivot at any of the 322 converged temperature steps, quarter and
  full panel; no switch was needed.
- **Against the hand estimate in the protocol** (8.9 mm for a cylinder along y): 8.96 mm.
- **Nonlinearity alone changes step-5 D by × 0.708** (12.66 → 8.96 mm): **f_NL = 0.104** of the
  log-gap to 0.460 mm. The shape becomes L : S : D = 0.02 : 0.83 : 1; measured 0.94 : 0.55 : 1 —
  the free nonlinear panel bends the other way from the measured one.

**A second stable state from step 4 on (post-hoc search, not in the protocol;
`scripts/hu_nl_branches.py`, `results/06/nl-branches-h10.{json,log}`).** The free runs end bent along
y, while the measured step-5 shape (L ≈ D) suggests bending along x. At every measured step, Newton
from an inextensional cylinder along x (curvature 1.22 × the linear one, or 1.0 × with a small
negative y-curvature) at the frozen layer state:

| Step | result | L / S / D (µm) | central Kx / Ky (1/m) | energy against the main state |
|---|---|---|---|---|
| 2, 3 | returns to the main state (dish, y-cylinder) | – | – | – |
| 4 | **second stable state** (no negative pivot), bent along x | 3,894.9 / 677.3 / 5,271.6 | 0.0826 / 0.0045 | +0.112 N·mm (+1.1 %) |
| 5 | **second stable state**, bent along x | 5,494.0 / 427.7 / 6,902.1 | 0.1181 / 0.0009 | +0.217 N·mm (+1.2 %) |

- The panel is **bistable** from step 4: the measured-like orientation (L > S) exists as a stable state
  with 1 % more elastic energy. The process path (free, quasi-static) does not reach it; handling,
  chucking or a disturbance could. Its step-5 D is **6.90 mm (× 15.0 the measured value)**, L : S : D =
  0.80 : 0.06 : 1 (measured 0.94 : 0.55 : 1). It does not change the magnitude conclusion.
- **On a flat table (both orientations) and on pins RDL down, both states end in the same supported
  state** (identical to 0.1 µm): gravity removes the bistability there. On pins RDL up the x-state stays
  distinct (D 15.7 mm instead of 21.4 mm).

### 5.2 Case (ii): gravity with four assumed supports

At the 25 °C state of each step, gravity (Table 3 densities, 2.64–2.72 kg/m²) ramped to 1 g, quarter,
h = 10 mm. Values (µm): w at the edge midpoints and corners minus w at the centre (glass bottom, panel
frame), L / S / D.

| Step | measured L / S / D | flat-up (k = 10) | flat-down (k = 10) | pins-up | pins-down |
|---|---|---|---|---|---|
| 1 | 30.9 / 47.8 / 45.41 | −0.1 / −0.1 / −0.2 | −1.1 / −1.1 / −2.2 | −100 / +6,493 / +11,768 | +115 / −6,737 / −12,086 |
| 2 | 26.2 / 30.9 / 41.83 | +164.7 / +155.0 / +381.8 | +1.1 / +1.0 / +4.5 | −206 / +8,267 / +14,074 | +9 / −5,049 / −9,858 |
| 3 | 39.8 / 28.3 / 30.36 | +744.8 / +669.4 / +1,873.4 | +300.2 / +299.6 / +310.3 | −298 / +10,428 / +16,894 | −27 / −3,111 / −7,037 |
| 4 | 213.9 / 98.1 / 161.73 | +1,269.0 / +1,074.3 / +3,095.5 | +1,253.5 / +1,251.7 / +1,268.8 ¹ | −356 / +12,147 / +19,094 | +353 / −1,472 / −4,339 ¹ |
| 5 | 434.2 / 251.3 / **459.75** | +1,847.3 / +1,271.2 / **+4,139.8** ¹ | +2,027.3 / +2,024.8 / **+2,048.4** ¹ | −397 / +13,937 / **+21,356** | +2,747 / +1,525 / **+408** ¹ |

¹ after a snap-through under the panel's own weight (§4): the turned-over panel loses stability at
0.14 g (step 4) and 0.25 g (step 5) and jumps to a flatter stable state (flat-up at step 5: at 0.42 g
with k = 10 only, same end state as k = 1). Flat cases: k = 10 N/mm³ (protocol penalty rule, §3.3);
pins: k does not enter.

- **Flat table, RDL up (flat-up):** the panel rests on a central patch (4.2 % of its area at step 5)
  and the edges lift. Steps 1–2: pressed nearly flat (0.2 and 382 µm). Step 5: corners 4.14 mm, long-edge
  midpoints 1.85 mm, short-edge 1.27 mm above the table. On the table the panel bends more along x
  (central fit 0.019 against 0.004 1/m), so L > S as measured (0.45 : 0.31 : 1 against 0.94 : 0.55 : 1).
- **Flat table, RDL down (flat-down):** the turned-over cylinder becomes a dome resting on its edges;
  its centre stands 0.30 / 1.24 / 2.01 mm above the table at steps 3 / 4 / 5. Steps 1–2 read near zero
  (2 and 5 µm), the closest of all cases to the measured 42–45 µm there, but step 3 reads 310 µm
  against 30 µm. The corners still sink 36 µm into the penalty table at step 5 (82 µm with k = 1), so
  the penetration-free D is about 2.01 mm (the centre's height above the table), 1.7 % below the
  tabulated 2.05 mm.
- **Corner pins:** dominated by the glass's own sag, about 12 mm at step 1 (pins-up +11.8 mm, pins-down
  −12.1 mm against 45 µm measured). A measurement on corner pins without subtracting the bare panel's
  sag is excluded by the step-1 value. Pins-down at step 5 gives D = 0.408 mm because two effects of
  about 9 mm (the turned-over cylinder) and 12 mm (the sag) nearly cancel at the centre; its edge
  midpoints are 2.7 and 1.5 mm off.
- **All supported states are stable** (no negative pivot after the ramp, quarter model). **On the full
  panel** (h = 20 mm, steps 4 and 5, `results/06/nl-full-h20-sup.json`) all eight supported states
  equal the quarter's at the same mesh to 0.1 µm and have no negative pivot either, so they are stable
  against non-symmetric modes too, and the quarter model holds for the supported cases.

## 6. Comparison with the 15 measured values

Protocol rules (as phase A): a value agrees within ±25 %; a case reproduces the measurements with
≥ 12 of 15, step-5 D among them. Gap closed f = ln(D_lin/D_case)/ln(D_lin/D_meas) at step-5 D.
All 15 values per case in `results/06/summary.txt`.

| Case | agree (of 15) | step-5 D (µm) | D / measured | gap closed f | f_support | step-5 \|L\|/\|D\|, \|S\|/\|D\| | MARE | verdict (protocol) |
|---|---|---|---|---|---|---|---|---|
| linear P (phase A) | 0 | 12,661.9 | 27.54 | 0 | – | 0.42, 0.57 | 5258 % | does not reproduce |
| (i) free, no gravity | 0 | 8,962.7 | 19.49 | +0.104 | – | 0.02, 0.83 | 3653 % | does not reproduce |
| (ii) flat table, RDL up (k = 10) | 0 | 4,139.8 | 9.00 | +0.337 | +0.233 | 0.45, 0.31 | 1132 % | does not reproduce |
| (ii) flat table, RDL down (k = 10) | 0 | 2,048.4 | 4.46 | +0.549 | +0.445 | 0.99, 0.99 | 458 % | does not reproduce |
| (ii) corner pins, RDL up | 1 | 21,356.4 | 46.45 | -0.158 | -0.262 | 0.02, 0.65 | 15160 % | does not reproduce |
| (ii) corner pins, RDL down | 1 | 408.2 | 0.89 | +1.036 | +0.932 | 6.73, 3.74 | 7977 % | matches the final value only |
| measured | | 459.75 | 1 | 1 | | 0.94, 0.55 | | |

D / measured D at every step:

| Step | measured D (µm) | free | flat-up | flat-down | pins-up | pins-down |
|---|---|---|---|---|---|---|
| 1 | 45.41 | 4.72 | 0.00 | 0.05 | 259.15 | 266.16 |
| 2 | 41.83 | 53.58 | 9.13 | 0.11 | 336.45 | 235.68 |
| 3 | 30.36 | 147.73 | 61.70 | 10.22 | 556.44 | 231.79 |
| 4 | 161.73 | 41.52 | 19.14 | 7.85 | 118.06 | 26.83 |
| 5 | 459.75 | 19.49 | 9.00 | 4.46 | 46.45 | 0.89 |

- **Verdict (protocol): neither nonlinearity nor gravity/support explains the gap.** No case agrees
  with more than 1 of the 15 values. Pins-down "matches the final value only": its step-5 D is within
  ±25 % (0.89), but its L and S at step 5 are 6.3 and 6.1 × the measured values, its step-1–3 values
  230–270 ×, and the match is a near-cancellation of two effects of about 10 mm each.
- **Split of the step-5 gap (log scale):** nonlinearity 0.10; flat table on top of it 0.23 (RDL up) or
  0.45 (RDL down); corner pins −0.26 (RDL up, the sag adds). Together at most 0.55 of the gap with a
  flat table: 2.05 mm against 0.460 mm.
- **The step sequence is the strongest test.** Measured D: 45, 42, 30, 162, 460 µm — flat through
  step 3, then rising. Free: 214, 2,241, 4,485 µm by step 3; flat table, RDL down: 2, 5, 310 µm by
  step 3 (closest; the measured rise comes one step later and is 4.5–10 × smaller); corner pins: about
  12 mm from step 1, set by the glass's own weight.
- **Shape:** the free panel bends the other way (L/D 0.02); on a flat table RDL up L > S as measured
  (0.45, 0.31 against 0.94, 0.55); the second free state (bent along x, §5.1) has L/D 0.80, S/D 0.06.
  No case has both the measured shape and the measured magnitude.

## 7. What this means for panel-level warpage simulation

- **A 600 × 700 × 1.1 mm glass panel under a few tens of µm of polymer cured at 230 °C is far outside
  small-deflection theory.** Geometric nonlinearity is not a refinement here: it changes the shape (a
  cylinder instead of a bowl, bent along the long side) and the corner value by × 0.64–0.79 at every
  stage from step 2 on. A linear model (phase A; the paper does not say whether its Moldex3D analysis is
  geometrically nonlinear) overstates the free-panel warpage and predicts the wrong shape; that alone is a reason to run panel-level warpage
  nonlinearly. But it is a factor of 1.4, not 27.
- **The support at measurement matters as much as the mechanics.** For the same panel state at step 5
  the four assumed supports give D from 0.41 to 21.4 mm (a factor of 52), and gravity on a flat table
  presses the panel flat at step 1 (0.2–2 µm) and, turned over, at step 2 (5 µm). A warpage number
  without the support, the orientation and the reference surface cannot be compared with a simulation of a free panel; a simulation meant to
  match a measurement has to include gravity and that support, and the large-deflection kinematics
  that make them interact.
- **The same holds in the one published panel measurement opened here.** The patent's glass panels
  (650 × 550 × 1.09 mm, Si₃N₄ film) were measured lying on three steel balls; under self-weight alone
  its Table 4 lists vertical displacements up to −3.01 mm (measured) and −2.57 mm (its FEM) at a
  corner, and the film's effect was isolated by turning the panel over: "The effect of gravity on the
  panel shape was subtracted by comparing the displacements in both positions (the glass shape was found
  by subtracting the displacements and dividing by 2)." It also found the bare panels "slightly
  twisted", about 2.5 mrad over 650 mm. A method of that kind would recover roughly the free shape,
  case (i), which is 19.5 × the measured value here.
- **Snap-through under self-weight** (turned-over panel, steps 4–5) means the measured shape can depend
  on how the panel is laid down, not only on its stress state.
- **The gap is not closed by either mechanism, alone or together.** The most favourable assumed
  support (flat table, RDL down) still leaves × 4.5 at step 5 and × 10 at step 3; the flat table with
  the RDL up, the processing orientation, leaves × 9 and × 62. The measured sequence (flat
  through step 3, then rising) has the form the flat-table model gives (pressed flat while the film
  moment is small, lifting once the weight can no longer hold it flat), but the model lifts one step earlier and 4.5–9
  times higher. With the inputs and stress-free temperatures of the paper, the films' mismatch force is
  too large for the measured values under any support tried. That points back to the film stress
  itself (dielectric relaxation or cure history, the effective CTE and modulus of the cured dielectric,
  which phase A found act one-for-one) or to a measurement definition other than the panel's height
  profile (for example a reference shape subtracted). Neither can be tested from the published
  information.

## 8. Limits

- **The measurement is unknown.** Every support case is assumed; so are orientation, the measured
  surface (glass bottom), the reference (centre) and 25 °C. The paper's data are not public.
- **Linear elastic layers**, homogenised as in model P (Voigt Cu + fill inside the Fig. 5 regions); no
  Cu plasticity, no viscoelastic or cure-dependent dielectric, perfect bonding. Phase A's variant with
  Cu stress-free at 230 °C moved D by ×1.51 in linear theory; not repeated here.
- **Kirchhoff plate with von Kármán strains.** Transverse shear neglected (span/thickness 550);
  moderate rotations (largest slope at step 5 about 0.05 rad; the patent's 3-D hyperelastic check of
  the same theory: "The hypoelastic and hyperelastic results are essentially the same for sufficiently
  thin plates (h/max(Lx,Ly)<0.05)"). Free-edge 3-D effects within about a glass thickness of the edge
  are not resolved (phase A: the linear plate and the 3-D solid agree to 9e-5 at the edge points).
- **Process path:** free panel without gravity during processing (as the paper's model); births on the
  free deformed shape; gravity and support only at the 25 °C measurement. If the panel was chucked flat
  during processing, the films' birth strains change by at most the substrate surface strain at birth
  (order 1e-5 against mismatch strains of 1e-2), negligible.
- **Supports idealised:** rigid frictionless flat table (penalty contact, normal only; friction would
  restrain in-plane sliding), pins exactly at the corners, no clamping or vacuum. Bilateral pins: their
  reactions were not checked for sign beyond symmetry.
- **Symmetry of the supported cases:** solved on the quarter; stability against non-symmetric modes
  under gravity checked on the full panel only at steps 4–5 (§5).
- **Snap-through:** handled by a search for the stable state beyond the limit point (lowest
  eigenvectors and the inverted shape); a different search could find another stable state. The state
  a real panel takes depends on how it is placed.

## 9. Visuals

- **`viz/hu-nl-still.png`**: the free panel after step 5 at 25 °C (reporting run, quarter mirrored to
  the full 600 × 700 mm panel): the cylinder bent along the 700 mm side, Cu regions of Fig. 5 in orange
  on the RDL band, glass below. On the frame: the model's corner warpage (+8.96 mm, nonlinear, free),
  the paper's measured 0.460 mm in red, the linear model's 12.66 mm, the central curvatures, and the
  scales (displacement × 10, glass thickness × 10, RDL band not to scale).
- **`viz/hu-nl-process.mp4`** (24 fps): every converged temperature step of the process path, one frame
  each (solved states, no interpolation), holding at the 25 °C state of each step with the measured
  value of that step in red. It shows the dish through step 2, the reversal at each 230 °C cure, and
  the dish turning into the cylinder while cooling in step 3. Labels Korean, as 03/04.
- The frames are this model's free panel without gravity, not the paper's figures and not the
  supported cases.
- Checked by eye: the still and one frame from every stage (first frame of each of the ten segments,
  the step-3 transition at 45 °C, the last hold): heading matches the segment, the measured value
  appears only on the 25 °C holds, no overlap of the panel with the text (the first render overlapped
  the legend during the 230 °C cures; the view was rescaled and every frame re-rendered). Rendered with
  no solve running; 448 frames, 83 s; frames deleted after encoding.

## 10. Files

- `results/06-protocol.md`, `results/06/protocol.sha256` (written before any nonlinear Hu run).
- `scripts/hu_nl_plate.py`: the plate model (CLT of model P's stack, von Kármán strains, BFS elements,
  Newton, temperature stepping, inertia and eigenvalues, gravity, contact, branch switching).
- `scripts/hu_nl_run.py`: driver (path, supports with snap-through handling) → `results/06/nl-*.json`,
  `.log`, `.time` (peak memory), `.npz` (fields).
- `scripts/hu_nl_selftest.py` → `results/06/selftest.json` (code checks).
- `scripts/hu_nl_verify.py` → `results/06/verify-square.{json,log}` (published large-deflection result).
- `scripts/hu_nl_laminate_table.py` → `results/06/laminate.{json,log}` (A, B, D, N*, M* per step).
- `scripts/hu_nl_branches.py` → `results/06/nl-branches-h10.{json,log}` (second-branch search, post hoc).
- `scripts/hu_nl_compare.py` → `results/06/summary.{txt,json}` (all tables and verdicts).
- `scripts/hu_nl_export_render.py` → `viz/hu-nl-render.npz`, `viz/hu-nl-render-path.json`;
  `scripts/render_blender_hu_nl.py` → `viz/hu-nl-still.png`, `viz/hu-nl-process.mp4`.
- `scripts/hu_nl_queue.sh`, `scripts/hu_nl_serial.sh`: one-solve-at-a-time runners of the original
  session; the re-run's job list, start, end, wall time and peak memory of every run are in
  `results/rerun-2026-12-11/` (`jobs-06.txt`, `queue.log`).
- Verification runs: `results/06/lin-P-q-h25.json`, `results/06/nl-P-q-h25-alpha1e-3.json`,
  `results/06/lin-Pwhole-nu03-q-h25.json`, `results/06/nl-P-q-h25-alpha1e-4.json`; diagnostic runs
  `results/06/nl-full-h20-eig.json` (eigenvalue trace), `results/06/nl-full-h20-sup.json` (full-panel
  supports), `results/06/nl-q-h10-kc10*.json` (penalty), `results/06/nl-q-h{40,20,10,5}.json` (mesh).
- Paper text and the patent were read from the publisher's and Google Patents' pages (scratchpad copies,
  not kept in the repository).

## References

[1] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.

[2] A. Giannakopoulos, S. Suresh, A. J. Rosakis, and I. Blech, "Determining large deformations and stresses of layered and graded structures to include effects of body forces," U.S. Patent 6 781 702 B2, filed 2002, issued Aug. 24, 2004.

[3] M. Finot and S. Suresh, "Small and large deformation of thick and thin-film multi-layers: Effects of layer geometry, plasticity and compositional gradients," *J. Mech. Phys. Solids*, vol. 44, no. 5, pp. 683–721, May 1996, doi: 10.1016/0022-5096(96)84548-0.

[4] L. B. Freund, "Substrate curvature due to thin film mismatch strain in the nonlinear deformation range," *J. Mech. Phys. Solids*, vol. 48, nos. 6–7, pp. 1159–1174, Jun. 2000, doi: 10.1016/S0022-5096(99)00070-8.
