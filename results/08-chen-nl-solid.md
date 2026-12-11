# 08: A geometrically nonlinear 3-D solid of the Chen et al. wafer, check of 07's plate

Date: 2026-11-27. Apple M5 Max, CPU only, Python 3.12, warp-lang 1.19 (warp.fem Q2 hexahedra), numpy, scipy
(SuperLU, ARPACK). Nothing installed. Public paper only: Chen et al. [1],
CC BY 4.0. **No company data.** 05 stays the record for
the linear staged model P, 07 for the von Karman plate. Protocol `results/08-protocol.md` (SHA-256
`a662ca81…`, 16:48:02, `results/08/protocol.sha256`), amendment A1 `results/08-amendment-A1.md` (the author, 18:56).

**Result.**

- **Model S.** 05's model P (mesh family, element rows, sub-layer quadrature, package map, stress-free
  temperatures, staged history, grinding) as a total-Lagrangian solid: Green-Lagrange strain, St
  Venant-Kirchhoff on 05's law functions, thermal strain as an eigenstrain, a group born on the deformed
  shape takes E at its material points as reference, 05's Prony/WLF update carried onto the second
  Piola-Kirchhoff stress, Newton with the consistent tangent (checked by finite differences, error 6e-11).
  This is the first geometrically nonlinear solve in Warp.
- **Verdict by the protocol rule: the plate is confirmed in full.** At the reporting mesh n = 16 the plate
  (07, h = 7.5 mm) is **above the solid by 0.36 / 0.19 / 0.16 % (VE) and 0.30 / 0.22 / 0.18 % (EL)** at steps
  1 / 2 / 3, against the rule |plate / solid - 1| <= 1 %. The VE decisions are robust to the mesh error; the
  EL decision at step 3 is **not robust** (the EL mesh sequence is monotone but not asymptotic, section 5).
  07's W values and its section 7 stand for W. W along x and along the diagonal at step 2 agree to 0.15-0.25 %
  of W (maximum 3.3 µm).
- **The solid's W (mm), n = 16:** VE 0.127494 / 1.190054 / 0.849391, EL 0.158179 / 1.334183 / 0.946496. Against
  05's linear solids x 0.99 / 0.80 / 0.85 (VE) and x 0.99 / 0.76 / 0.82 (EL); against the measured
  0.160 / 0.887 / 0.620 mm: VE x 0.80 / 1.34 / 1.37 (steps 2 and 3 outside the +-25 % rule, as in 07).
- **Stability:** no negative pivot at any of the 41 (EL) or 50 (VE) checks of each run, nor at any record. The
  largest principal Green-Lagrange strain is 3.4e-3 (St Venant-Kirchhoff adequate: limit 0.02).
- **Shape (secondary quantities; corrected 2026-11-28, `results/08-diag-shape.md`):** the first version
  reported K2/K1 = 0.960 (EL) / 0.967 (VE) at step 2 against the plate's 0.999, and a lowest eigenvalue that
  falls about 1000 times at step 2 where the plate's rises. Both were artefacts of the measurement.
  - Fitted over the full disc, as 07 fits, the solid's K2/K1 is 1.000 at every record.
  - With the unborn or removed mould left free instead of fixed, the solid's round and cos 2 theta
    eigenvalues agree with the plate's to 0.2-2.6 % at every record.
  - 07's "lowest eigenvalue" is a centre-clamp tilt pair, not the cos 2 theta mode.

  No W value changes, and neither model is near the measured oval (0.42).
- **Misses and defects of this campaign** (details in section 9): a sign error of the viscoelastic history
  stress, found and fixed before any VE result was used; the rigid-rotation check missed its literal limit
  (2.7e-12 against 1e-12, roundoff); no matplotlib in the environment, so the figure is a hand-written SVG.
  VE n = 24 and the VE through-thickness check finished after the first version of this report (21:06). The
  main session filled in their cells at 23:45 from `scripts/chen_nls_compare.py`; no decision changed.

## 1. Question

07 found that geometric nonlinearity lowers the free viscoelastic wafer's W by 20 % after moulding and 15 %
after grinding, with a von Karman laminated plate that had been matched to 05's 3-D solids only in the linear
limit (07 section 4.2). Does a geometrically nonlinear 3-D solid of the same model P give the same W at steps
1-3? Yes, to better than 0.4 % at the reporting mesh.

## 2. Model S (`scripts/chen_nls_core.py`, `scripts/chen_nls_run.py`)

Imported from 05 (`scripts/chen_fowlp.py`, not edited): quarter-wafer O-grid and rows, package map and
populated fractions, materials, Prony/WLF data and recursion coefficients, the law functions, `history_P`,
`ScaledLU`, the event list. **Changed or new** (copied or written in `chen_nls_*.py`):

- **Strain and stress**: E = (F^T F - I) / 2; S = C : (E - E_b - E_th) per constituent with 05's `law` applied
  to E (plane-stress in-plane law with decoupled transverse terms in the film and mould rows, 3-D Hooke in the
  carrier); E_th is 05's integrated thermal strain used as a Green-Lagrange eigenstrain. Unborn and removed
  parts: S = 1e-6 C : E (05 dropped their load; here the residual must equal the derivative of what the
  tangent carries).
- **Birth rule and its error order**: E_b = E(u_birth) per material point. It is exact for any rigid rotation
  after birth and exact at birth (S = 0). Against the exact strain relative to the birth configuration,
  F_b^-T (E - E_b) F_b^-1, the stress increment has a relative error of first order in the birth strain and,
  through the material axes, in the birth rotation for the z-anisotropic constituents only (bump/underfill
  transverse moduli, the decoupled transverse terms), which carry little load. Measured birth strains
  (largest principal |E_b| over the points of the born groups): PI at 120 C 2.9e-3; mould, dies and bump
  layers at 125 C 5.4e-4 (EL) / 4.1e-4 (VE); SiO2 and Cu 0 (born on the flat wafer).
- **Viscoelastic**: 05's recursion on the in-plane components of E - E_b - E_th and on S, same coefficients;
  120 steps per 3-h cooling, 6 per heating.
- **Newton**: residual S : sym(F^T grad v); tangent = material part (C acting on sym(F^T grad du), the
  state-independent effective tangent per point precomputed per step) + geometric part S : (grad du^T grad dv),
  **reassembled at every iteration** (a chord variant was tried and failed at the first step; not used).
  SuperLU, or CG preconditioned with a stale factorisation (refactored when CG needs more than 12
  iterations). Convergence: maximum increment on the active dofs <= 1e-9 mm. A linear predictor along the ramp
  and step halving on failure (never triggered). EL: temperature substeps <= 10 C.
- **Stability**: LDL^T inertia of the tangent (SuperLU, symmetric permutation) at every EL substep, every
  5th VE step and every record; lowest three eigenvalues of K phi = lambda M phi (unit-density L2 mass, active
  dofs only) at every record.
- **Measures**: W = max - min of u_z over the nodes of the outer face of carrier 1, signed by edge - centre;
  profiles along y = 0 and x = y; K2/K1 from a quadratic fit over r <= 75 mm; largest |E_ij| and principal strain
  over active points.
- **Symmetry**: the quarter holds the bowl and the cos 2 theta cylinder mode (even about x and y). Modes odd
  about an axis are not represented; 07's full wafer with a 1-µm imperfection found no bifurcation.

## 3. Protocol, amendment, and what was known

The protocol was hashed before the nonlinear code existed. After it: **a debugging run (n = 4, EL, first
version of the tangent) printed W = 0.158215 / 1.335283 / 0.947699** before the verification ladder; two n = 8
timing runs were started next (EL: 0.158187 / 1.333441 / 0.946262, kept as the mesh-study level; VE: discarded,
section 9). So the n = 8 EL values were seen before the ladder was complete; nothing in the model was changed
after seeing them. Amendment A1 (the author, 18:56, after the EL peaks were measured): the per-solve budget rises from
12 to 16 GB for the two n = 24 runs only. The author's run limits of 18:30 (up to 6 workers, 36 GB summed estimates,
free memory >= 30 %, guard cap 44 GB) replaced the brief's parallel rule for the rest of the queue; these are not
in the protocol and do not affect any result.

## 4. Verification ladder

| Check | Result | Pass? |
|---|---|---|
| 1 Tangent by central finite differences (n = 4, random smooth state with strains to 3.5e-2, random birth fields, thermal strain, VE factors and history) | best relative error 5.8e-11 (EL and VE; h = 1e-3 ... 1e-6; the error grows as h shrinks, i.e. roundoff); asymmetry 1.5e-16 | pass (<= 1e-6) |
| 2 Newton convergence, one large step 125 -> 25 C (EL, n = 8) | increments 5.0e-2, 1.8, 4.8e-2, 1.6e-1, 1.3e-2, 1.1e-3, 1.0e-6, 6.0e-12, 1.6e-13; exponents log\|d_k+1\|/log\|d_k\| over the last iterations before the tolerance 2.01, 1.87, then 1.14 at the roundoff floor | pass (>= 1.8) |
| 3 Small-load limit, CTEs x 1e-3, n = 8, against 05's linear solver at the same mesh and CTEs | EL step 1/2/3: +2.1e-7 / +7.0e-5 / +3.9e-5; VE: -6.6e-8 / +5.6e-5 / +2.9e-5 | pass (<= 1e-3) |
| 4 Free Si disc with a 5-µm film, bifurcation e_bar_cr (first negative pivot, 14 bisections), 07's plate 1.474, Ritz 1.479, Masters-Salamon / Freund 1.381 | n = 8 (13 k dofs) 1.4736, n = 12 (30 k) 1.4721, n = 16 (53 k) 1.4716: -0.03 / -0.13 / -0.16 % from the plate, -0.37 / -0.46 / -0.50 % from Ritz, +6.7 / +6.6 / +6.6 % from M-S / Freund; the lowest eigenvalue just below is 5e-10 / 1e-8 / 4e-9 | pass (<= 2 %) |
| 5 EL substep 5 C against 10 C (n = 8) | 2e-12 | |
| 5 Through-thickness, mould rows doubled, n = 12, EL | -4.2e-6 (step 2), -9.1e-6 (step 3) | |
| 5 VE 240 against 120 steps per cooling (n = 12) | +2.7e-5 / +6.6e-5 / +5.7e-5 (steps 1-3) | |
| 5 Through-thickness, mould rows doubled, n = 12, VE | -4.7e-6 (step 2), -1.0e-5 (step 3) | |
| 5 Mesh study | section 5 | |
| 6 w/t | 0.199 / 1.031 / 0.907 (EL), 0.161 / 0.920 / 0.814 (VE), steps 1-3: outside the small-deflection range at steps 2 and 3 | |
| 7 Rigid rotation by 0.35 rad: max \|E\|; uniaxial stretch 1.02 against the closed form | max \|E\| **2.7e-12** (limit 1e-12), max \|S\| 9.4e-9 MPa; stretch stress error 1.1e-14 | **rotation limit missed**, stretch passes |

Item 7: the rotation field is exact in Q2, so 2.7e-12 is roundoff (nodal values up to 150 mm differentiated over
a 5-µm film element: 150 / 0.005 x 1.1e-16 = 3.3e-12); the stress it produces is 1e-11 of the working stresses.
Reported as a miss of the literal protocol limit, not as a pass. Item 2: the exponents of the other steps are
1.5-2.4 (solution error limited by the conditioning of the micrometre film rows); the protocol names the
125 -> 25 C step, which meets 1.8.

## 5. Comparison with 07's plate (n = 16; `results/08/summary.json`, `summary.txt`)

W in mm, + = crying face with carrier 1 on top. The agreement rule is |W_plate / W_solid - 1| <= 1 %.

| | step 1 | step 2 | step 3 |
|---|---|---|---|
| **VE** solid n = 16 | 0.127494 | 1.190054 | 0.849391 |
| VE plate (07) | 0.127951 | 1.192260 | 0.850708 |
| plate / solid - 1 | +0.358 % | +0.185 % | +0.155 % |
| mesh error (\|W16 - W12\|; \|W24 - W16\|) | 1.0e-6; 6.2e-7 | 3.8e-4; 4.5e-4 | 1.6e-4; 2.1e-4 |
| rule, robust to the mesh error | agrees, robust | agrees, robust | agrees, robust |
| **EL** solid n = 16 | 0.158179 | 1.334183 | 0.946496 |
| EL plate (07) | 0.158654 | 1.337052 | 0.948244 |
| plate / solid - 1 | +0.300 % | +0.215 % | +0.185 % |
| mesh error (Richardson, n = 12, 16, 24) | 2.1e-6 | 1.8e-3 | 7.7e-3 |
| rule, robust to the mesh error | agrees, robust | agrees, robust | agrees, **not robust** |

**Verdict (protocol): the plate is confirmed in full** (VE and EL agree at all three steps on n = 16).

Mesh study (W in mm; solid peak RSS in section 8):

| n (free dofs) | EL step 1 | EL step 2 | EL step 3 | VE step 1 | VE step 2 | VE step 3 |
|---|---|---|---|---|---|---|
| 8 (16 226) | 0.158187 | 1.333441 | 0.946262 | not run | | |
| 12 (37 304) | 0.158181 | 1.333800 | 0.946343 | 0.127495 | 1.189670 | 0.849233 |
| 16 (67 022) | 0.158179 | 1.334183 | 0.946496 | 0.127494 | 1.190054 | 0.849391 |
| 24 (147 176) | 0.158178 | 1.334610 | 0.946706 | 0.127494 | 1.190499 | 0.849600 |

- The EL sequence is monotone, but its increments do **not decay** (step 2: +3.6e-4, +3.8e-4, +4.3e-4 per level),
  so the observed order is not meaningful (p = 2.2 / 0.68 / 0.07 at steps 1 / 2 / 3) and the Richardson limits
  (0.158177 / 1.33596 / 0.95424) extrapolate a non-asymptotic sequence. 05's linear solids show the same growth with n (step 2:
  1.759091, 1.759287, 1.759595, 1.760063 for n = 8, 12, 16, 24), so it belongs to this mesh family (and the
  max - min measure on the rim nodes), not to the nonlinear code. The VE sequence behaves the same way (step 2:
  1.189670, 1.190054, 1.190499 for n = 12, 16, 24, increments 3.8e-4 and 4.5e-4). The VE decisions are robust
  with either difference. The honest mesh error of W_solid at n = 16 is
  therefore the plain differences: 4e-4 (n = 12 -> 16) to 4e-4 (n = 16 -> 24) at step 2, i.e. 0.03 %; the
  Richardson number (0.13 % at step 2, 0.8 % at step 3) is an upper bound. That is why EL step 3 is marked not robust: a
  W_solid lower by 0.0077 mm would put the plate 1.01 % above it. The decision stays on n = 16.
- **Profiles at step 2** (outer face of carrier 1, centre = 0): maximum |w_plate - w_solid| along x is 2.3 µm (EL)
  and 1.8 µm (VE), along the diagonal 3.3 µm (EL) and 2.5 µm (VE), i.e. 0.15-0.25 % of W. Figure
  `viz/chen-nls-compare.png` (A: W per step, plate against solid, EL and VE, with the measured values; B: w along
  x at step 2; the plate and solid curves are indistinguishable at this scale).
- **Against 05's linear solids** (n = 16): the nonlinear solid is x 0.989 / 0.758 / 0.817 (EL) and
  x 0.993 / 0.797 / 0.845 (VE), the same reductions (-24 / -18 % EL, -20 / -15 % VE after moulding / grinding)
  that 07 found with the plate.
- **Secondary, against the measured 0.160 / 0.887 / 0.620 mm (+-25 % rule of 05):** VE x 0.797 (agrees) /
  x 1.342 / x 1.370; EL x 0.989 (agrees) / x 1.504 / x 1.527. **Against the paper's FE** (VE 0.172 / 1.473 / 1.022;
  EL 0.175 / 2.247 / -): VE x 0.74 / 0.81 / 0.83, EL x 0.90 / 0.59. As in 07, the gap of a factor 1.3-1.4 to the
  measurement after moulding and grinding is not a numerical issue of the plate.

## 6. Stability, strain size and shape

- No negative pivot at any check (EL 41 per run, VE 50 per run, and every record), at every mesh; no step halving.
- Largest principal Green-Lagrange strain at the records: 3.2e-3 (EL, VE; n = 24: 3.4e-3). St Venant-Kirchhoff
  is adequate by the protocol's limit of 0.02.
- **K2/K1 (quadratic fit over r <= 75 mm)**, corrected 2026-11-28 (`results/08-diag-shape.md` section 1):
  **1.000 at every record of every run**, fitted over the full disc (the quarter mirrored by its symmetry
  planes) as 07 fits. The first version fitted over the quarter's nodes only and reported step 1 0.998 / 0.999
  (EL / VE), step 2 0.960 / 0.967 and step 3 0.971 / 0.976 at n = 16, read as "a bowl with a few percent of the
  cylinder mode". That was wrong: on x, y >= 0 the xy term absorbs the r^4 part of the round bowl (Kxx = Kyy
  exactly, axes at 45 deg). Model S is exactly mirror-symmetric under x <-> y, so it has no cos 2 theta content
  without a bifurcation. Far from the measured oval (K2/K1 about 0.42); 07's section 6 stands.
- **Lowest tangent eigenvalues** (K phi = lambda M phi, unit density, active dofs; EL, n = 16): step 1 0.263,
  step 2 **3.1e-4** (second 5.2e-4, third 7.4e-3), step 3 0.230; VE the same pattern. The first version left the
  0.23-0.28 at steps 1 and 3 unexplained. **Explained 2026-11-28** (`results/08-diag-shape.md` sections 2-4):
  - The routine kept only the dofs with mass, which fixed the unborn (step 1) or removed (step 3) mould nodes
    at zero. Their 1e-6 residual stiffness then acted as a spring bed under the whole wafer, adding about 0.27
    to every eigenvalue.
  - With those dofs free and massless (n = 8), the lowest eigenvalues are 2.0e-4 (step 1) and 3.4e-4 (step 3);
    step 2 is unchanged.
  - 07's "lowest (cos 2 theta) eigenvalue" is the tilt pair that its centre clamp creates, not cos 2 theta.
  - Like for like, the solid's round and cos 2 theta eigenvalues agree with the plate's to 0.2-2.6 % at every
    record.

  The negative-pivot count, computed on the full tangent, never involved this masking and stays the stability
  result.

## 7. What it means for 07

- The plate is a good model of the nonlinear solid for W at these loads (w/t up to 1.03): 0.2-0.4 % at the
  reporting mesh, 3 µm along profiles, so **07's W values, the 20 % / 15 % nonlinearity effect, and its
  section 7 stand**, and the plate can carry later studies (cure shrinkage, supports) at 0.2-0.4 % in W.
  The plate is slightly above the solid at every step.
- Shape, corrected 2026-11-28: for the modes the quarter solid represents (even about both axes), the solid
  confirms the plate in K2/K1 and in the round and cos 2 theta eigenvalues. Modes odd about an axis (tilt,
  sin 2 theta) are not checked; a later study that depends on them needs a full-wafer solid.
- **Decided by the author (2026-11-28):** the K2/K1 difference and the eigenvalue anomaly of section 6 are investigated
  before any study of the wafer's shape relies on the plate. **Done the same day** (`results/08-diag-shape.md`):
  both were artefacts of the measurement, as section 6 now says. W is not affected.
- The disc bifurcation of the 3-D solid, 1.4716-1.4736, agrees with the plate's 1.474 to 0.2 % and with Ritz to
  0.5 %; the 7 % distance to Masters-Salamon / Freund is the same as in 07.

## 8. Memory and time

Per-process peak RSS (`/usr/bin/time -l`, `results/08/runs/<tag>.time`, one process each; up to five ran at
once, so wall times are inflated by contention):

| Run | free dofs | peak RSS | wall | Newton iterations / steps |
|---|---|---|---|---|
| EL n = 8 | 16 226 | 1.15 GB | 418 s | 181 / 41 |
| EL n = 12 | 37 304 | 2.86 GB | 1 006 s | 181 / 41 |
| EL n = 16 | 67 022 | 5.61 GB | 1 865 s | 181 / 41 |
| EL n = 24 | 147 176 | 14.66 GB | 4 604 s | 181 / 41 |
| EL n = 12, mould rows doubled | 54 951 dofs | 4.99 GB | 1 755 s | 181 / 41 |
| EL n = 8, substep 5 C | 16 226 | 1.15 GB | 720 s | 323 / 79 |
| VE n = 12 | 37 304 | 2.89 GB | 3 746 s | 733 / 253 |
| VE n = 16 | 67 022 | 5.29 GB | 6 920 s | 733 / 253 |
| VE n = 12, 240 steps per cooling | 37 304 | 2.88 GB | 6 594 s | 1 252 / 493 |
| VE n = 24 | 147 176 | 15.08 GB | 15 124 s | 733 / 253 |
| VE n = 12, mould rows doubled | 54 951 dofs | 5.23 GB | 5 784 s | 733 / 253 |

Assembly of the tangent is 72-88 % of the time (VE n = 16: assembly 6 019 s, factorisation 77 s, solves 264 s,
residual and stress 424 s, stability checks 156 s), so a nonlinear solve costs about 64x (EL) and 22x (VE) the
linear solve of 05 (29 s EL, 316 s VE at n = 16). Estimates against measurement: EL n = 16 5.61 GB against
4.5 estimated (+25 %, inside the 30 % rule); EL n = 24 14.66 against 13-14.5 estimated (A1 budget 16 GB);
EL n = 12 2.86 against 3.0; VE n = 24 15.08 against 14.5 estimated (A1 budget 16 GB); VE n = 12 with doubled
mould rows 5.23 against 5.7. The `.time` and `.log` files of S-el-n12 and S-el-n16 were overwritten by an
accidental duplicate start (section 9); their peaks above are from `results/08/runs/queue.log`.
Memory guard: no kill. Free memory stayed at 70-86 %.

## 9. Limits, defects and what was not done

- **Defect found and fixed: sign of the viscoelastic history stress.** The first VE run (n = 8) gave step 1 =
  0.1741 mm against 05's 0.1284; the history stress had been subtracted instead of added in the residual (05
  puts it on the right-hand side, so it adds to S). Found at 17:28 from this step-1 comparison, before any VE
  result was used; the two VE runs started with it (n = 12, 16) were stopped, the files kept as
  `results/08/runs/bug-histsign-S-ve-n8.*`, and all VE runs reported here were started after the fix
  (17:31). The tangent check was repeated afterwards (unchanged: it does not depend on the sign).
- **Protocol misses**: the rigid-rotation limit (section 4); the order-of-convergence criterion is met only on
  the step the protocol names; EL step 3 mesh decision not robust (section 5).
- **Scheduler incident (mine)**: after restarting my queue runner at 19:27 it started S-el-n12 and S-el-n16
  again because their queue lines were not marked; I killed both within 30 s. Their result files (.json, .npz)
  were untouched; the .log and .time files were overwritten.
- **Figure**: matplotlib is not installed in this environment (nothing may be installed), so
  `scripts/chen_nls_fig.py` writes the figure as SVG and rasterises it with the system `rsvg-convert`
  (`viz/chen-nls-compare.svg`, `.png`). Looked at before reporting: the numbers on it match the tables.
- **Finished after the first version**: VE n = 24 (`S-ve-n24`, started 19:27 by the main session under A1, done
  23:39, 15 124 s, 15.08 GB) and the VE through-thickness check (`C-ve-n12-z2`, done 21:57). Neither has a negative
  pivot or a step halving, and the largest principal strain is 3.4e-3. The main session reran
  `scripts/chen_nls_compare.py` and filled in the cells; the VE rows stay robust and the verdict is unchanged.
- **Failed or stopped attempts not listed above** (all in `queue.log`): the first `verify-disc-n8` exited with
  rc = 1 and was rerun; two n = 8 timing runs (`t-el-n8-newton`, `t-el-n8-lag`) were stopped and nothing from
  them is kept.
- **Limits that carry over from 05 and 07**: homogenised dies (curvature 5-7 % low against resolved dies),
  constant-nu relaxation, f_Cu = 0.30 and the stress-free temperatures of SiO2, Cu and the carrier assumed, no
  cure shrinkage, no Cu plasticity, free wafer without gravity or supports; the single measured wafer has no
  stated uncertainty. The solid only represents modes even about both symmetry planes.
- **Not done**: gravity and supports in the solid; full-wafer solid (odd modes); the oval of Fig. 10c; the
  any tuning. (The eigenvalue anomaly of section 6, listed here in the first version, was resolved on
  2026-11-28: `results/08-diag-shape.md`.)
- **Proposed amendment (declined by the author, 2026-11-28)**: for mesh families whose W sequence is monotone but not
  asymptotic (EL here), define the mesh error as the largest difference between consecutive levels instead of the
  Richardson distance; it would not change any decision above (EL step 3 would become robust). Declined on the main
  session's recommendation: it would only relabel EL step 3 after the results are known, and the verdict does not
  depend on it. The mesh error stays as the hashed protocol defines it, and EL step 3 stays **not robust**.

## Files

- `results/08-diag-shape.md` (2026-11-28 diagnosis of the shape quantities), `scripts/chen_nls_diag.py`,
  `scripts/chen_nls_diag_plate.py`, `results/08/diag/`.
- `results/08-protocol.md`, `results/08/protocol.sha256`; `results/08-amendment-A1.md`, `results/08/amendment-A1.sha256`
  (main session); `results/08/runplan.md`, `results/08/queue.txt`, `results/08/memguard.log`.
- `scripts/chen_nls_core.py` (model S, solver, stability), `scripts/chen_nls_run.py` (one run ->
  `results/08/runs/<tag>.json`, `.npz` with fields and face profiles of every record, `.log`, `.time`),
  `scripts/chen_nls_exec.sh` (logging wrapper), `scripts/chen_nls_sched.py` (queue runner),
  `scripts/chen_nls_verify.py` (tangent, rigid / uniaxial, convergence, disc) -> `results/08/verify-*.json`,
  `scripts/chen_nls_compare.py` -> `results/08/summary.json`, `summary.txt`, `scripts/chen_nls_fig.py` ->
  `viz/chen-nls-compare.png`.
- `results/08/runs/queue.log`: one line per start and finish of every run, including the stopped and discarded ones;
  `S-*` mesh study, `C-*` checks, `L-*` small load, `smoke-el-n4*` first debugging run, `bug-histsign-*` discarded.

## References

[1] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.
