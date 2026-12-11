# 07: The Chen et al. wafer with geometric nonlinearity, gravity and support

Re-run 2026-12-11. Apple M5 Max, CPU only, Python 3.12, numpy 2.5.4, scipy 1.18.1 (SuperLU, ARPACK),
Blender 5.3.0. Nothing installed. Public paper only: Chen et al. [1],
CC BY 4.0. **No company data.** 05
(`results/05-chen2022-fowlp.md`) stays the record for the linear staged model P.

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result.**

- **Model.** 05's protocol model P (stack, package map, stress-free temperatures, staged history,
  grinding) as a laminated plate of the full 300-mm wafer with von Kármán kinematics: C1
  Bogner–Fox–Schmit elements from the Hu agent's verified code (imported, not edited), the circle by
  cut-cell integration, elastic and **viscoelastic EMC and PI carried exactly into the plate** (05's
  recursive Prony/WLF update integrated through the thickness), Newton with a stability check at every
  step, a 1-µm symmetry-breaking imperfection. Own numpy/scipy code (warp.fem has no C1 element).
  Protocol `results/07-protocol.md` hashed before any comparison run.
- **Verification.** (a) Small-load limit equals the linear plate to ≤ 7e-5. (b) The linear plate
  reproduces 05's 3-D solids to ≤ 1e-3 at every step, elastic and viscoelastic. (c) A free Si disc with a
  mismatched film bifurcates at ē = 1.474 against the published 1.479 (Ritz, US 6,781,702 B2 [2] eq. 48) and
  1.381 (Masters–Salamon / Freund, eq. 50): 0.3 % and 6.7 %; mesh-independent to 2e-3. (d) Mesh h = 15 to
  5 mm within 1.3e-3 (elastic; viscoelastic h = 15 to 7.5 mm within 1.4e-3); time steps 2.6e-4; contact penalty × 10 ≤ 6e-4 (5.5e-3 on the chuck at step 1).
- **No bifurcation.** The wafer stays a bowl at every step (K2/K1 = 0.999; no negative pivot; the
  lowest eigenvalue rises from step 1 to step 2 as the bowl stiffens). The measured oval of Fig. 10c
  (K2/K1 ≈ 0.42, read from the figure) is **not reproduced**. *Correction, 2026-11-28: "the lowest
  eigenvalue" is the tilt pair created by the centre clamp, not a bending mode; see the note in section 5.*
- **W (mm) against 0.160 / 0.887 / 0.620 measured, viscoelastic, h = 7.5:**
  - 05 linear: 0.128 / 1.493 / 1.006 (× 0.80 / 1.68 / 1.62);
  - **free, nonlinear: 0.128 / 1.192 / 0.851** (× 0.80 / 1.34 / 1.37): −20 % and −15 % against linear
    after moulding and grinding; 43 % / 35 % of the log gap closed;
  - gravity on assumed supports (carrier 1 on top as the paper states for step 1): chuck 0.023 / 1.153 /
    0.797, three pins 0.128 / 1.209 / 0.861, chuck with the wafer turned over 0.036 / 1.132 / 0.769
    (the only value within ±25 %: step 3, × 1.24);
  - elastic, free: 0.159 / 1.337 / 0.948 (05 linear 0.160 / 1.760 / 1.159; × 1.51 / 1.53).
- **Verdict (protocol): neither explains the gap.** Geometric nonlinearity is the larger effect (it
  moves the moulding warpage more than viscoelasticity does; together they bring the model from 1.98× to
  1.34×). Gravity and support change the moulded wafer by −10 % to +2 %, but flatten the thin wafer of
  step 1 by a factor 3–5.5 on a chuck; the measured step 1 matches the free wafer or three pins. A factor
  1.3–1.4 remains after moulding and grinding, in inputs the paper does not give.
- **Peak memory** 6.52 GB per solve (elastic, h = 5); 3.4–3.8 GB at the reporting mesh; the re-run ran
  up to three solves at a time.
- **Not done:** the real measurement set-up (not in the paper; all supports assumed); a 3-D nonlinear
  solid check; the oval of Fig. 10c (no anisotropy in the paper's inputs); cure shrinkage and Cu
  plasticity; the solve in Warp (no C1 element).
- **Visuals:** `viz/chen-nl-still.png`, `viz/chen-nl-process.mp4` (frames checked).

## 1. Question

05's staged 3-D FEM with linear kinematics put the wafer at 1.493 / 1.006 mm (viscoelastic) and
1.760 / 1.159 mm (elastic) after moulding / grinding, against 0.887 / 0.620 mm measured, at w/t ≈ 1,
far outside the small-deflection range. Open: how much of the remaining factor 1.6–1.7 does geometric
nonlinearity explain, how much gravity on the support used at measurement, and does the wafer
bifurcate towards a cylinder-like shape (the measured map of Fig. 10c is oval)?

**What the paper says about the measurement.** Step 1: "The T-MAP measuring instrument of the Fogale
Nanotech Company was used for the experimental measurement. The top side was carrier 1" (sec. 3.3).
Steps 2 and 3: no instrument, support, orientation, temperature or sample count. No support is
described for any step, and no densities are given. So every support case below is **assumed**.

## 2. Model NL (`scripts/chen_nl_plate.py`, `scripts/chen_nl_run.py`)

**Solver path: numpy/scipy with an own Newton solver, not Warp**, as 06: a Kirchhoff plate needs C1
continuity of w, which warp.fem does not offer. The plate is checked against 05's warp.fem solids (§4).

- **Reused, not edited** (`scripts/hu_nl_plate.py`, the Hu agent's verified code, imported): the
  Bogner–Fox–Schmit C1 rectangles (bicubic Hermite u, v, w; 12 dofs per node), Gauss points, von
  Kármán strains ε⁰ = sym ∇u + ½ ∇w ⊗ ∇w, curvatures κ = −∇∇w, B matrices, sparse assembly and
  boundary handling, the Newton/inertia/eigenvalue logic (copied into `Model` and adapted).
- **Changed here**, and why:
  - **Circular wafer** on the square grid [−R, R]² by **cut-cell integration** (6 × 6 Gauss points
    per cell; a point is inside if r ≤ 150 mm; points outside carry 1e-6 of the stiffness and no load
    or mass; cells with no inside point carry nothing and their nodes are fixed). A first version kept
    the 1e-6 material in cells entirely outside and fixed their outer nodes; that tied the free rim to
    fixed nodes and made the small-load curvature 12 % low at h = 7.5 mm. Found by the small-load check
    of (c) and removed before the protocol.
  - **Model P of 05 in plate form**: per birth group and material the A/B/D matrices about z = 0 (the
    outer face of carrier 1) of 05's stack, with 05's iso-strain mixing; each Gauss point is
    populated or EMC rim by the Fig. 7 package map (05 used the area fraction per element); thermal
    strain per material (EMC switches CTE at Tg); groups born stress-free in the plate's state at birth
    (von Kármán strains and curvatures at birth); grinding by removal; 05's event list (`history_P`).
  - **Viscoelastic EMC and PI in the plate**, 05's recursive Prony/WLF update integrated through the
    thickness: per Gauss point and Prony term the resultants of the history stress
    Hᵢ = [∫qᵢ dz; ∫qᵢ z dz] obey Hᵢ ← e^(−Δξ/τᵢ) Hᵢ + (Eᵢ/E₀) gᵢ C_m Δẽ, with C_m the A/B/D of that
    material's layers at E₀ and ẽ the generalised mechanical strain; resultant S = r C_m ẽ + S_hist.
    Exact under 05's assumptions (constant ν, linear in the strain history).
  - **Supports** (assumed) with gravity at the 25 °C state of each step: flat chuck (unilateral penalty
    contact over the disc), three pins (bilateral springs at arbitrary points through the Hermite
    basis), and weak springs (1e-4 N/mm) on the rigid w modes for the chuck cases, whose largest force
    at equilibrium is reported (≤ 1e-5 N against a wafer weight of about 2 N).
  - **Measures** for a disc: W = max − min over all inside Gauss points, 720 rim points and the centre,
    signed by rim mean − centre (05's definition); principal curvatures from a quadratic fit over
    r ≤ 75 mm.
- **Imperfection**: a stress-free initial shape breaking every symmetry, amplitude 1 µm; full wafer.
- **Stepping**: elastic, Newton per temperature substep ≤ 5 °C (halved on failure); viscoelastic, the
  time steps of the protocol (60 per 3-h cooling, 6 per heating), halved on failure.
- **Stability**: inertia of the tangent at every converged substep (elastic) or every 5th step (VE)
  and at every record, three lowest eigenvalues of K φ = λ M φ at every record; on a negative pivot the
  state is perturbed along the lowest eigenvector and the stable neighbour of lower energy is kept.

## 3. Protocol

`results/07-protocol.md`, SHA-256 `7d377e1f…3200ef` (`results/07/protocol.sha256`, hash without the written date), written
before any von Kármán run along P's history. It fixes model NL (05's model P unchanged: stack,
stress-free temperatures, history), the imperfection, the supports, the densities, the penalties, W as
05 defines it, the shape measure (K2/K1, and Fig. 10c's 0.42 read before the protocol), the gap
fraction f = ln(W_lin/W)/ln(W_lin/W_meas), the ±25 % agreement rule and the verdict rule (primary on
VE at h = 7.5: nonlinearity explains the gap if the free case agrees at steps 2 and 3; support/gravity
if a support case does and the free case does not; neither otherwise). It records what was known: the
disc verification, the linear-plate check at h = 15, and a hand estimate that step 2 lies below
bifurcation.

## 4. Verification

### 4.1 (c) Bifurcation of a free circular disc against the published closed forms (`scripts/chen_nl_verify.py`)

**Source opened and quoted:** US patent 6,781,702 B2 [2], section "Thin Films on
Circular Substrates", text at patents.google.com/patent/US6781702B2 and the equation images
`US06781702-20040824-M00038/39/40.png` (patentimages.storage.googleapis.com), read 2026-12-11:

- "A circular substrate of radius R and thickness h with a thin film deposited on it (hf<<h) can also be
  analyzed using the results of Section 3.1 with L² = πR²."
- eq. (47) "K̄cr = Kcr R²/(4h) = 0.8717 √(1 − ν)"; eq. (48) "|ē|cr = |e|cr 3R² hf Ef/(2h³ E) =
  1.7435 √(1 − ν)" (Rayleigh–Ritz with uniform curvature);
- "Equations (47) and (48) are close to the results of Masters and Salomon in Int. J. Solids and
  Struct., volume 32, page 473 (1995) and Freund in J. Mech. Phys. Solids, volume 48, page 1159 (2000):
  Rcr = Kcr R²/(4h) = 1/√(1 + ν), (49) |ē|cr = 2/(1 + ν)^(3/2). (50)";
- "At |e|=|e|cr, Kcr=0.5KStoney/(1+v)."

The journal papers themselves were not opened. Case: Si disc, R = 150 mm, h = 0.775 mm, ν = 0.28, a
5-µm film of the same material with an equibiaxial eigenstrain e; perfect plate; bifurcation where the
tangent first has a negative pivot (it gains two at once: the cos 2θ mode of a disc is double), 14
bisections.

| h (mm), free dofs, peak RSS | ē_cr | K̄_cr, centre (r ≤ 15 mm) | K̄_cr, mean (2 W/R²) | K_cr / K_Stoney, centre |
|---|---|---|---|---|
| 15, 4 620, 0.42 GB | 1.4740 | 0.6029 | 0.8301 | 0.4175 |
| 10, 9 804, 0.83 GB | 1.4765 | 0.6040 | 0.8321 | 0.4176 |
| 7.5, 16 860, 1.96 GB | 1.4744 | 0.6034 | 0.8307 | 0.4177 |
| 5, 36 492, 4.92 GB | 1.4737 | 0.6031 | 0.8302 | 0.4177 |
| **published** | Ritz (48) **1.479**; M–S / Freund (50) **1.381** | Ritz (47) 0.740 | M–S / Freund (49) 0.884 | "0.5/(1 + ν)" = **0.391** |

- **The bifurcation load agrees with the Ritz result to 0.3 % and lies 6.7 % above the Masters–Salamon /
  Freund value** the patent calls close to it; the two published values themselves differ by 7 %.
- At bifurcation the curvature is not uniform (centre 0.60, mean 0.83 in K̄), as the large-deflection
  theory says; the mean curvature is 6 % below eq. (49), the centre curvature over the Stoney value 7 %
  above the patent's "0.5/(1 + ν)".
- Mesh-independent to 2e-3 from h = 15 to 5 mm; small-load curvature equals laminate theory
  (0.0271 against 0.02708). This check found the cut-cell defect described in §2 before the protocol.

### 4.2 (a) Small-load limit and (b) the linear plate against 05's solids

| Check | step 1 | step 2 | step 3 |
|---|---|---|---|
| (a) EL, CTEs × 1e-3, W/1e-3 against the linear plate (h = 10) | 0.15998 / 0.15998 (1.00000) | 1.75873 / 1.75861 (1.00007) | 1.15809 / 1.15804 (1.00004) |
| (a) VE, the same | 0.12842 / 0.12842 (1.00000) | 1.49143 / 1.49135 (1.00006) | 1.00500 / 1.00497 (1.00003) |
| (b) EL linear plate (h = 7.5) against 05's solids (n = 16) | 0.16000 / 0.15998 | 1.7613 / 1.7596 (+9.4e-4) | 1.1596 / 1.1587 (+7.5e-4) |
| (b) VE, the same | 0.12843 / 0.12844 (−1.1e-4) | 1.4937 / 1.4927 (+6.3e-4) | 1.0062 / 1.0058 (+4.2e-4) |

**(a)** Without load the von Kármán plate is the linear plate (≤ 7e-5 at the same mesh). **(b)** The
plate reduction of 05's 3-D model changes W by ≤ 1e-3 at every step, elastic and viscoelastic: the
free-edge and transverse effects a plate cannot carry, and 05's per-element against this per-Gauss-point
package map, together amount to less than 0.1 %. So the differences in §5 come from the von Kármán terms
and the supports, not from the change of model. (A first small-load run of the original session kept the
1-µm imperfection, which dominates at CTE × 1e-3; it was set aside and is not re-run: not re-run in the
re-run of 2026-12-11, set aside in the original report and not part of any table.)

### 4.3 (d) Mesh and time steps

Free wafer, W (mm), principal-curvature ratio after moulding, peak RSS, wall time:

| h (mm), free dofs | EL step 2 | EL step 3 | VE step 2 | VE step 3 | K2/K1 step 2 | peak RSS EL / VE | wall EL / VE |
|---|---|---|---|---|---|---|---|
| 15, 4 620 | 1.33647 | 0.94795 | 1.19176 | 0.85044 | 0.999 | 0.61 / 0.84 GB | 49 / 47 s |
| 10, 9 804 | 1.33535 | 0.94722 | 1.19061 | 0.84985 | 0.999 | 1.77 / 1.56 GB | 218 / 120 s |
| **7.5**, 16 860 | **1.33705** | **0.94824** | **1.19226** | **0.85071** | 0.999 | 3.37 / 3.83 GB | 463 / 473 s |
| 5, 36 492 | 1.33542 | 0.94725 | – | – | 0.999 | 6.52 GB / – | 693 s / – |

Step 1 is 0.15865 (EL) and 0.12795 mm (VE) at every level. W moves by at most 1.3e-3 over the four elastic levels and 1.4e-3 over the three viscoelastic ones (VE step 2, 1.19061 to 1.19226), and
not monotonically (the cut circle meets each grid differently), so no Richardson estimate is given; the
reporting mesh is within 1.4e-3 of every other level (corrected 2026-11-29 from 1.3e-3, which holds for the elastic columns only). (The h = 10 and 7.5 runs with supports carry the
support solves too, hence their longer wall times.) **Time steps** (VE, h = 10): 120 instead of 60 steps
per cooling change W by +1.0e-4 / +2.6e-4 / +2.3e-4 (steps 1–3). **Penalties** × 10 (h = 10, EL): the
pin results do not change (statically determinate support); the chuck results change by ≤ 6e-4 except
step 1 on the chuck, −5.5e-3 (0.0546 mm: the thin, nearly flattened wafer lying on the chuck feels the
contact stiffness most); reported, not used to change anything.

## 5. Cases and comparison (h = 7.5 mm, `results/07/summary.txt`)

W in mm, + = crying face with carrier 1 on top; × = ratio to the measured value; f = gap fraction
(share of the log gap between 05's linear value and the measurement that the case closes; at step 1
05's linear value already equals the measurement, so f is not meaningful there). Supports with gravity
(carrier 1 on top unless "flip"; all assumed).

**Viscoelastic (primary):**

| Case | Step 1 (0.160) | Step 2 (0.887) | Step 3 (0.620) |
|---|---|---|---|
| 05 linear, solids | 0.1284 (× 0.80) | 1.4927 (× 1.68) | 1.0058 (× 1.62) |
| **free** | **0.1280 (× 0.80) agrees** | **1.1923 (× 1.34), f 0.43** | **0.8507 (× 1.37), f 0.35** |
| chuck | 0.0233 (× 0.15) | 1.1530 (× 1.30), f 0.50 | 0.7972 (× 1.29), f 0.48 |
| pins, r 142.5 mm | 0.1280 (× 0.80) agrees | 1.2093 (× 1.36), f 0.41 | 0.8613 (× 1.39), f 0.32 |
| chuck, flipped | 0.0356 (× 0.22) | 1.1324 (× 1.28), f 0.53 | **0.7692 (× 1.24) agrees**, f 0.55 |
| paper's VE FE | 0.172 | 1.473 | 1.022 |

**Elastic:**

| Case | Step 1 | Step 2 | Step 3 |
|---|---|---|---|
| 05 linear, solids | 0.1600 (× 1.00) | 1.7596 (× 1.98) | 1.1587 (× 1.87) |
| **free** | **0.1587 (× 0.99) agrees** | **1.3371 (× 1.51), f 0.40** | **0.9482 (× 1.53), f 0.32** |
| chuck | 0.0546 (× 0.34) | 1.3017 (× 1.47), f 0.44 | 0.8989 (× 1.45), f 0.41 |
| pins | 0.1289 (× 0.81) agrees | 1.3620 (× 1.54), f 0.37 | 0.9651 (× 1.56), f 0.29 |
| chuck, flipped | 0.0536 (× 0.33) | 1.2824 (× 1.45), f 0.46 | 0.8725 (× 1.41), f 0.45 |
| paper's elastic FE | 0.175 | 2.247 | – |

- **Verdict (protocol): neither nonlinearity nor support/gravity explains the gap.** No case agrees at
  both steps 2 and 3. The free viscoelastic wafer is 1.34× / 1.37× the measurement after moulding /
  grinding; the closest case (chuck, flipped) is 1.28× / 1.24× (it agrees at step 3 only).
- **Geometric nonlinearity is a large part of the gap:** it lowers the moulding warpage by 20 % (VE,
  1.493 → 1.192) and 24 % (elastic), the grinding warpage by 15 % / 18 %, and closes 43 % / 35 % of
  the log gap (VE). It does not change step 1 (w/t 0.16): −0.3 % (VE), −0.8 % (elastic).
- **Gravity on the assumed supports changes little after moulding and grinding** (−10 % to +2 % around the free
  value; the curved, stiffened wafer carries its 2 N weight on its rim ring or three pins), but it
  dominates the thin wafer of step 1: lying on a chuck, the 0.13–0.16 mm bowl of the 0.794-mm wafer is
  flattened to 0.02–0.05 mm. The measured 0.160 mm at step 1 is matched by the free wafer and by the
  three-pin support, not by a wafer lying flat on a chuck.
- **Bifurcation: none.** Every state is stable (no negative pivot anywhere on the path or under any
  support), and the lowest eigenvalue (the double cos 2θ mode) rises from 4.7e-5 at step 1 to 1.1e-4
  at step 2: membrane stiffening moves the wafer away from bifurcation. The shape stays a bowl.
  *Correction, 2026-11-28 (`results/08-diag-shape.md` section 3): the double eigenvalue quoted here is not
  the cos 2θ mode.*
  - *It is the tilt pair that `bc_free`'s clamp of w, w_x and w_y at the centre node creates. It is odd
    about an axis and depends on the mesh: 5.75e-5 at h = 15 down to 4.25e-5 at h = 5.*
  - *The cos 2θ pair is the 4th and 5th eigenvalue: 3.19e-4 at step 1, 3.99e-4 at step 2 and 3.49e-4 at
    step 3. It also rises from step 1 to step 2, by ×1.25.*
  - *The stability result (no negative pivot) and "no bifurcation" are unchanged.*

## 6. Shape against Fig. 10c

The measured map after moulding (Fig. 10c), read back to heights through its colour bar
(`scripts/chen_nl_fig10.py`, approximate: 728-px JPEG, display aspect from the map's extent):
principal curvatures 0.088 and 0.037 1/m, **K2/K1 = 0.42**, the larger about 14° from the figure's x
axis; quadratic fit rms 85 µm on an 864-µm range. The model: **K2/K1 = 0.999** at step 2 (free and
every support), K1 = 0.095 1/m (VE, free, centre fit). **The model does not reproduce the oval**:
without bifurcation and with an almost axisymmetric package map (98 packages per quarter, rim of EMC
only), the plate stays a bowl. The measured oval needs an anisotropy the paper's inputs do not contain
(for example an in-plane anisotropic RDL or die layout, a non-uniform cure, or a wafer that is already
past bifurcation in reality, which this model, at its larger warpage, is not). Fig. 8c (step 1) could
not be read reliably by the same method.

## 7. What it means for wafer-level warpage simulation

- **At w/t ≈ 1 a linear warpage model is not adequate for a 300-mm FOWLP wafer.** Geometric
  nonlinearity alone moves the moulding result by 20–24 %, more than the viscoelastic EMC does (15 %);
  the two together bring the model from 1.98× to 1.34× the measurement. The paper's own model and our
  05 model both carry this error.
- **Gravity and the support matter where the wafer is thin and nearly flat** (step 1: a factor 3 to
  5.5 between free and chuck), much less on the thick, curved moulded wafer (−10 % to +2 %; corrected 2026-11-29 from +1 %: three pins give +1.4 % VE and +1.9 % EL at step 2, tables in sec. 5). A measurement report that does not state
  the support leaves the step-1 comparison open by that factor.
- **The remaining factor 1.3–1.4 after moulding and grinding is not a numerical issue** (the plate
  reproduces 05's solids to 1e-3 in the linear limit, the bifurcation check to 0.3–7 %, the mesh to
  1.4e-3), so it lies in the inputs or physics the paper does not give: cure shrinkage (which
  would add warpage in this direction, so it does not help), the EMC's stress-free state and
  relaxation near Tg, the Cu RDL's plasticity, the real measurement conditions.

## 8. Visuals

`scripts/chen_nl_export_render.py nl-ve-h7.5` → `viz/chen-nl-field.npz` (the drawing geometry of 05:
dies, bump/underfill, RDL/PI, mould with the front quadrant cut away; every vertex takes the plate's
Hermite w(x, y) of the viscoelastic free run); `scripts/render_blender_chen.py` with the field, title
and subtitle set by environment variables (05's layout and scales unchanged) → **`viz/chen-nl-still.png`**
(after moulding) and **`viz/chen-nl-process.mp4`** (1920 × 1080, 30 fps, 315 frames, 10.5 s): carrier 1 →
RDL/PI at 120 °C → step 1 → dies, underfill, EMC at 125 °C → step 2 → grinding → step 3.

- Model W and the paper's measured value on the three measured steps; on those frames also the
  central principal-curvature ratio ("중앙부 주곡률비 K2/K1 = 1.00 (1 = 그릇, 0 = 원통)"): the clip shows a
  bowl at every step, no turn towards a cylinder, because there is none (§5).
- Scales stated on every frame (deflection × 20; thickness × 12 for carrier and mould, × 150 for the
  films), carrier 1 drawn below (the paper measures with carrier 1 on top), W's definition and sign;
  during transitions the heading names the stage being moved to.
- Checked before reporting: a pixel scan of all 315 frames finds no surface colour in the legend band
  or in the heading, curvature-ratio and value rows (wafer between rows 255 and 880 of 1080); frames at
  0.3 / 1.0 / 2.5 / 3.5 / 4.3 / 5.6 / 7.6 / 9.5 s read back: the headings match the content in the
  transitions, the measured value is on the three step frames.
- Drawing aids as in 05: the dies at their Fig. 1b positions on the homogenised solution, linear
  interpolation between solved states, ground die backs 10 µm proud of the mould face. Frames are not
  kept (regenerate with `CHEN_FIELD=viz/chen-nl-field.npz blender -b -P scripts/render_blender_chen.py
  -- frames DIR 30` and the title variables).

## 9. Memory and time

Apple M5 Max, CPU; in the re-run a scheduler started up to three solves at a time (4 threads each; the
h = 5 elastic run alone, 6 threads) with free memory ≥ 45 % checked before each start (job list, plan and
event log in `results/rerun-2026-12-11/`: `jobs-07.txt`, `plan.md`, `queue.log`). Every run under
`/usr/bin/time -l` (`results/07/runs/<tag>.time`). Per-solve budget 12 GB; the estimates came from the
stored peaks (EL h = 5: 8.5 GB estimated, 6.52 GB measured).

| Run | free dofs | peak RSS | wall | Newton iterations |
|---|---|---|---|---|
| disc bifurcation check, h = 5 | 36 492 | 4.92 GB | 123 s | |
| EL free + 3 supports × 3 steps, h = 7.5 | 16 860 | 3.37 GB | 463 s | 1 086 |
| VE free + 3 supports × 3 steps, h = 7.5 | 16 860 | 3.83 GB | 473 s | 1 147 |
| EL free, h = 5 | 36 492 | **6.52 GB** | 693 s | 524 |
| VE free, h = 10, 120 steps per cooling | 9 804 | 1.77 GB | 211 s | 1 033 |

All 15 re-run runs along P's history: largest peak 6.52 GB; summed wall time 49 min (plus 3 min for the
four disc checks). The VE plate needs only about
1.1× the elastic memory at h = 7.5 (the Prony history resultants: 25 + 16 terms × 6 per Gauss point). All
runs ended with rc = 0 at the first attempt (`results/rerun-2026-12-11/queue.log`). The stopped first
attempts of the original session (the small-load run with the imperfection left on; the first main
elastic run, whose support solves failed because the pin springs broke the sparse pattern and the chuck
started with a single contact point, fixed before the final runs) are not part of the re-run.

## 10. Limits

- **Plate model**: no free-edge or transverse effects (the plate matches 05's 3-D solids to ≤ 1e-3 in
  the linear limit at every step, §4.2); moderate rotations (von Kármán).
- **Model P's own limits carry over** (05 §10): homogenised dies (the curvature 5–7 % low against
  resolved dies), constant-ν relaxation, elastic Cu stress-free at 25 °C, no cure shrinkage, unstated
  inputs (Cu fraction, SiO₂/Cu stress-free temperatures, heating ramps, the cooling wording).
- **Supports, orientation and densities are assumed**; the paper gives none of them. The measured
  values are single wafers with no stated uncertainty.
- **Viscoelastic time steps**: 60 per cooling here (05: 120); the difference is in §4.3.
- **The shape reading of Fig. 10c is approximate** (JPEG colours, display aspect); Fig. 8c could not
  be read.
- Not done: a 3-D nonlinear solid check (the plate was checked against 05's solids in the linear
  limit only); the paper's carrier-2 debond case with nonlinearity; any tuning to the measurements.

## Files

- `results/07-protocol.md`, `results/07/protocol.sha256`: the protocol, hashed before the comparison runs.
- `scripts/chen_nl_plate.py`: the wafer plate (imports `scripts/hu_nl_plate.py`, not edited), model P in
  plate form, viscoelastic resultant update, staged event path, supports, measures.
- `scripts/chen_nl_run.py`: one run → `results/07/runs/<tag>.json` (+ `.log`, `.time` with peak RSS;
  `.npz` with the states of nl-el-h7.5 and nl-ve-h7.5). `scripts/chen_nl_queue.sh`, the re-run's job
  list, plan and event log (free memory and RSS per run) are in `results/rerun-2026-12-11/`
  (`jobs-07.txt`, `plan.md`, `queue.log`).
- `scripts/chen_nl_verify.py` → `results/07/verify-disc-h{15,10,7.5,5}.{json,log,time}`.
- `scripts/chen_nl_fig10.py` → `results/07/fig-shape.json` (Fig. 10c shape).
- `scripts/chen_nl_summary.py` → `results/07/summary.json`, `results/07/summary.txt`.
- Visuals: `scripts/chen_nl_export_render.py` → `viz/chen-nl-field.npz`; `scripts/render_blender_chen.py`
  (title, subtitle and field file set by environment variables; unchanged defaults for 05) →
  `viz/chen-nl-still.png`, `viz/chen-nl-process.mp4`.
- Set aside in the original report, not used and not re-run (not re-run in the re-run of 2026-12-11; their
  files were removed): the small-load check run with the 1-µm imperfection, a killed small-load run
  (no result), and the support test after the fix at h = 15.

## References

[1] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.

[2] A. Giannakopoulos, S. Suresh, A. J. Rosakis, and I. Blech, "Determining large deformations and stresses of layered and graded structures to include effects of body forces," U.S. Patent 6 781 702 B2, Aug. 24, 2004.
