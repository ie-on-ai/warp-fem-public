# 05: The Chen et al. multi-die FOWLP wafer in warp.fem: staged quarter-wafer model, elastic and viscoelastic, fixed protocol, checks, comparison, sensitivities

Re-run 2026-12-11. Apple M5 Max (18 cores, 64 GB), CPU only, warp-lang 1.19.0, Python 3.12, scipy 1.18.1,
numpy 2.5.4, Blender (Homebrew) for the visuals. Nothing new was installed. Public paper only:
Chen et al. [1], CC BY 4.0 (full text and all 13 figures from Europe PMC, PMC8911451). **No company data.**

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

**Result.**

- **Model.** Quarter 300-mm wafer in warp.fem: mapped O-grid of Q2 hexahedra, four element rows (carrier
  1, films, mould 0–250 µm, mould 250–500 µm), each element integrating its own sub-layers; the Fig. 7
  package map (98 packages per quarter) with the dies, bump/underfill layers (Table 8) and EMC
  homogenised per sub-slab; staged birth on the deformed shape (PI at 120 °C, dies + EMC at 125 °C, the
  paper's process temperatures), grinding by removal. Elastic, then EMC and PI viscoelastic (25- and
  16-term Prony series, the paper's WLF shifts, recursive update). n = 16: 68 013 dofs.
- **Viscoelastic verification** against closed-form Prony responses on a block, through the full FE
  pipeline: relaxation exact to **1.3e-14**; constant-rate cooling (125 → 25 °C in 3 h) second order,
  **1.6e-4 at the 120 steps per cooling used** (3.7e-5 for PI).
- **Checks.** Staged solve against laminate theory ≤ 5.6e-5. Mesh n = 8–32: W moves by < 7e-4 (n = 16 within a
  few 1e-3 of the extrapolated value), through-thickness refinement and Gauss order ≤ 1e-5, time steps 1e-4. Homogenising the dies (Voigt) lowers the
  curvature by 4.7 % (elastic) and 6–7 % (viscoelastic) against resolved dies (patch check).
- **Comparison** (protocol fixed before any comparison run; W in mm, measured 0.160 / 0.887 / 0.620 after
  PI 2 cure / moulding / grinding):
  - **Elastic P: 0.160 / 1.760 / 1.159** (step 1 not blind; steps 2–3 at 1.98× and 1.87×).
  - **Viscoelastic P: 0.128 / 1.493 / 1.006** (0.80× agrees; 1.68× and 1.62× do not). **Protocol
    verdict: does not reproduce the measurements.** Viscoelasticity closes about 30 % of the elastic gap.
  - **The paper's own viscoelastic FE: 1.473 / 1.022 — VE-P is within 1.3 % and 1.6 %** (partly by a
    cancellation, §6.2). Our replica of the paper's simplified moulding model gives 1.684 / 1.147. Two
    independent models therefore put the moulding warpage at 1.47–1.68 mm against the measured 0.887:
    the paper's overprediction is not a mesh or code artefact of its model.
  - The paper's elastic PI-step model is reproduced exactly (0.1749 against 0.175) by Si + 16 µm PI
    without SiO₂. Its viscoelastic PI relaxes far less than the same Table 6 data do in ours (−2 %
    against −20 %).
  - Calibration with hold-out (EMC α₁ fitted on moulding): α₁ = 5.16 ppm/°C (VE), grinding predicted
    0.703 against 0.620 (+13 %): **hold-out passes**; elastic α₁ = 4.80 is just outside the ±30 % range.
  - No bound on the unstated inputs (RDL Cu fraction, SiO₂ / Cu stress-free temperatures, film stacking,
    grinding reading, cooling time, full cure schedules) brings steps 2–3 within 38 % of the measurement.
- **w/t = 1.15 (moulding) and 0.96 (grinding)** in the model, 0.69 / 0.59 measured: far outside the
  small-deflection range. **A geometrically nonlinear solve is needed and was not run**; it is the first
  candidate for the remaining gap, sign and size unknown here.
- **Sensitivities** (central differences, VE): EMC α₁ S = +1.54 (moulding) / +1.15 (grinding), die
  thickness −0.84 / −0.10, EMC Prony moduli +0.64 / +0.57, WLF slope +0.29 / +0.23; all EMC relaxation
  times × 10 → +5 % / +4 %.
- **Cost.** 70 runs; peak RSS 0.5–10.2 GB per solve (largest: VE at n = 24, 148 635 dofs, 1 037 s); VE-P at n = 16: 4.0 GB, 580 s.
  Runs went through a parallel scheduler (up to 3 workers, 4 threads each, estimated peaks summed ≤ 24 GB);
  each run is an independent process, so results do not depend on it.
- **Visuals**: `viz/chen-still.png`, `viz/chen-process.mp4` (Blender; dies at their layout positions on
  the homogenised solution, front quadrant of the mould cut away).

## 1. Setup

**What the paper measured.** A 12-inch RDL-first wafer: Si carrier 1, SiO₂ with RDL 1, PI 1, RDL 2,
PI 2, Cu bumps, three dies per 12 × 12 mm package, underfill, EMC moulded 500 µm thick and ground to
250 µm (sec. 2.2). Wafer warpage was measured after three steps (Fig. 11): **0.160 mm after PI 2 cure**
(T-MAP, Fogale Nanotech, carrier 1 on top; the range of Fig. 8c is 159.5 µm), **0.887 mm after
moulding** (range of Fig. 10c: 886.7 µm) and **0.620 mm after grinding**. Sign: "carrier 1 is at top
and crying face is positive". The instrument for steps 2–3, the sample count, the support, the edge
exclusion and the temperature are not stated. The paper's shell quarter model gives 0.175 / 2.247 mm
elastic (PI step / moulding) and 0.172 / 1.473 / 1.022 mm viscoelastic.

**Inputs**, each with its source (all in `scripts/chen_fowlp.py`):

| Input | Value | Source |
|---|---|---|
| Wafer | 300 mm; quarter model, R = 150 mm | sec. 2.2 |
| Carrier 1 | Si, 775 µm | sec. 3.3 |
| Films | SiO₂ 3 µm (RDL 1 2 µm inside it), PI 1 5 µm, RDL 2 4 µm, PI 2 7 µm | Table 2, sec. 2.2 |
| RDL Cu area fraction | 0.30 | **assumed** (not given); bounds 0 and 0.6 run |
| Dies | 4 × 8 / 4 × 4 / 2 × 2 mm; 250 / 350 / 200 µm thick | Table 1 |
| Bumps | diameter 150 / 20 / 60 µm, height 75 / 25 / 47 µm | Table 1 |
| Die placement | Fig. 1b; the vertical labels do not close (2 + 4 + 0.5 + 2 + 1.5 = 10 ≠ 12): die-2 top margin **assumed** 4 mm | Fig. 1b (positions only matter for the patch check and the visuals) |
| Package map | 98 packages per quarter, 11/11/11/11/10/10/9/8/7/6/4 per row; reproduced by "outer corner within r ≤ 142 mm" | Fig. 7, read by pixel analysis |
| Mould | EMC 500 µm above the films, ground to 250 µm | sec. 2.2 |
| Si, Cu, SiO₂, underfill, PI, EMC | E 131 / 125 / 73 / 7.1 / 2.5 / 19 GPa; CTE 2.8 / 17 / 0.5 / 42 / 54 / 7 (22 above Tg) ppm/°C; ν 0.28 / 0.34 / 0.30 / 0.30 / 0.30 / 0.26 | Table 7 |
| Bump + underfill layers | E_xy 7.683 / 7.897 / 7.976 GPa, E_z 10.892 / 12.145 / 12.591, G_xz 2.953 / 3.035 / 3.065, ν_xy 0.365 / 0.373 / 0.376, CTE_xy 45.109 / 45.220 / 45.206 ppm/°C | Table 8 |
| EMC Tg | 143 °C (tan δ peak, 1 Hz) | sec. 3.2, Fig. 3 |
| EMC relaxation | 25 Prony terms, E∞ 1.1 GPa, E₀ = 19.94 GPa (sum), master curve at 140 °C | Table 4, Fig. 5b |
| EMC shift | WLF C1 = −2.45104e7, C2 = −1.87386e8, Tref 140 °C (log aT ≈ −0.1308 (T − 140)) | Fig. 5a |
| PI relaxation | 16 Prony terms, E∞ 700 MPa, E₀ = 2.651 GPa, master curve at 195 °C | Table 6, Fig. 6 |
| PI shift | log aT = 1.23765e15 (T − 195) / (−1.75325e16 + T − 195) (≈ −0.0706 (T − 195)) | Eq. (10) |
| Cure schedules | PI: 100 °C 5 min, 120 °C 5 min, 200 °C 60 min; EMC: 125 °C 10 min, 150 °C 60 min | Tables 5, 3 |
| Stress-free temperatures | PI 120 °C, EMC 125 °C; cooled to 25 °C "for 3 h" | sec. 3.3 |
| SiO₂, Cu stress-free temperatures | 25 °C | **assumed** (not stated); bounds run |
| Heating ramps | 10 min | **assumed** (not stated) |
| Measured; the paper's simulations | 3 measured values; 2 elastic, 3 viscoelastic, 2 EMC variants, 5 mould thicknesses, 8 carrier-2 cases | Figs. 8, 10–13, secs. 3.3, 4 |

**Inconsistencies and gaps in the paper, noted, not resolved.**

- **Grinding to 250 µm cuts the dies.** Bump + die heights are 325 / 375 / 247 µm. The model reads
  "ground to 250 µm" as a 250-µm mould with dies 1 and 2 thinned to 175 / 225 µm; the reading "EMC
  only, down to the tallest die (375 µm)" is a bound.
- **The EMC Prony table skips two decades** (τ = 10¹⁰, 10⁹, then 10⁶ s). Used as printed.
- **Fig. 1b's vertical dimensions do not add up** (above). No effect on the homogenised wafer.
- **"cooled to 25 °C for 3 h"** is read as a linear 3-h cooling; a 10-min cooling is a bound.
- **The caption of Table 3 says "polyimide"** but the table holds the EMC cure (500 µm sample).
- **Which films the paper's models contain** is unclear ("the effect of RDL in silicon and PI 1 was
  not considered"; "the effects of SiO₂ and RDL were ignored"). Three readings are run (§6.2).

## 2. Model

**Protocol model P** (`scripts/chen_fowlp.py`: `wafer_model()`, `history_P()`, `Solver`). Every
constituent is a part with a material and a group; a group is born stress-free on the shape the assembly
has at its process temperature, and can be removed later (grinding):
σ_g = C_g : (ε(u) − ε(u_birth,g) − ε_th,g(T_birth,g → T)), unborn or removed parts at 1e-6 of their
stiffness and no load (the pattern of `scripts/cheng_warp.py` and `scripts/hu_foplp.py`).

| Event | T (°C) | Born or removed | Measured after |
|---|---|---|---|
| start | 25 | carrier 1, SiO₂, Cu of RDL 1 and 2 (stress-free at 25 °C, assumed) | |
| heat, 10 min | 25 → 120 | | |
| PI cure | 120 | PI 1, PI 2 and the PI fill of RDL 2 born | |
| cool, 3 h | 120 → 25 | | **step 1** |
| heat, 10 min | 25 → 125 | | |
| moulding | 125 | bump/underfill, dies, EMC born | |
| cool, 3 h | 125 → 25 | | **step 2** |
| grinding | 25 | everything more than 250 µm above the films removed | **step 3** |

**Geometry and discretisation.** Quarter wafer, R = 150 mm, as an O-grid of Q2 (27-node) hexahedra: an
inner square of side 0.55 R with n × n elements and two curved blocks to the circle (n = 16: 608
columns, element size 5–7 mm). Four element rows through the thickness, each element integrating its
own sub-layers with its own Gauss points (`fem.ExplicitQuadrature`, per-cell points: 3 × 3 in-plane, 2
through each sub-layer, 3 through the carrier; 3 per sub-layer changes W by ≤ 2e-7, §5.3):

| Row | Thickness | Sub-layers | Law |
|---|---|---|---|
| carrier 1 | 775 µm | Si | 3-D Hooke |
| films | 19 µm | SiO₂ 1 µm · SiO₂ + RDL 1 Cu 2 µm · PI 1 5 µm · RDL 2 Cu + PI 4 µm · PI 2 7 µm | plane stress, E_t = E_Si t_row / t_carrier |
| mould, low | 250 µm | five sub-slabs at the bump heights and die 3's top (0–25–47–75–247–250 µm) | plane stress, own transverse moduli |
| mould, high | 250 µm | three sub-slabs (250–325–375–500 µm), removed at grinding | plane stress, own transverse moduli |

The film row uses the thin-layer law of results/04 (in-plane plane stress, the exact law of a thin
film; decoupled transverse terms with a reduced modulus), which fixed the fp64 conditioning of
micrometre films there. A film cannot share an element with a thick, still unborn mould slab: its
strain would then depend on nodes held only by 1e-6 stiffness, and it could relieve itself. So the films
have their own row.

**Homogenisation (ours).** The dies are not resolved in the wafer model. In each mould sub-slab, Si, the
three bump/underfill equivalents (Table 8) and EMC are mixed iso-strain (Voigt) by area: per package
32/144 die 1, 16/144 die 2, 4/144 die 3 (Table 1), each with its own column (bump/underfill, then Si,
then EMC above the die top). Each element takes the populated fraction φ of its area that lies inside
the Fig. 7 package map (sampled 8 × 8; area-weighted mean 0.799 at n = 16); outside the map it is EMC.
The RDL layers are Cu (area fraction 0.30, assumed) in parallel with SiO₂ or PI. Check (c) measures what
this homogenisation costs against resolved dies (§5.2).

**Viscoelasticity.** EMC and PI are generalised Maxwell materials, E(ξ) = E∞ + Σ Eᵢ exp(−ξ/τᵢ), reduced
time ξ = ∫ dt / a_T(T(t)) with the paper's WLF constants (log a_T ≈ −0.1308 (T − 140) for EMC, −0.0706
(T − 195) for PI; positive below the reference, so relaxation slows on cooling). The tensile relaxation
is applied to the whole in-plane plane-stress tensor (constant Poisson ratio, **assumed**; the paper
gives one Prony series and says ANSYS needs αᵢ = Eᵢ/E₀, without stating how bulk and shear were split);
the transverse terms stay elastic at E₀ (they carry no load in a plate). Update per step (Taylor,
Pister and Goudreau [2]), exact when the strain varies linearly in reduced time over the step:
qᵢ ← e^(−Δξ/τᵢ) qᵢ + (Eᵢ/E₀) gᵢ C₀ Δε̃, gᵢ = (1 − e^(−Δξ/τᵢ)) / (Δξ/τᵢ), σ = (E∞/E₀) C₀ ε̃ + Σ qᵢ,
so each step is one linear solve with the algorithmic modulus r E₀, r = E∞/E₀ + Σ (Eᵢ/E₀) gᵢ, and a history
stress. Δξ per step by 8-point Gauss on 1/a_T(T(t)). Temperature is uniform, so r is one number per
material per step: K = K_elastic + Σ r_m K_m is assembled once per set of active groups and factored
again only when an r_m moves by more than 15 % since the last factorisation; in between, conjugate
gradients preconditioned by the last factors (relative residual 1e-12).

**Units and sign.** mm, MPa, °C, s; z = 0 is the outer face of carrier 1. **W** = max − min of w on that
face, signed + when the edge is above the centre in these coordinates, which is the paper's positive
"crying face" with carrier 1 on top. Linear kinematics throughout (no geometric nonlinearity).

## 3. Protocol

`results/05-protocol.md`, SHA-256 `75595065…8d21a8` (`results/05/protocol.sha256`, hash without the written date), written
before any run with the package map. It states what was known: the closed-form check runs had already
printed the elastic step-1 value of P (0.1600 mm; step 1 has no dies), so **the elastic step-1
comparison is not blind**; the film stack was chosen before that run. It fixes the quantities, model P
and its stress-free temperatures (PI 120 °C, dies/underfill/EMC 125 °C, the paper's own process
temperatures; SiO₂ and Cu 25 °C, assumed), the thermal history, the reporting mesh (n = 16), the ±25 %
agreement rule with the verdict on the viscoelastic model, the calibration (EMC α₁ fitted on step 2,
step 3 held out), the secondary runs, the checks and the sensitivities. Nothing in it was changed after
the first comparison run.

## 4. Viscoelastic verification (`scripts/chen_ve_verify.py`, `results/05/ve-verify.json`)

The whole FE pipeline (layered quadrature, staged birth, recursive update, the solver of the wafer runs)
on a block of 2 × 2 × 1 Q2 elements of one material, laterally fixed on all four sides and free in z,
so σ_xx = σ_yy = −1/(1 − ν) ∫ E(ξ(t) − ξ(s)) dε_th(s).

| Test | EMC | PI |
|---|---|---|
| Relaxation after a 1 °C step at T_ref (a_T = 1), 28 decades of time, 114 points: max relative error | 1.3e-14 | 9.1e-16 |
| The same at T_ref − 40 °C (a_T = 1.7e5 EMC, 666 PI) | 8.8e-15 | 9.1e-16 |
| Constant-rate cooling, stress-free temperature → 25 °C in 3 h, end of ramp, 15 / 30 / 60 / 120 / 240 steps | 9.6e-3 / 2.5e-3 / 6.4e-4 / **1.6e-4** / 4.0e-5 | 2.1e-3 / 5.6e-4 / 1.4e-4 / **3.7e-5** / 9.6e-6 |
| Same, worst of the quarter points of the ramp | … / 7.8e-4 at 120 steps | … / 9.1e-5 at 120 steps |
| Observed order (end of ramp) | 1.93 / 1.98 / 1.99 / 1.99 | 1.93 / 1.95 / 1.95 / 1.95 |

The reference for the cooling test is closed form: with log a_T linear in T and T linear in t,
∫₀ᵗ exp(−(ξ(t) − ξ(s))/τᵢ) ds = (1/λ)[f(a y_t) − e^(−a(1 − y_t)) f(a)], f(x) = eˣE₁(x), c = 10^(k(T₀ − T_ref)),
λ = k Ṫ ln 10, a = c/(λτᵢ), y_t = e^(−λt). The printed WLF constants are linear in this sense to 9.2e-6
(EMC) and 1e-13 (PI) in log a_T over 25–200 °C; the test uses the exactly linear form with the same slope.
**The relaxation is exact to round-off; the cooling converges at second order, 1.6e-4 (EMC) at the 120
steps per cooling of the protocol.** In this test a fully constrained EMC block cooled from 125 °C keeps
14.21 MPa of the 18.86 MPa an elastic block with E₀ would carry (75 %); PI from 120 °C keeps 76 %.

## 5. Checks

### 5.1 Staged solve against laminate theory (`scripts/chen_staged_check.py`)

The protocol code path (stack, staging, history, layered quadrature, thin-film law), elastic, with the
package map replaced by a laterally uniform laminate (φ = 1 everywhere, or EMC only), so that the
interior of the free disc bends equibiaxially. Closed form per solve: each born part carries
ε_th(T_birth → T) plus its birth strain e₀ + κz; force and moment balance give (e₀, κ). FEM κ: least
squares of w − w(0) = −κr²/2 over r ≤ 0.6 R.

| n (dofs) | worst relative κ error, 12 cases (steps 1–3 × φ = 1, 0 × ν = 0.3, native) | worst relative error of W(edge) against −κR²/2 |
|---|---|---|
| 4 (4 941) | 5.6e-5 | 6.8e-5 |
| 8 (16 713) | 4.8e-5 | 5.7e-5 |
| 12 (38 043) | 4.2e-5 | 4.6e-5 |

Step 1 (films only) agrees to ≤ 1.5e-6; the mould steps to 1e-5–5e-5, decreasing with n. **The staged
solve, the birth on the deformed shape, the grinding removal and the layered quadrature reproduce
laminate theory to ≤ 5.6e-5.** (These runs printed the elastic step-1 value of P, 0.1600 mm, before the
protocol; §3.)

### 5.2 Homogenisation of the dies (`scripts/chen_patch_check.py`)

A free 3 × 3 package patch (36 × 36 mm, full model: the Fig. 1b layout has no symmetry), the full
protocol stack and history, solved twice on one in-plane mesh with grid lines on every die edge:
**resolved** (die-1/2/3 columns of bump-underfill, Si, EMC; EMC columns elsewhere) and **homogenised**
(every column the Voigt mixture of the wafer model at φ = 1). Quantity: mean curvature of the
carrier's outer face fitted over the central package (both patches have the same free edges).

| Mesh (dofs, peak RSS) | κ_hom / κ_res after moulding | after grinding |
|---|---|---|
| elastic, h = 3 mm (72 765, 2.6 GB) | 0.948 | 0.953 |
| elastic, h = 1.5 mm (132 057, 4.8 GB) | 0.958 | 0.959 |
| elastic, h = 1 mm (195 075, 8.1 GB) | **0.953** | **0.952** |
| viscoelastic (VE-P history), h = 3 mm (72 765, 9.5 GB) | **0.928** | **0.937** |

Before the dies (step 1, PI cure) the two agree to 3e-6. **Iso-strain mixing underestimates the
curvature by 4–5 % (elastic) and 6–7 % (viscoelastic EMC, h = 3 mm)**: it is the stiff (Voigt) bound,
forcing die and EMC to one in-plane strain, so the dies restrain the EMC more than they do when the EMC
between them can strain more than the Si; the softer, relaxing EMC widens the difference. The resolved
value moves by ±0.5 % between meshes (the graded meshes are not nested), so the elastic bias is 4.7 ±
0.5 %. W_hc in §6 divides the wafer values by these ratios (elastic: h = 1 mm; VE: h = 3 mm, as fixed in
the protocol).

### 5.3 Mesh, through-thickness and time steps

W (mm) of P by in-plane level n (n elements along the inner square's side; element size about
0.55 R / n in the square, larger along the arc):

| n | dofs | elastic step 2 | elastic step 3 | VE step 2 | VE step 3 | peak RSS el / VE (GB) |
|---|---|---|---|---|---|---|
| 8 | 16 713 | 1.75909 | 1.15850 | 1.49220 | 1.00554 | 0.50 / 0.98 |
| 12 | 38 043 | 1.75929 | 1.15857 | 1.49241 | 1.00563 | 1.09 / 2.06 |
| **16** | 68 013 | **1.75959** | **1.15872** | **1.49273** | **1.00579** | 1.95 / 4.04 |
| 24 | 148 635 | 1.76006 | 1.15897 | 1.49319 | 1.00603 | 4.59 / 10.21 |
| 32 | 267 327 | 1.76034 | 1.15914 | not run (est. > 14 GB) | | 7.83 / – |

Step 1 is 0.15998 (elastic) and 0.12844 (VE) at every level. W changes by less than 7e-4 from n = 8 to
n = 32, but the increments shrink only at the last level (elastic step 2: +2.0e-4, +3.0e-4, +4.7e-4,
+2.4e-4); VE n = 32 was not run (n = 24 already took 10.2 GB; n = 32 extrapolates above the 14 GB
budget). Richardson on elastic n = 16 / 24 / 32 gives a low observed order (0.52 at step 2, 0.16 at step
3) and 1.7620 / 1.1626 mm, i.e. n = 16 lies 0.14 % / 0.34 % below; with so low an order this is an
error estimate, not a converged value. Two effects converge slowly here: the free-edge layer of the
mould and carrier (about one thickness wide, against 4–14 mm elements at the edge) and the populated
fraction φ of each element along the stepped package-map boundary. **The discretisation error of W at
n = 16 is a few 1e-3 at most**, small against every comparison in §6. The VE values follow the
elastic pattern (n = 24 against 16: +3.1e-4, +2.4e-4).

| Check at n = 12 | step 1 | step 2 | step 3 |
|---|---|---|---|
| two elements in the carrier and in each mould row, elastic / VE | +9.7e-6 / +9.9e-6 | +6.4e-6 / +7.0e-6 | +8.0e-6 / +7.5e-6 |
| 3 Gauss points per sub-layer (instead of 2), elastic / VE | ≤ 1e-7 | ≤ 1e-7 | ≤ 2e-7 |
| VE, 30 / 60 / 240 steps per cooling, against 120 | −5.2e-4 / −1.1e-4 / +2.7e-5 | −1.8e-3 / −3.6e-4 / +9.2e-5 | −1.4e-3 / −2.9e-4 / +7.3e-5 |

The time-step error falls about fourfold per doubling of the steps (second order, as in §4); at the
protocol's 120 steps it is about 1e-4.

### 5.4 Small deflection

| Step | total thickness (mm) | measured w/t | elastic P w/t | VE-P w/t |
|---|---|---|---|---|
| 1 | 0.794 | 0.20 | 0.20 | 0.16 |
| 2 | 1.294 | 0.69 | 1.36 | 1.15 |
| 3 | 1.044 | 0.59 | 1.11 | 0.96 |

**Steps 2 and 3 are outside the small-deflection range (w/t > 0.3) for the model and for the
measurement itself. A geometrically nonlinear solve is needed and was not run** (§10). Step 1 is
inside the range.

## 6. Comparison

### 6.1 Protocol model against the measurements (n = 16, `results/05/summary.txt`)

W in mm, + = crying face with carrier 1 on top. Agree = within ±25 % of the measured value.

| Step | Measured | Elastic P | ratio | VE-P | ratio | Paper elastic FE | Paper VE FE |
|---|---|---|---|---|---|---|---|
| 1, after PI 2 cure | 0.160 | 0.1600 (not blind, §3) | 1.00 agrees | **0.1284** | **0.80 agrees** | 0.175 | 0.172 |
| 2, after moulding | 0.887 | 1.7596 | 1.98 | **1.4927** | **1.68** | 2.247 | 1.473 |
| 3, after grinding | 0.620 | 1.1587 | 1.87 | **1.0058** | **1.62** | – | 1.022 |
| homogenisation-corrected W_hc, step 2 / 3 (§5.2) | | 1.846 / 1.217 | 2.08 / 1.96 | 1.609 / 1.074 | 1.81 / 1.73 | | |

**Verdict (protocol): VE-P does not reproduce the measurements** (step 1 agrees, steps 2 and 3 are
62–68 % high). Elastic P does not either (steps 2 and 3 are 87–98 % high). The viscoelastic EMC lowers
the moulding and grinding warpage by 15 % and 13 % against the elastic model, and the PI step by 20 %;
it moves the model towards the measurement but closes only about 30 % of the gap (31 % at step 2,
28 % at step 3). Grinding lowers W by 33 % (VE) and 34 % (elastic); measured 30 %; the paper's VE FE 31 %.

**Against the paper's own viscoelastic FE, VE-P is within 1.3 % (moulding) and 1.6 % (grinding):**
1.493 against 1.473 and 1.006 against 1.022 mm, from a different discretisation (homogenised dies,
solids) of the same inputs. The closeness is partly a cancellation (§6.2): our replica of the paper's own
simplified model gives 1.684 / 1.147, and our elastic P is 22 % below the paper's elastic 2.247 mm (the
elastic-to-viscoelastic drop is 34 % in the paper and 15 % here). Either way, two independent models put
the moulding warpage at 1.47–1.68 mm against the measured 0.887: the paper's overprediction is not an
artefact of its mesh or code.

The map is nearly axisymmetric: W(edge) − w(centre) varies by 0.13 % around the edge after moulding.

### 6.2 The paper's own single-reference-temperature models (secondary run 1)

Everything stress-free at one temperature, no Cu (sec. 3.3).

| Run | Ours | Paper | ratio |
|---|---|---|---|
| PI step, Si + 16 µm PI, 120 °C, elastic | **0.1749** | 0.175 | **1.000** |
| PI step, Si + SiO₂ 3 µm + 16 µm PI, elastic | 0.1328 | 0.175 | 0.76 |
| PI step, Si + SiO₂ + 12 µm PI, elastic | 0.0885 | 0.175 | 0.51 |
| PI step, Si + 16 µm PI, viscoelastic | 0.1404 | 0.172 | 0.82 |
| PI step, Si + SiO₂ + 16 µm PI, viscoelastic | 0.0983 | 0.172 | 0.57 |
| PI step, Si + SiO₂ + 12 µm PI, viscoelastic | 0.0627 | 0.172 | 0.36 |
| Moulding, Si + 16 µm PI + mould, 125 °C, elastic | 1.9615 | 2.247 | 0.87 |
| Moulding, viscoelastic | 1.6842 | 1.473 | 1.14 |
| Grinding, viscoelastic | 1.1469 | 1.022 | 1.12 |

- **The paper's elastic PI-step model is Si + 16 µm of PI with no SiO₂** (PI 1 + RDL 2 as PI + PI 2):
  that reading reproduces 0.175 mm exactly (0.1749). It also supports the "stacked" film reading of P.
- **Its viscoelastic PI model relaxes much less than ours:** 0.172 against elastic 0.175 (−2 %) in the
  paper, 0.140 against 0.175 (−20 %) here, with the same Table 6 / Eq. 10 data. Our relaxation is
  verified against the closed form (§4), so the paper's PI viscoelastic input must have been applied
  differently (for example to shear only, or with another history); the paper does not say.
- **Moulding:** the replica is 13 % below the paper's elastic and 14 % above its viscoelastic value
  (agrees roughly, ±25 %; does not reproduce, ±10 %). The paper's elastic-to-viscoelastic drop (34 %) is
  larger than ours (14 % in the replica). That P lands on the paper's viscoelastic values is partly a
  coincidence of two differences: P's Cu RDL (stress-free at 25 °C, assumed) bends the wafer at 125 °C,
  the mould is born on that bent shape and keeps part of it after cooling, which lowers W by 11–12 %
  (f_Cu = 0 bound, §6.4; P against the replica, elastic: 1.760 against 1.962), and that roughly offsets
  our smaller elastic-to-viscoelastic drop.

### 6.3 Calibration with hold-out (protocol: EMC α₁, fit on step 2, predict step 3, n = 16)

| Model | Fitted α₁ (ppm/°C) | in 4.9–9.1? | Step 3 predicted | Measured | ratio | Hold-out |
|---|---|---|---|---|---|---|
| Elastic P | 4.80 | no (just below) | 0.720 | 0.620 | 1.16 | passes (±25 %) |
| VE-P | 5.16 | yes | 0.703 | 0.620 | 1.13 | passes (±25 %) |

W is exactly affine in α₁ (runs at 7 and 0 ppm/°C). A 26 % lower EMC CTE (VE) makes step 2 fit, and the
grinding step then comes out 13 % high. Before the fit the model's grinding ratio (step 3 / step 2) is
0.674 (VE), close to the measured 0.699; after it, 0.79. The part of W that does not scale with α₁ (with
α₁ = 0 the EMC still restrains the Si; −0.81 mm at step 2 and −0.15 mm at step 3, VE) shrinks far more
at grinding than the part that does, so lowering α₁ raises the ratio. A trend test, not a physical calibration: α₁ lumps every
missing effect (geometric nonlinearity first, §5.4).

### 6.4 Secondary runs (protocol list; no verdict on P)

**Alternative thermal history** (VE, n = 16): the full cure schedules (PI to 200 °C for 60 min; EMC
10 min at 125 °C, then 150 °C for 60 min, above Tg) give **0.153 / 1.576 / 1.058 mm**: W rises by 19 %
(PI step) and 6 % (moulding, grinding) against VE-P. In this history the PI and the EMC are heated
above their birth temperatures, relax there (the EMC above Tg, with α₂ = 22 ppm/°C between 143 and
150 °C), and build their stress on cooling from the higher temperature; the net effect is an increase.
Neither history brings steps 2–3 near the measurement.

**Bounds on unstated inputs** (n = 12; P at n = 12: elastic 0.1600 / 1.7593 / 1.1586, VE 0.1284 /
1.4924 / 1.0056):

| Bound | elastic step 1 / 2 / 3 | VE step 1 / 2 / 3 |
|---|---|---|
| films "embedded" (PI 2 measured from PI 1; 15 µm) | 0.116 / 1.749 / 1.135 | 0.093 / 1.483 / 0.986 |
| RDL Cu fraction 0 | 0.175 / 1.976 / 1.315 | 0.140 / 1.701 / 1.158 |
| RDL Cu fraction 0.6 | 0.146 / 1.547 / 1.006 | 0.117 / 1.289 / 0.857 |
| SiO₂ stress-free at 300 °C | 0.058 / 1.657 / 1.056 | 0.026 / 1.390 / 0.903 |
| Cu stress-free at 120 °C (born with the PI) | 0.445 / 2.044 / 1.444 | 0.413 / 1.777 / 1.291 |
| grinding: EMC only, down to the tallest die (375 µm) | – / – / 1.292 | – / – / 1.101 |
| moulding cooled in 10 min instead of 3 h | | – / 1.577 / 1.053 |

- **The RDL copper and its stress-free state matter most** after the EMC itself: Cu fraction 0 → 0.6
  moves VE step 2 from 1.70 to 1.29 mm (±14 % around P), and Cu born at 120 °C instead of 25 °C makes
  step 1 0.41–0.45 mm, 2.6–2.8× the measured 0.160, so that reading is inconsistent with the PI-step
  measurement. A hot SiO₂ (300 °C) cuts step 1 to 0.03–0.06 mm, also inconsistent with it.
- **No bound brings steps 2–3 into agreement.** The lowest VE values (Cu fraction 0.6: 1.289 / 0.857)
  are still 45 % / 38 % above the measurements.
- The slower or faster cooling changes step 2 by 6 %; the paper's history wording does not decide the
  result.

**The paper's EMC variants** (VE, n = 12, simulation against simulation):

| Case | Ours | Paper | ratio | ours / ours at EMC_1 | paper / paper at EMC_1 |
|---|---|---|---|---|---|
| EMC_1 (7 / 22 ppm/°C), 500 µm | 1.492 | 1.473 | 1.01 | 1 | 1 |
| EMC_2 (8 / 30) | 1.822 | 1.679 | 1.09 | 1.22 | 1.14 |
| EMC_3 (10 / 40) | 2.480 | 2.359 | 1.05 | 1.66 | 1.60 |
| mould 400 µm | 1.172 | 1.289 | 0.91 | 0.79 | 0.88 |
| mould 450 µm | 1.337 | 1.385 | 0.97 | 0.90 | 0.94 |
| mould 550 µm | 1.638 | 1.553 | 1.05 | 1.10 | 1.05 |
| mould 700 µm | 2.002 | 1.749 | 1.14 | 1.34 | 1.19 |

Our model follows the paper's EMC trends within 5–14 %, with a steeper thickness dependence. In our
history every EMC point stays below Tg, so only α₁ acts (W is affine in α₁: 7 → 8 → 10 gives 1.49 →
1.82 → 2.48, 0.33 mm per ppm/°C). The paper's values are not affine in α₁ (0.21 mm per ppm/°C from
EMC_1 to EMC_2, 0.34 from EMC_2 to EMC_3), so in its model α₂ (22 / 30 / 40) acts too: part of its EMC
history lies above Tg (for example the 150 °C post-cure of Table 3, which the text leaves open).

**Debond** (elastic, n = 12, simulation against simulation; carrier 2 bonded at 180 °C on the ground wafer,
cooled to 25 °C, carrier 1 removed; W on carrier 2's outer face, the paper's sign "carrier 2 at the top,
crying face positive"):

| Carrier 2, µm | 700 | 800 | 900 | 1000 |
|---|---|---|---|---|
| Si, ours | +5.02 | +4.45 | +4.03 | +3.71 |
| Si, paper (Fig. 13a) | +2.630 | +1.461 | +1.298 | +1.167 |
| glass (8.4 ppm/°C), ours | −4.69 | −3.57 | −2.70 | −2.00 |
| glass, paper | −3.170 | −2.046 | −1.834 | −1.750 |

Sign: the run files and `results/05/summary.txt` give the debond W as w(edge) − w(centre) in the solver frame (D-si700 −5.02, D-gl700 +4.69, and so on); the
table shows them with the sign reversed, the paper's sign stated above.

Signs and trends agree (Si dome, glass bowl, both shrinking with thickness); our magnitudes are 1.1–3.2
times the paper's. These are linear results at w/t = 1.6–5.2, far outside the linear range, and the
paper's bonding layer, its stress-free state and the treatment of the earlier steps in its carrier-2
model are not stated, so this comparison is weak. Check: on the mesh without the ground-off mould, step 3
(elastic) is 1.15858 mm against 1.15857 on the full mesh (the removed part leaves no trace in an elastic
model).

## 7. Sensitivities

VE-P at n = 12 (W = 0.1284 / 1.4924 / 1.0056 mm; within 3e-4 of n = 16, §5.3), **central finite
differences** (the viscoelastic history update runs on the host between solves, outside a warp tape, so
the tape gradients of results/03–04 do not reach it). S = (θ/W) dW/dθ = % change of W per 1 % change of
the input; for the shifts, mm per decade of a_T (all relaxation times scaled together).

| Input (step) | after moulding (step 2) | after grinding (step 3) |
|---|---|---|
| EMC CTE below Tg α₁ (±5 %) | **S = +1.54** | **S = +1.15** |
| die thickness, all three (±1 %) | **S = −0.84** | S = −0.10 |
| EMC Prony moduli E∞, Eᵢ (±5 %) | S = +0.64 | S = +0.57 |
| EMC WLF slope (±5 %) | S = +0.29 | S = +0.23 |
| EMC shift, all τᵢ (±0.25 decade) | +0.075 mm per decade (+5.0 % of W) | +0.039 mm per decade (+3.9 %) |
| PI shift (±0.25 decade) | +0.002 mm per decade | +0.004 mm per decade |

PI shift at step 1: +0.0064 mm per decade (+5.0 % of 0.128 mm).

- **Checks of the differences.** Half steps give the same derivative to 1e-3 (EMC shift: 0.0746
  against 0.0745 mm per decade) and 1e-4 (die thickness: −0.8368 both). W is exactly affine in α₁, and
  S(α₁) = 1.54 matches the calibration slope (0.329 mm per ppm/°C × 7 / 1.49 at n = 16).
- **Ranking**: EMC α₁ first (S above 1 because the α₁-independent part of W is negative), then die
  thickness before grinding (thicker dies, more Si, less warpage; after grinding dies 1 and 2 are cut to
  the same plane, so only die 3 still counts), then the EMC relaxation moduli and the WLF slope.
- **The relaxation parameters are weak levers**: shifting every EMC relaxation time by a factor of 10
  changes W by 5 % (step 2). Closing the step-2 gap with them alone would need about 8 decades
  (linearised), so the gap is not a Prony/WLF fitting issue.
- **Uncertain inputs not covered here** (by the bounds of §6.4 instead): the RDL Cu fraction (±14 %
  for 0 / 0.6) and the stress-free temperatures of Cu and SiO₂.

## 8. Visuals

`scripts/chen_export_render.py P-ve-n16` → `viz/chen-field.npz`; `scripts/render_blender_chen.py`
(Blender 5.3, Eevee, headless, large-text layout of `scripts/render_blender_cheng_large.py`, Korean
labels as there) → **`viz/chen-still.png`** (after moulding) and **`viz/chen-process.mp4`** (1920 × 1080,
30 fps, 315 frames, 10.5 s): carrier 1 at 25 °C → RDL/PI added at 120 °C → step 1 → dies, bump/underfill and
EMC added at 125 °C → step 2 → grinding (the mould top and the tops of dies 1 and 2 come down to 250 µm)
→ step 3.

- Full wafer drawn from the quarter solution by symmetry; **the mould is left out over the front
  quadrant** so the dies (blue), the bump/underfill layer (brown) and the RDL/PI layer (purple) show;
  the cut faces show the layer sections.
- **Scales stated on every frame**: deflection × 20; thickness × 12 for carrier and mould, × 150 for
  the 19-µm film layer; carrier 1 is drawn below (the paper measures with carrier 1 on top), and the sign
  convention of W is spelled out.
- **Model W on every solved state, and the paper's measured value on the three frames where one exists**
  (0.160 / 0.887 / 0.620 mm), labelled "해석" and "논문 측정값". During a transition the heading already
  names the stage being moved to, so it changes as soon as that stage's parts appear or its deflection
  starts; the wafer is drawn small enough that it stays clear of the heading and legend rows in every
  frame (checked on the dome-shaped 120 / 125 °C states and the bowl-shaped steps).
- Drawing aids, stated in the script header and on the frames: the dies are drawn at their Fig. 1b
  positions on the homogenised solution (the solve does not resolve them); every vertex takes w(x, y) of
  carrier 1's outer face (in-plane displacements and thickness changes are not drawn); the ground die
  backs are drawn 10 µm proud of the ground mould face (to avoid render artefacts); between solved
  states the deflection is interpolated linearly ("단계 사이는 선형 보간"). The 315 frames are not
  kept in the project (regenerate with `blender -b -P scripts/render_blender_chen.py -- frames DIR 30`).

## 9. Memory and time

Apple M5 Max, CPU. Every run under `/usr/bin/time -l` (`results/05/runs/<tag>.time`), peak resident
set size per solve, all within the 14 GB budget of the brief:

| Run | dofs | peak RSS | wall | factorisations / CG iterations / steps |
|---|---|---|---|---|
| elastic P, n = 16 | 68 013 | 1.95 GB | 35 s | 4 / – / 5 |
| VE-P, n = 16 | 68 013 | 4.04 GB | 580 s | 18 / 905 / 253 |
| elastic P, n = 32 | 267 327 | 7.83 GB | 181 s | 4 / – / 5 |
| VE-P, n = 24 | 148 635 | **10.21 GB** | 1 037 s | 18 / 934 / 253 |
| patch, resolved + homogenised, elastic, h = 1 mm | 195 075 | 8.10 GB | 373 s | |
| patch, viscoelastic, h = 3 mm | 72 765 | 9.54 GB | 1 260 s | |

VE-P at n = 16 splits as residual 237 s, solves (CG) 207 s, factorisation 136 s, assembly 78 s,
strain interpolation 28 s, history update 11 s. Peak RSS grows about as dofs^1.1 for one family (elastic:
0.50 / 1.09 / 1.95 / 4.59 / 7.83 GB at n = 8 … 32); the viscoelastic runs need about 2× the elastic ones
(the stiffness split into three matrices and the factorisation of their sum). The scheduler's
estimates (the stored peak × 1.2) were 11.5 GB for VE n = 24 and 8.5 GB for elastic n = 32, against 10.21 and
7.83 GB measured; VE n = 32 was not run.

**Execution.** Memory rule 3 (free memory ≥ 45 % before each start) was enforced by the scheduler
`scripts/rerun_sched.py`; free memory at the 80 starts of this campaign's jobs was 74–82 %. The jobs ran
as up to 3 workers with 4 threads each, estimated peaks summed ≤ 24 GB, runs above 8 GB alone (job list,
plan and event log: `results/rerun-2026-12-11/jobs-05.txt`, `plan.md`, `queue.log`). The VE patch check
ran alone and peaked at 9.54 GB against an estimate of 10.0 GB. Each run is an independent process with
the same inputs, so the results do not depend on the parallelism. Sum of wall times of all 70 runs: 3.3 h.

## 10. Limits

- **Linear kinematics at w/t ≈ 1.** After moulding and grinding the model's W is 0.96–1.36 times the
  wafer thickness, and the measured W is 0.6–0.7 times it. Plate theory is linear only for w/t well below
  about 0.3; at these values a free wafer stiffens in membrane action, its curvature drops below the
  linear value and it can bifurcate from a bowl to a cylinder-like shape (the measured map of Fig. 10c is
  oval, not round). **A geometrically nonlinear solve is needed for steps 2 and 3 and was not run**
  (warp.fem has no ready-made large-deflection solid solver; the paper does not say whether its model
  is nonlinear). It is the first candidate for the remaining factor 1.6–1.7, but its sign on W is not
  certain: membrane stiffening lowers an axisymmetric bowl below the linear value, while after a
  bifurcation one principal curvature returns towards the linear value, and the peak-to-valley of a
  cylinder-like shape is then close to that of the linear bowl. Its size is not known from this work.
- **No cure shrinkage, no Cu plasticity.** The EMC chemical shrinkage is not given (the paper lists it as
  a missing factor). Cu is elastic and stress-free at 25 °C (assumed): heated to 120–125 °C on Si it
  would reach about 270 MPa, above a typical yield stress; the bound runs move it to 120 °C (§6.4).
- **Homogenised dies**: −4.7 ± 0.5 % on the curvature (§5.2); W_hc corrects for it approximately.
- **The relaxation split**: one tensile Prony series applied to the whole in-plane tensor (constant ν).
  The paper does not say how bulk and shear were treated; its own PI result suggests something
  different from ours (§6.2).
- **Unstated inputs**: RDL Cu fraction, SiO₂ and Cu stress-free temperatures, heating ramps, the
  meaning of "cooled to 25 °C for 3 h", the grinding of the dies, the measurement support, gravity, edge
  exclusion and the number of wafers. Each assumption is named, and the ones that can be bounded are run
  as bounds (§6.4).
- **One measured wafer per step, no uncertainty given.** The ±25 % agreement band is ours.
- **PI 1 and PI 2 are one cure event** (both born at 120 °C together) and the RDL 2 copper exists from
  the start; the PI 1 cure cycle is not simulated separately.

## Files

- `results/05-protocol.md`, `results/05/protocol.sha256`: the protocol, fixed before the comparison runs.
- `scripts/chen_fowlp.py`: geometry, package map, stack, layered quadrature, material law, viscoelastic
  update, staged solver, protocol and paper histories.
- `scripts/chen_run.py`: one wafer run → `results/05/runs/<tag>.json` (+ `.log`, `.time` with peak RSS;
  `-fields.npz` for P-el-n16 and P-ve-n16).
- `scripts/rerun_sched.py` (the re-run's scheduler: 3 workers, 24 GB summed estimate; start/done lines with
  free memory and RSS in `results/rerun-2026-12-11/queue.log`, job list `jobs-05.txt`, plan `plan.md`).
- Checks: `scripts/chen_staged_check.py` (`results/05/check-n8.json`, `check-n12.json`,
  `smoke-check-n4.json`), `scripts/chen_ve_verify.py` (`results/05/ve-verify.json`),
  `scripts/chen_patch_check.py` (`results/05/patch-h3.json`, `patch-h1.5.json`, `patch-h1.0.json`,
  `patch-ve-h3.json`), `scripts/chen_timing.py` (`results/05/timing-n12.json`, cost only, before the
  protocol).
- `scripts/chen_summary.py` → `results/05/summary.json`, `results/05/summary.txt` (verdicts, mesh,
  calibration, secondary runs, sensitivities, cost per run).
- Visuals: `scripts/chen_export_render.py` → `viz/chen-field.npz`; `scripts/render_blender_chen.py` →
  `viz/chen-still.png`, `viz/chen-process.mp4`.
- `results/05/paper/`: the paper's text extract and the figures used (CC BY 4.0).
- `results/rerun-2026-12-11/`: the re-run's event log (`queue.log`), job list (`jobs-05.txt`), plan (`plan.md`) and report (`REPORT.md`).

## References

[1] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.

[2] R. L. Taylor, K. S. Pister, and G. L. Goudreau, "Thermomechanical analysis of viscoelastic solids," *Int. J. Numer. Methods Eng.*, vol. 2, no. 1, pp. 45–59, Jan. 1970, doi: 10.1002/nme.1620020106.

## Post-hoc note, 2026-12-01: input and referent uncertainty (campaign 15, part 15A)

Added after campaign 15, part 15A (`results/15A-uncertainty-05.md`; protocol `results/15A-protocol.md` with amendment A1).
Nothing above is edited, and the primary verdict under `results/05-protocol.md` stands.

- **Model form is not established as the cause.** 15A gave every one of the 54 inputs of model VE-P a range and propagated them
  (range-end, corner and 16 random-vertex runs at n = 12). The model interval contains the measured value after each of the three
  steps; under 15A's hashed rule all three are "consistent", with overlap beginning at k* = 0.055, 0.21 and 0.19 of the assumed
  widths. Runs fall on both sides of each measured value; the nearest are 0.1557, 0.8926 and 0.6595 mm (measured 0.160, 0.887,
  0.620 mm). One input alone reaches step 2: the EMC CTE below Tg at about −26 % (5.2 ppm/K), close to the α₁ = 5.16 ppm/°C of the
  calibration above. So the 1.68x and 1.62x misses are one possible effect of model form, not the established one: input
  uncertainty at these ranges is not excluded.
- **The ranges are not measured uncertainties.** All 54 are assumed: 21 a generic ±30 %, 21 the rounding of a printed digit, the
  rest this campaign's own bounds, the paper's own text or an assumed width. The measured values carry only their printed digit
  (±0.0005 mm). Sourced, narrower ranges could change the result.
- **The interval is the linear model's.** At w/t 1.15 and 0.96 the small-deflection model is outside its range, and 07's nonlinear
  plate lowers W by 20 % and 15 % at the nominal inputs. 15A does not decide between model form and input uncertainty.
