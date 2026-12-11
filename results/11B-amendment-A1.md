# 11B amendment A1: the 3-D check with a serpentine U-bend (campaign 11, part B), exploration

2026-11-30 KST. Amendment of record once its SHA-256 is written to `results/11B/amendment-A1.sha256` (first line of that file; then the hashes of the scripts
of sec. 9; the UTC time is the last line), before any bend run on a selected spacing. It does not change `results/11-protocol-B.md` (SHA-256
`d6a44e1d207ece11353f9b1fdb5ab817dcb408f8f69d3e9a23cc1d67034fc3f1`), its hashed scripts or its outcome (ranking holds; 3-D check without bends agrees): they
stand as reported in `results/11B-korean-floor.md`. This amendment adds a second 3-D check, with a bend, and reports it beside the first.

**Label: exploration, model only, not blind: the no-bend 3-D results of protocol B (the two selected spacings, 100 and 250 mm) are known. Not validated.** Claude only,
no company data, no commit.

## 1. What this adds and why

Protocol B's 3-D check had no bends (the turn was adiabatic; sec. 8 and 12 of the protocol say so). Kay asked for the bend (2026-11-30, "go on 3") and chose to
install gmsh. The question: with a 180 degree bend of radius p/2, does the 3-D ranking of 100 against 250 mm still equal the 2-D ranking, does the bend change the
straight part of the floor, and where is the hot or cold spot at the bend?

Software: gmsh 4.15.2 (Python API), licence GPLv2+ (installed in `warp-fem/.venv` only, by the main session; nothing else installed). Reference [1].

## 2. Geometry and the approximation it contains (stated plainly)

Same floor, layers, inputs, ranges, R_top, R_bot, R_p', supply temperature and flow rule as protocol B (sec. 3), and its primary flow per area f0 = 16.39 l/h/m2
(`rank-primary.json`). A **single serpentine U**: domain x in [0, 2p] with **full tubes at x = p/2 and x = 3p/2** (two legs, pitch p), straight legs of length y_b = 3.5 p, joined by a
180 degree bend of radius R = p/2 (centre (p, y_b)) that carries the full circuit flow; 10 mm of material beyond the outer edge of the bend tube (Ly = y_b + p/2 + d_o/2 + 10 mm: 0.420 m at 100 mm,
1.020 m at 250 mm). The y = 0 end is an adiabatic cut (the legs would continue to a manifold or the next bend). One pipe, length L = 2 y_b + pi p/2; the water flow is f0 x p x L (flow per
area for the area p L the pipe serves, as the ranking uses); the water temperature falls along the whole path, bend included, in cells of about 10 mm. The pipe is a hole in the mortar with the
Robin wall condition alpha = 1 / (R_p' pi d_o) (conforming mesh).

- **Approximation, as the main session instructed:** the lateral planes x = 0 and x = 2p are adiabatic and lie midway to the neighbouring legs, so the neighbours of a leg are mirror images of
  the leg, at the same water temperature (a|a and b|b next to the legs). **In a real serpentine the neighbouring legs have other water temperatures.** The instruction to use symmetry planes
  came from the main session, not from Kay (an earlier draft of this amendment attributed it to Kay and used half legs on the planes with a branched layout; that draft and its verification
  in `results/11B/runs/bend-verify/` are superseded by this layout and `results/11B/runs/bend-verify-serp/`, and were never hashed).
- Layout effect, a result in its own right: the 2-D section of protocol B is a counterflow (spiral-like) arrangement with alternating neighbours (a b a b); the 3-D U is a serpentine whose adjacent legs
  carry between them the whole circuit's drop (as protocol B's strip did). The surface spread therefore differs between the two layouts without any bend (sec. 6).
- **R = 50 mm at p = 100 mm is below common practice** (about five pipe diameters, 100 mm for the 20 mm pipe); the bend is modelled as asked, and the 100 mm spacing cannot be laid with a bend of
  that radius without a smaller-radius fitting. R = 125 mm at 250 mm.

## 3. Mesh

gmsh OCC: the four layers as boxes, the pipe tool = two cylinders and a half torus, cut from the mortar layer, `fragment` of all layers (conformal interfaces), tetrahedra (Delaunay), P1
elements, own assembly in numpy/scipy (`kfloor_bend.py`), conjugate gradients with Jacobi preconditioning and warm starts, the water by the fixed-point iteration of `kfloor_3d.py`. Size field: distance
from the pipe wall, size h_p at the wall up to 5 h_p at 14 h_p; a box over the cushion, aerated concrete and mortar with size max(2 h_p, 4 mm); coarser elsewhere. Three levels h_p = 6, 4 and 2.67 mm
(ratio 1.5); the representative size for the observed order and GCI is (volume / number of tetrahedra)^(1/3). A fourth level would be estimated above the budget at 250 mm (extrapolation about 12 GB) and is **not run**.

## 4. Agreement rule and reported items (fixed now)

Compared at the finest level (h_p = 2.67 mm) for both selected spacings:

- **(a)** With the bend, the order of 100 against 250 mm equals the 2-D order (`rank-primary.json`) in whole-domain q_up and in dT_s (the quantities of protocol B, sec. 5).
- **(b)** In the straight window y in [p, 2p] (at least 1.5 p from the bend, p from the cut end), the bend model with the water drop is within **3 % in q_up and 10 % in dT_s of the no-bend strip in the same
  arrangement, domain and flow** (`straight-*`: the same tetrahedral model with the legs running to Ly, same flow f0 x p x L). This isolates the bend.

The check "agrees" if (a) and (b) hold for both spacings; otherwise "disagrees" with the item that failed.

**History of rule (b), stated plainly:** I first wrote it as whole-strip bands of 3 % and 10 % against the 2-D circuit model (as protocol B); the main session replaced it, before any hash and after the 200 mm bend verification
had shown a bend-zone density effect (6.8 % whole-strip difference and a hot spot about 0.8 K high, in the first, branched layout), by "the window against the 2-D section at the local water temperatures within 3 % and 10 %"; after
the serpentine verification at 200 mm had shown a 16.7 % spread difference from the section that the no-bend strip shows too (the layout effect of sec. 2), the main session changed it again to the form above. So (b) was changed twice by
the main session before the hash, after those 200 mm results were seen.

**Reported, not judged:**
- The window and the whole domain against the 2-D section (q_up and dT_s), with the cause: the layout effect above is present without the bend (200 mm, window: spread 16.7 % above the section with and without bend; leg temperatures
  38.98 and 35.88 C); the surface spread depends on serpentine against spiral.
- The bend model against the no-bend strip, whole domain (q_up, dT_s, maximum temperature, water drop); against protocol B's voxel strip (`judge3d.json`, 0.5 m legs, half-pipe strip: for reference only).
- The bend: the maximum and minimum surface temperature in the bend zone y in [y_b, Ly] and in the whole domain with their positions (the hot spot, the cold corner), the excess of the bend-zone maximum over the window's maximum (K), the
  bend zone's mean q_up, and the bend's excess heat (q_up(bend zone) - q_up(window)) x zone area (W), also as an equivalent length of straight floor of width p, and the effect on a serpentine with legs of length L = 3 m and 5 m
  (excess per bend / (q_up(window) p L); the room is not run).
- The mesh GCI (Celik et al. [2], `gci_mesh.triplet`) of whole-domain q_up and dT_s and of the bend-zone maximum temperature.

## 5. What was known before this hash (stated so nothing reads as blind)

- Protocol B's outcome, including the no-bend 3-D results at 100 and 250 mm (q_up 109.8 and 73.5 W/m2, dT_s 2.83 and 7.15 K, half-pipe strips of 0.5 m).
- The bend model was built and verified on the **200 mm strip only** (not a selected spacing). No solve has been made at 100 or 250 mm with this model or with the earlier branched one. Only mesh element
  counts (no solve) were made at 100 and 250 mm, to extrapolate memory.
- At 200 mm, finest level, with the water drop (serpentine): whole-domain q_up 86.4 W/m2 against the 2-D circuit's 84.8 (+1.8 %) and 85.5 for the no-bend strip; dT_s 7.44 K (no-bend 6.63, 2-D 5.87); window q_up within 0.12 % of the section and dT_s
  16.7 % above it (both models); bend against no-bend in the window 0.14 % (q_up) and 0.13 % (dT_s); hot spot 32.84 C at the apex of the bend (x = 0.20 m, y = Ly), 0.59 K above the window maximum; bend excess 0.25 W
  (equivalent length 0.015 m; 0.5 % and 0.3 % of a leg of 3 m and 5 m).
- Dry code-path runs at 200 mm only are in `results/11B/dry/`.

## 6. Verification ladder (before the hash; 200 mm; `results/11B/runs/bend-verify-serp/`, `summary.json`, log `results/11B/queue.log`)

| Check | Result | Accept |
|---|---|---|
| energy balance, water against slab surfaces, all runs | 1.3e-8 worst | 1e-6 |
| straight limit, uniform water 35 C, window y in [p, 2p] against the 2-D section, bend model, 3 levels | flux 0.37, 0.21, 0.12 %; spread 1.24, 0.90, 0.47 % | 3 %, 10 % |
| the same for the no-bend model | flux 0.36, 0.20, 0.11 %; spread 1.7, 1.15, 0.48 % | 3 %, 10 % |
| bend model against the no-bend model, uniform water, window | flux 0.012, 0.012, 0.010 %; spread 0.46, 0.24, 0.016 % | 3 %, 10 % |
| bend model against the no-bend model, with the water drop, window, finest | flux 0.14 %, spread 0.13 % (rule b) | 3 %, 10 % |
| window with the drop against the 2-D section (reported) | flux 0.12 %; spread 16.7 % (bend) and 16.7 % (no bend): layout effect | not judged |
| mesh study, 3 levels, whole-domain q_up | 86.514, 86.434, 86.368 W/m2; observed order 0.92; GCI 0.24 % | report |
| dT_s | 7.452, 7.439, 7.439 K: oscillatory, not supported; change between the two finest < 0.01 % | report |
| bend-zone maximum temperature | 32.847, 32.845, 32.845 C: order 3.8, GCI 8e-6 | report |
| bend-zone q_up | 90.685, 90.685, 90.648 W/m2: oscillatory; change 0.04 % | report |
| window q_up | 85.674, 85.511, 85.437 W/m2: GCI 0.07 % | report |
| memory (peak RSS, `/usr/bin/time -l`) at 200 mm | 0.93, 1.41, 2.84 GB at 190k, 498k, 1.45M tetrahedra; fit 0.65 GB + 1.51 GB per million | 8 GB |
| memory extrapolated from mesh counts at the selected spacings (x 1.3 in brackets) | 100 mm: 0.75, 0.89, 1.31 GB (1.70); 250 mm: 1.07, 1.76, 3.95 GB (finest with 30 %: 5.13 GB) | 8 GB |

All pass. These verify the discretisation and the code, not the physics.

## 7. Runs and memory

Serial, one worker, 4 threads, `memory_pressure` at least 45 % free before each start, per-solve budget 8 GB, guard on (`results/11B/footguard.log`), all through `scripts/floor_runlog.sh` into
`results/11B/queue.log`; memory measured at the coarsest level and extrapolated before every finer one (above). Post-hash queue `scripts/kfloor_bend_queue.sh`: for p = 100 and 250 mm: the bend
strip with the drop at h_p = 6, 4, 2.67 mm; the bend and the no-bend strip with uniform water 35 C at 2.67 mm; the no-bend strip with the drop at 2.67 mm; then the judge. Estimated 3 to 5 minutes.

## 8. Not allowed after the first bend run on a selected spacing

Changing a band, a level, the geometry, the rule, the comparisons or dropping a reported item. Anything decided after the hash is "post-hoc".

## 9. Scripts hashed with this amendment

`kfloor_bend_mesh.py`, `kfloor_bend.py`, `kfloor_bend_run.py`, `kfloor_bend_verify.py`, `kfloor_bend_queue.sh`, and the unchanged imports `kfloor_core.py`, `floor_core.py`, `gci_mesh.py`,
`floor_runlog.sh`. No script is edited after the hash.

## 10. Limits (stated before the result)

Model only. A serpentine with mirror (adiabatic) lateral planes, not a room; leg temperatures differ from a real serpentine's neighbours; one bend radius (p/2); 100 mm at R = 50 mm is below practice;
steady state; the ranking of protocol B (2-D) is unchanged here; the y = 0 end is an adiabatic cut and the strip's axial water gradient is steeper than a room's; the 1 mm gap between pipe and aerated
concrete is meshed with 2.67 to 6 mm elements near the pipe (the straight-limit rows measure the effect); the GCIs of dT_s and of the bend-zone q_up are not supported (oscillatory).

## References

[1] C. Geuzaine and J.-F. Remacle, "Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities," *Int. J. Numer. Methods Eng.*, vol. 79, no. 11, pp. 1309-1331, 2009; gmsh 4.15.2, GPLv2+.
[2] I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *J. Fluids Eng.*, vol. 130, no. 7, art. 078001, 2008.
[3] Protocol B: `results/11-protocol-B.md`; report `results/11B-korean-floor.md`.
