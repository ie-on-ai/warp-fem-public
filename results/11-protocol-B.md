# 11 protocol B: pipe spacings on the Korean standard floor (campaign 11, part B), exploration

2026-11-30 KST. Protocol of record once its SHA-256 is written to `results/11B/protocol.sha256` (first line of that file; then the hashes of the scripts
listed in sec. 10; the UTC time is the last line). It is not changed after the first ranking run; a later change is an amendment
(`results/11B-amendment-A1.md`) and the verdict stays under the hashed version.

**Label: exploration, model only, not validated.** No measurement of this floor exists in the campaign. Campaign 11's screening fit
(`results/11-annex71-floor.md`) was carried mostly by measured flow and supply, its prediction verdict was "not decidable" and its downward
heat flux was wrong by about 40 %; campaign 12 (`results/12-joint-settings.md`) showed S1 and S2 survive joint variation. Nothing here says
how a real floor behaves. No company data, no company name. Claude only. No commit.

## 1. Question

On the Korean standard floor (layer table as Cho et al. [1] quote it, from MOLIT notice 2015-319 art. 4) at a supply temperature of 40 C, how do
the pipe spacings 100, 150, 200 and 250 mm rank by heat output and by floor-surface temperature evenness, by how much do they differ, and does
a 3-D model confirm the ranking of the 2-D section (on the top pick and on one low-ranked spacing)? Steady state only. Cho et al. ran
intermittent control (room set 20 C, supply on at 18 C and off at 20 C) [1, p. 71]; this protocol does not.

## 2. What was known before this hash (stated so that nothing can be read as blind)

- Part A's model (`floor_core.py`) and its verification were known; the pitch ranking was NOT known. The code was written and verified on this
  floor before the hash. Everything below was seen before the hash:
  - the 200 mm reference floor at the default inputs, 2-D level 3 and 4 and 3-D: q_up about 85 W/m2, q_down about 10 W/m2, floor-surface
    spread about 5.8 K, surface mean 28.5 C, maximum 32.5 C, flow per area about 16.4 l/h/m2 for a 5 K drop (the flow-rule calibration on the
    reference needs this);
  - the 3-D check at 200 mm at the default inputs, three mesh levels (agreement with the 2-D circuit model, sec. 9);
  - the verification runs that need several pitches, at 100, 200 and 250 mm (closed form, mesh study of the 2-D circuit, straight-limit
    3-D vs 2-D, memory runs): their JSON files hold absolute values at 100 and 250 mm, but only level-to-level and 3-D-to-2-D relative
    differences were printed and read. The absolute values at 100 and 250 mm in `results/11B/runs/verify-*.json` and `mem-*.json` were not read
    before the hash.
- The pitch ranking was not computed. One consequence of geometry is foreseeable and was foreseen: a closer pipe spacing gives more heat per
  area and a smaller spread. The protocol therefore tests how large the margins are, and whether any input in its range overturns them.
- The 3-D agreement bands (sec. 8) were set after the 200 mm 3-D check had been seen; the 200 mm spacing may or may not be one of the selected spacings.
- The 3-D check has no bends: the turn is adiabatic (at 100 mm pitch a bend would have a 50 mm radius). A bend model, if wanted, is an amendment.
- The absolute 100 mm and 250 mm values in `verify-*.json` and `mem-*.json` were not read before the hash.
- The dry run of `kfloor_rank.py` and `kfloor_run3d.py` (code path only, one pitch, 200 mm) is in `results/11B/dry/` and is not part of the result.

## 3. The floor and its inputs: source or "assumed", primary value, range

Floor, bottom to top, steady, pipe lying on the aerated concrete, pipe in the mortar. 2-D section of one pitch; floor_core has five layers, so the
aerated concrete is two halves of equal properties and the cushion takes floor_core's "levelling" slot.

Source codes: [1] Cho et al. 2018 (opened); [2] Kim et al. 2016 (opened); [3] Lee et al. 2013 (opened); [4] Bae et al. 2012 (opened);
A = part A's protocol (`results/11-protocol.md` sec. 5, which cites ISO 6946 and EN 1264-2/-4; those standards were not opened here and are
**not re-opened**); "assumed" = no source opened for the value or the range. The notice itself (MOLIT 2015-319) was **not opened** (sec. 11).

| Input | Primary | Range (each end varied alone) | Source |
|---|---|---|---|
| Concrete slab thickness | 210 mm | 210 to 240 | [1, p. 70, Table 1: "210 or more"]; 240 assumed |
| Concrete lambda, rho, c | 2.1 W/mK, 2400 kg/m3, 1000 J/kgK | lambda 1.7 to 2.3 | primary A (same material class); range assumed |
| Cushion thickness | 20 mm | 20 to 30 | [1, p. 70: "20 or more"]; 30 in [4, p. 6169, Table 1] |
| Cushion lambda, rho, c | 0.040 W/mK, 30 kg/m3, 1500 J/kgK | lambda 0.035 to 0.050 | assumed (EPS or PE foam; ISO 10456 not opened) |
| Aerated concrete thickness | 40 mm | 40 to 50 | [1, p. 70: "40 or more"]; 50 assumed |
| Aerated concrete lambda | 0.16 W/mK (rho 500 kg/m3, c 1000, assumed) | 0.12 to 0.21 | [2, p. 438, Fig. 9 and text]: foamed concrete panels of unit volume weight 665 to 1015 kg/m3, measured with a heat-flow meter 0.12 to 0.21 W/mK. Their density is above the 500 kg/m3 taken here; the range is the one source I have, the primary is within it |
| Mortar thickness | 40 mm | 40 to 45 | [1, p. 70: "40 or more"]; 45 in [4, p. 6169] |
| Mortar lambda, rho, c | 1.4 W/mK, 2000 kg/m3, 1000 J/kgK | lambda 1.2 to 1.6 | A (cement screed) |
| Pipe outer diameter | 20 mm | 17 to 20 | [3, p. 62, Table 1: "XL pipe 20 mm"; whether outer or nominal is not stated]; [4, p. 6170]: PE-XL inner diameter 16 mm at 200 mm pitch, 12 mm at 150 mm pitch (wall not stated); 17 is part A's pipe |
| Pipe axis above the aerated concrete | d_o / 2 + 1 mm | + 1 to + 4 mm | assumed (pipe lying on the layer; cover over the pipe 19 mm at the primary) |
| Pipe wall plus water side R_p' | 0.15 mK/W | 0.115 to 0.245 | A (not recomputed per spacing and flow; stated limit) |
| Room side R_top (heat up) | 0.10 m2K/W | 0.085 to 0.12 | A |
| Downward side R_bot into the heated flat below | 0.17 m2K/W | 0.13 to 0.17 | A (ISO 6946 downward flow 0.17, horizontal 0.13) |
| Room air above | 20 C | 18 to 22 | [1, p. 71: set point 20 C]; range assumed |
| Air of the heated flat below | 20 C | 18 to 22 | assumed |
| Supply temperature | 40 C | fixed | the brief; [1, p. 71] |
| Circuit heated area A_c (pipe length L = A_c / p) | 5 m2 | 3 to 8 | assumed (pipe length 20 to 100 m over the four spacings, see below) |
| Water flow rule (same for all spacings) | equal flow per m2 of heated floor, set so that the 200 mm spacing has a 5 K drop (supply minus return) | drop at 200 mm 3 to 8 K | the 5 K: [1, p. 75] reports a supply-return difference of "6 C or less" on average for the 200 mm PB specimen at 40 C (a statement about their test, not a design rule); range assumed |

For A_c = 5 m2 the pipe length is 50 m (100 mm), 33 m (150 mm), 25 m (200 mm) and 20 m (250 mm). The flow is recalibrated at every setting (the rule is
applied identically in each).

**Reported sensitivity outside the robustness rule:** the other flow rule, a fixed 5 K drop for every spacing, flow adjusted per spacing
(`kfloor_rank.py alt`). Each number in the report says which rule it uses.

### 3a. Deviations from the input gate sent to the main session (stated plainly)

- The pipe axis is d_o / 2 + 1 mm above the aerated concrete (range +1 to +4 mm), not 10 to 13 mm as the gate said: a 20 mm pipe cannot sit at 10 mm.
- R_p' is held at part A's 0.15 mK/W (range 0.115 to 0.245), not recomputed per flow and spacing as the gate said.

## 4. Model

- 2-D: `floor_core.Section` and `floor_core.Model` (imported, not edited) with the storage term removed (dt = 1e20 s): the steady section field is solved
  once, the water of a circuit is a counterflow pair of N = 64 cells, one cell of each leg at each position, exchanging heat with the section by the
  precomputed response vectors (`kfloor_core.Steady`). Mesh level 4 (hmax 1.25 mm at the pipe) for the primary, one-at-a-time and alternative runs, level 3 for the
  joint runs. Section: both walls are symmetry planes, a half pipe on each (neighbours of each pipe are legs of the other kind: a b a b).
- 3-D: tensor-product hexahedral grid, trilinear elements, own assembly (`kfloor_3d.py`), staircase void of voxels for the pipe with a Robin wall
  condition whose total conductance per metre is 1 / R_p' (spread over the voxel wall faces in proportion to their area), conjugate gradients, water by a
  fixed-point iteration. Sec. 8.

## 5. Quantities (steady; all for the circuit as one floor; exact definitions)

- **q_up** (W/m2): the mean upward heat flux from the floor surface to the room air, R_top-based: q_up = (mean surface temperature - T_air) / R_top, the mean
  over the circuit's area (2-D: all sections of the circuit and the full pitch; 3-D: the strip's top face). Also per metre of pipe: Q_up / L.
- **q_down** (W/m2): the same through the bottom face into the flat below (a loss; reported, not part of the ranking).
- **dT_s** (K): the evenness measure used for the ranking: maximum minus minimum floor-surface temperature over every position of the circuit
  (2-D: every section along the circuit and every x of the pitch; 3-D: every node of the strip's top face). It includes the pitch ripple and the
  decline of the water temperature along the circuit. **dT_pitch** (K) is reported beside it: the largest spread across one pitch in a single section.
- Surface mean and maximum temperature (C) and the water drop (supply minus return, K). Reported against the 29 C figure the brief names for EN 1264
  (standard not opened, not re-opened); that figure is a comparison line, not part of any verdict.
- Context only, never a verdict: Cho et al. measured a surface spread of 12.6 K at 40 C for the 200 mm PB specimen [1, p. 72, Table 2: eight points,
  2 m x 2 m specimen, bare surface, intermittent control, 60 h]. The model's dT_s at 200 mm will be printed beside it, with these differences.
  Cho's Table 5 "W/m2" outputs [1, p. 78] are not plausible as W/m2 and are not used.

## 6. Ranking rule, defined in advance

- Heat output order: spacings sorted by q_up, largest first. Evenness order: sorted by dT_s, smallest first. Both are reported with the margins
  (differences between neighbours, absolute and relative, next to the 2-D mesh GCI of sec. 9).
- **Top pick:** if the same spacing is first in both orders it is "the top pick". If not, there is no single top pick; the 3-D check then runs on
  the first of each order and on the last of the q_up order (at most three spacings), and the report says so.
- **Low-ranked spacing for the 3-D check:** the last spacing in the q_up order (the lowest heat output).
- q_up per area is the ranking quantity, as the brief asks. A closer spacing needs more pipe for the same area; the report gives q_up per metre of
  pipe beside it and does not rank on it.
- Robustness (Kay's rule): the ranking "holds" only if both full orders (all four spacings) are the same at the primary setting and at every one-at-a-time
  setting (each input at each end of its range, sec. 3; the flow rule recalibrated in each; 27 settings and the primary). Otherwise it is "not decidable under the
  protocol", the report lists which setting changes which pair, and by how much. Joint variation (campaign 12's design): (a) a 128-point scrambled
  Sobol design (seed 1111) over all 17 varied inputs, (b) all 64 corners of the six inputs whose one-at-a-time setting changed the smallest relative
  q_up gap between neighbouring spacings most (the rule is coded in `kfloor_rank.py joint`), mesh level 3. Joint results are reported
  as counts of settings holding / failing; they do not change the verdict of the one-at-a-time rule.

## 7. Runs (all steady, 2-D)

`rank-primary` (four spacings), `rank-oat` (28 settings including the primary, x four spacings, flow rule recalibrated in each), `rank-alt` (fixed 5 K drop), `rank-joint` (192
settings), then the 3-D selection. 2-D solves take a fraction of a second each and 0.2 GB.

## 8. The 3-D check

- **Domain:** a strip x in [0, p] (the pitch, symmetry planes with a half pipe on each, as in the 2-D section) times y in [0, 0.5 m] along the pipes,
  the full height of the floor. The legs run up one wall and back down the other (counterflow pair, cells N = 2 n_y), the turn at y = 0.5 m carries
  no heat. Ends are adiabatic. The strip's water flow is f0 x p x 0.5 m per hour (the domain holds half pipes, so half the circuit's flow), where f0 is the
  flow per area of the primary calibration; the water drop of the strip then equals that of the full circuit (5 K at 200 mm). The 2-D reference of the
  same strip is the circuit model with A_c = 2 p x 0.5 m, N = 2 n_y and the same flow per area.
- **Why this domain:** it is the smallest that still has what the section cannot: heat conduction along the pipe, the three-dimensional spreading of
  a voxel pipe in a real mesh, and a water temperature that falls by the full circuit drop along 1 m of pipe (a steeper axial gradient than a room
  circuit has, so axial conduction is exaggerated: a conservative test). **Not covered: the bends** (their heat and the sharper temperature field
  around them) **and the manifold end**. A bend at 100 mm pitch would have a radius of 50 mm, below the 5 diameters of common practice; this is a
  property of the 100 mm spacing that the section cannot show and this check does not either. The layout is assumed: a counterflow pair of legs
  (a spiral-like double pipe); a serpentine with the same pitch and drop per leg is not run.
- **Meshes:** nominal cell sizes 7.5, 5.0 and 3.33 mm (ratio 1.5), z refined to the same size in the aerated concrete and the mortar. Observed
  order and GCI per Celik et al. [5] as `gci_mesh.triplet`. Memory: measured at p = 250 mm, 0.30 GB (50.6k nodes), 0.76 GB (153.5k), 3.27 GB (536k nodes);
  the first two points had predicted 2.4 GB for the third (36 % low), so the estimate was raised to 6.6 GB per million nodes beyond the second level.
  A 2.5 mm level at p = 250 mm (about 1.2 million nodes) is estimated at about 7.9 GB, at the 8 GB budget: **not run**.
- **Selection:** by the rule of sec. 6 from `rank-primary.json` (`kfloor_run3d.py select`).
- **Agreement rule, fixed now:** the 3-D check agrees if all of: (i) the 3-D order of the selected spacings equals the 2-D order in q_up and in dT_s
  (finest 3-D level against the 2-D primary); (ii) for each selected spacing |q_up(3-D) - q_up(2-D)| / q_up(2-D) <= 3 %; (iii) |dT_s(3-D) - dT_s(2-D)| /
  dT_s(2-D) <= 10 %. Otherwise "disagrees" with the item that failed. The bands were chosen after the 200 mm check had shown 0.3 to 1.2 % and 2 to 3 % at the
  three levels (sec. 2); they are about three times larger. The report also gives the 3-D mesh GCI of both quantities, and says "not decidable by this
  3-D check" for an order whose 3-D gap is smaller than twice the GCI.
- **Reported, outside the rule:** the 3-D strip at the finest level for the other spacings too (`extra3d-*`).

## 9. Verification ladder (model only, before the hash; `results/11B/runs/verify-*.json`, `queue.log`)

| Check | Result | Accept |
|---|---|---|
| pipe-free stack against the series resistances, 2-D four levels, 3-D three levels | worst 2.6e-12 (2-D), 8.2e-12 (3-D) relative | 1e-8 |
| closed-form periodic line source in a homogeneous strip, 2-D, 4 levels, pitches 100, 200, 250 mm | level 4: 2.1e-3, 2.5e-4, 9.6e-5 (at 100 mm the level-3 value is 1.1e-3: the closed form takes the flux uniform around the pipe, which is less exact for a 20 mm pipe in 100 mm) | 1.5 % at level 4 |
| 2-D circuit mesh study, levels 1 to 4, pitches 100, 200, 250 mm, fixed flow 16.4 l/h/m2: level 4 against 3 | q_up 1.6e-4, 4.7e-4, 6.8e-4; dT_s 1.4e-3, 2.1e-3, 2.7e-3 relative; GCI of the finest level q_up 1.4e-4, 3.1e-4, 4.5e-4; dT_s 1.7e-3, 1.3e-3, 1.6e-3 | report |
| energy balance of the 2-D circuit (water = up + down) | worst 1.1e-12 | 1e-6 |
| 3-D against 2-D, straight pipe (thin strip, uniform water 35 C), pitches 100, 200, 250 mm, cells 10, 5 and 3.3 mm | q_up 0.23 % to 0.93 %, dT_s 0.09 % to 6.6 % (finest: 0.35, 0.64, 0.67 % and 0.09, 0.48, 0.57 %): the voxel pipe against the conforming mesh | report; band sec. 8 |
| 3-D strip with the water drop against the 2-D circuit model, 200 mm, three levels | q_up 1.2, 0.34, 0.47 %; dT_s 2.8, 2.0, 2.1 %; water vs slab energy balance 2.6e-8; 3-D GCI q_up 1.0 % | report; band sec. 8 |
| memory | sec. 8 | per-solve budget 8 GB |

All pass. They verify the discretisation and the code, not the physics. The voxel pipe is a different representation of the pipe from the conforming 2-D mesh
(the 2-D hole has a non-uniform wall temperature, the voxel pipe a staircase wall with a uniform conductance density); the straight-limit rows measure the effect.

## 10. Runs, memory, hashed scripts

Memory rules of the brief, verbatim: the guard kills every process matching `(scripts/(kfloor|floor)_|warp-fem/\.venv/bin/python)` when their combined
memory reaches 36 GB; every script is `scripts/kfloor_*.py`, started as `.venv/bin/python scripts/kfloor_...` from `warp-fem/`. Per-solve budget 8 GB; peak RSS
measured with `/usr/bin/time -l` on the coarsest mesh and extrapolated before every finer one; `memory_pressure | tail -1` shows at least 45 % free before each
start; parallel runs only if the estimated peaks sum to at most 24 GB, at most 3 workers with 4 threads each, a run estimated above 8 GB runs alone (6 threads);
a measured peak more than 30 % over its estimate raises the estimates of similar runs (done, sec. 8); no sudo, nothing installed; Blender only when no solve runs;
after a crash or reboot nothing is relaunched. The runs here are serial (one worker, 4 threads); 2-D runs 0.2 GB, 3-D runs 0.3 to 3.3 GB.
Log: `results/11B/queue.log` (`floor_runlog.sh`, one start and one done line per run).

Post-hash plan: `scripts/kfloor_queue.sh 2d` (rank-primary, rank-oat, rank-alt, rank-joint, select3d), then `scripts/kfloor_queue.sh 3d` (per selected spacing three
3-D levels, `judge3d`, `extra3d-*`). Estimated 10 to 15 minutes in all.

Scripts hashed with this protocol: `kfloor_core.py`, `kfloor_3d.py`, `kfloor_verify.py`, `kfloor_rank.py`, `kfloor_run3d.py`, `kfloor_queue.sh`, `floor_core.py` (imported),
`floor_verify.py` (imported for `line_source_g`), `gci_mesh.py` (imported), `floor_runlog.sh`. No script is edited after the hash; a fix is an amendment with old and new hashes and the full diff.

## 11. Not allowed after the first ranking run

Changing a band, a range, a rule, the selection, the primary values, the settings list, the flow rule, the model, or dropping a reported item. Anything decided
after the hash is labelled "post-hoc".

## 12. Limits (stated before the result)

- Model only; nothing is validated. The notice 2015-319 was not opened: the layer table is Cho et al.'s quotation [1, p. 70] and gives minima ("or more");
  attempts: molit.go.kr pages ended in "too many redirects", law.go.kr returned a service-outage page and "not found" for the Korean address, three searches
  found no page with the number. Whether the notice's wording matches Cho's table is unknown.
- Material properties of the concrete and the cushion are assumed; the aerated concrete range is from one measurement paper [2] at higher densities than assumed;
  the mortar, R_top, R_bot, R_p' come from part A. ISO 6946, ISO 10456 and EN 1264 were not opened.
- R_p' is held at part A's value in all spacings (the water-side resistance varies with the flow per pipe and the bore; it is varied in its range alone).
- Steady state, no furniture, no floor covering (bare mortar, as Cho et al. [1]); a covering would shift every number and may change the evenness.
- One circuit shape (counterflow pair of legs, A_c per circuit assumed); no bends in 3-D; the strip's axial gradient is steeper than a room's.
- Heat output is per area of heated floor with equal flow per area; at equal pipe length the ranking by q_up per metre of pipe would differ in kind.

## References

[1] J. Cho, B. Park, Y. Lee and W. Chong, "Experimental study on a low-temperature hot water capillary radiant floor heating system" (in Korean), *Korean J. Air-Cond. Refrig. Eng.*, vol. 30, no. 2, pp. 68-82, 2018, doi: 10.6110/KJACR.2018.30.2.068.
[2] H.-S. Kim, S.-H. Lee, J.-S. Sun and J.-M. Kim, "Physical properties of lightweight foamed concrete by lightweight aggregate and foaming agent type" (in Korean), *J. Korea Concr. Inst.*, vol. 28, no. 4, pp. 435-444, 2016, doi: 10.4334/JKCI.2016.28.4.435.
[3] T.-G. Lee, J.-Y. Lee, M.-J. Song and S.-W. Kim, "Comparison of thermal characteristics of new Han-ok floor heating for applying modern on-dol system" (in Korean), *J. KIEAE*, vol. 13, no. 3, pp. 61-?, 2013, doi: 10.12813/kieae.2013.13.3.061 (end page not recorded).
[4] D.-K. Bai, J.-B. Kim and H.-S. Kim, "Experimental study on consumption of energy and heating efficiency in floor water heating system using ondol panel of double metal rendering" (in Korean), *J. Korea Acad.-Ind. Coop. Soc.*, vol. 13, no. 12, pp. 6167-6175, 2012, doi: 10.5762/KAIS.2012.13.12.6167.
[5] I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *J. Fluids Eng.*, vol. 130, no. 7, art. 078001, 2008.
[6] Campaign 11 protocol and report: `results/11-protocol.md`, `results/11-annex71-floor.md` (inputs marked "A", with the standards they cite: ISO 6946, EN 1264-2 and -4, not re-opened).
