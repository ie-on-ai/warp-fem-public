# 11B: pipe spacings on the Korean standard floor (campaign 11, part B), exploration

2026-11-30 KST. **Exploration, model only, not validated.** Protocol `results/11-protocol-B.md`, SHA-256
`d6a44e1d207ece11353f9b1fdb5ab817dcb408f8f69d3e9a23cc1d67034fc3f1`, written to `results/11B/protocol.sha256` at 04:12:57 KST (2026-11-29T19:12:57Z), protocol
file modified 04:12:53, first ranking run after 04:13:00 (`results/11B/queue.log`). Hashed scripts: `kfloor_core.py`, `kfloor_3d.py`, `kfloor_verify.py`,
`kfloor_rank.py`, `kfloor_run3d.py`, `kfloor_queue.sh`, imported `floor_core.py`, `floor_verify.py`, `gci_mesh.py`, `floor_runlog.sh`. No measurement of this
floor exists; nothing here is validated.

## Result

| Question | Outcome |
|---|---|
| Ranking by heat output q_up (2-D, equal flow per m2, 40 C supply) | **100 > 150 > 200 > 250 mm**; holds at the primary setting and at all 27 one-at-a-time settings (28 of 28) and at all 192 joint settings |
| Ranking by surface evenness dT_s (smaller is better) | **100 < 150 < 200 < 250 mm**; same: 28 of 28 one-at-a-time, 192 of 192 joint |
| Top pick (rule of sec. 6) | **100 mm** is first in both orders: a single top pick. Low-ranked for the 3-D check: 250 mm |
| 3-D check (100 and 250 mm) | **agrees** with its rule: same order in q_up and dT_s, q_up within 0.3 % and 0.5 % (band 3 %), dT_s within 5.3 % and 1.7 % (band 10 %) |
| Robustness verdict (the author's rule: the ranking holds if it holds at every one-at-a-time setting) | **holds** within the protocol's ranges |

The order is the one geometry suggests (closer pipes give more heat and a flatter surface); what the run adds is the size of the margins and that none of 17 inputs
over its range overturns them. It does not say the numbers are right: the aerated-concrete, cushion and concrete conductivities are assumed or from one paper at other densities, and the model has no
bare-floor measurement to meet.

## 1. Input gate (sent to the main session before building; the main session's answers applied)

Sources opened: Cho et al. [1] (PDF, pp. 70, 71, 72, 75, 78), Kim et al. [2], Lee et al. [3], Bai et al. [4]. **The MOLIT notice 2015-319 was not opened.**
Cho's p. 70 and Table 1 quote it ("Standard floor slab configurations ... MOLIT Public Notice 2015-319": concrete slab 210 or more, cushioning material 20 or more,
aerated concrete 40 or more, finishing mortar 40 or more mm; text: "국토교통부고시 표준바닥구조(제2015-319호 제4조)를 기준으로 제작하였다 ... 총 310 mm"). So the
floor is "the layer table as Cho et al. quote it (minima), from MOLIT notice 2015-319 art. 4, notice not opened" and is secondary everywhere.
Attempts to open the notice: molit.go.kr notice pages (`m_46/dtl.jsp?r_id=4378`, `r_id=3990`, `r_id=4235`, `I0204/m_45/dtl.jsp?idx=13276`): "too many redirects"; law.go.kr (first
attempt): service-outage page and "not found" for the Korean address; three web searches found no page with the number. **Retry before this report (law.go.kr,
2026-11-30):** the search list opened (one result, 국토교통부고시 제2023-494호, 2023-08-28, "공동주택 바닥충격음 차단구조 인정 및 검사기준", amended in part) but it shows only the list entry,
not the rule text, and the detail page returned empty panels. So the article was not read and I cannot say whether the notice's table matches Cho's, or whether 2015-319 is an
earlier version of that rule. All inputs, with sources and ranges, are in the protocol sec. 3. Deviations from the gate (protocol sec. 3a): the pipe axis is d_o/2 + 1 mm
(not 10 to 13 mm; a 20 mm pipe cannot sit at 10 mm), R_p' is held at part A's 0.15 mK/W (range 0.115 to 0.245), not recomputed per flow.

## 2. Protocol

`results/11-protocol-B.md`. Quantities, ranking rule, top pick, robustness settings (27 one-at-a-time plus primary; 128-point Sobol and 64 corners jointly), the 3-D domain, bands and
the verification ladder are defined there. Seen before the hash (protocol sec. 2): the 200 mm reference floor at the default inputs, the 3-D check at 200 mm; the 100 and 250 mm absolute values in the verification JSONs were not read.

## 3. Verification (model only, before the hash; protocol sec. 9)

Pipe-free stack against the series resistance 2.6e-12 (2-D) and 8.2e-12 (3-D); closed-form line source at level 4: 2.1e-3 (100 mm), 2.5e-4 (200 mm), 9.6e-5 (250 mm); 2-D circuit mesh
study: GCI of q_up 1.4e-4 to 4.5e-4, of dT_s 1.3e-3 to 1.7e-3 (3 pitches), energy balance 1e-12; 3-D against 2-D, straight pipe: q_up 0.23 to 0.93 %, dT_s 0.09 to 6.6 % (finest 0.09 to 0.57 %); 3-D strip with the drop
against the 2-D circuit model at 200 mm 0.3 to 1.2 % and 2 to 3 %. All as the protocol states. The 2-D numerical uncertainty is therefore far below every margin below.

## 4. 2-D ranking (primary setting; equal flow per m2, 16.39 l/h/m2, set for a 5 K drop at 200 mm; A_c = 5 m2; `rank-primary.json`)

| Spacing | q_up W/m2 | q_up per m pipe W/m | q_down W/m2 | dT_s K | dT_pitch K | surface mean C | surface max C | water drop K | pipe length m |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 109.9 | 11.0 | 13.0 | 2.94 | 2.90 | 31.0 | 33.3 | 6.48 | 50.0 |
| 150 | 97.3 | 14.6 | 11.5 | 4.31 | 4.30 | 29.7 | 32.9 | 5.74 | 33.3 |
| 200 | 84.7 | 16.9 | 10.0 | 5.85 | 5.84 | 28.5 | 32.5 | 5.00 | 25.0 |
| 250 | 73.7 | 18.4 | 8.7 | 7.24 | 7.24 | 27.4 | 32.3 | 4.35 | 20.0 |

Margins between neighbours: q_up 12.6, 12.6 and 11.0 W/m2 (13 %, 14 %, 13 % of the lower value); dT_s 1.38, 1.53 and 1.39 K. Per metre of pipe the order is reversed (the closer spacing
uses 2.5 times the pipe of 250 mm): 11.0 against 18.4 W/m; the protocol ranks per area. The surface maximum is 32.3 to 33.3 C and the mean 27.4 to 31.0 C at every spacing; against the 29 C
figure the brief names for EN 1264 (standard not opened, comparison line only) the maximum exceeds it everywhere and the mean at 100 and 150 mm: a bare mortar at 40 C supply, no covering, 20 C room.
The 100 mm floor sends 13 W/m2 downward, 12 % of its upward heat (a loss into the flat below in this model).
Outside the rule, with the other flow rule (a fixed 5 K drop for every spacing, flow adjusted; `rank-alt.json`): q_up 116.6, 99.9, 84.7, 72.2 W/m2; dT_s 2.44, 4.13, 5.85, 7.33 K; same two orders.
**Context, not validation:** Cho et al. measured a spread of 12.6 K at 40 C for the 200 mm PB specimen [1, p. 72, Table 2]; the model gives 5.85 K at 200 mm. The specimens differ (2 m x 2 m, 8
points, bare surface, intermittent control over 60 h, a different hot-water flow and a maximum of 35 C or more [1, p. 72]), and the model is steady with a circuit of 5 m2; the two numbers are not comparable and the difference
is not explained here. If anything it says the model's spread for the 200 mm floor is a lower figure than the one measured in a different setting.

## 5. Robustness

One at a time (`rank-oat.json`, flow rule recalibrated in each setting): **28 of 28 settings (primary and 27) give the same q_up order and the same dT_s order**. Ranges of the four spacings over all
settings: q_up 92.5 to 123.9 (100), 85.1 to 109.5 (150), 74.1 to 95.3 (200), 64.5 to 83.0 W/m2 (250); dT_s 2.14 to 4.37, 3.60 to 5.23, 4.97 to 6.45, 6.27 to 7.83 K. The smallest relative q_up gap between neighbouring spacings
is 9.2 to 12.6 % of the mean (across settings), the smallest dT_s gap between neighbours 0.86 K. Joint (`rank-joint.json`, level 3): 128 Sobol and 64 corner settings, **192 of 192 hold both orders**; the six inputs picked by the
rule are drop200, R_top, lambda_mortar, th_mortar, R_p' and T_below; the smallest joint neighbour gaps are 4.0 W/m2 in q_up and 0.46 K in dT_s.
The ranking therefore "holds" under the protocol's rule. This says the order is insensitive to the assumed inputs in their ranges; the ranges for the aerated concrete, cushion and concrete conductivity are the weakest part.

## 6. 3-D check (`judge3d.json`; three levels 7.5, 5.0, 3.33 mm; strip 0.5 m with half pipes on the symmetry planes, counterflow pair, adiabatic turn)

| Spacing | q_up 3-D | q_up 2-D (same strip) | rel. diff | dT_s 3-D | dT_s 2-D | rel. diff | 3-D GCI q_up, dT_s |
|---|---|---|---|---|---|---|---|
| 100 | 109.77 | 110.06 | 0.3 % | 2.83 | 2.99 | 5.3 % | 0.63 % (not supported: non-monotone), 0.04 % |
| 250 | 73.46 | 73.84 | 0.5 % | 7.15 | 7.27 | 1.7 % | 1.45 % (not supported), 0.08 % (not supported) |

Order of the two in q_up and in dT_s equals the 2-D order; both bands hold; **agrees**. The 3-D gaps between the two spacings (36 W/m2, 4.3 K) are far above twice any GCI. Also run, outside the rule (`extra3d-*`): 150 mm q_up
97.1 (2-D 97.5), dT_s 4.22 (4.35); 200 mm 84.5 (84.9) and 5.76 (5.88); the 3-D strip's four values keep the order. **What this check does not cover:** the bends (the turn is adiabatic;
a bend at 100 mm pitch would have a 50 mm radius, under the usual five pipe diameters), the manifold end, a serpentine layout. The 3-D bands were set after the 200 mm check (which is not one of the two selected spacings).
The pipe in 3-D is a staircase void with a uniform conductance density, not the conforming 2-D hole: 100 mm shows the largest dT_s difference (5.3 %).

## 7. Memory and timings

All runs serial, 4 threads, free memory 81 % at every start. 2-D runs 0.17 to 0.20 GB, 8 to 16 s for the one-at-a-time and joint sets; 3-D runs 0.38 GB (100 mm, 5 mm cells) to 1.40 GB (100 mm, 3.33 mm), 0.30, 0.76 and 3.27 GB for 250 mm (7.5, 5, 3.33 mm); the 200 mm run 2.63 GB. The 3.27 GB run was
measured 36 % over the estimate from the first two levels (2.4 GB); the estimate was raised in the protocol before the hash, and the 2.5 mm level at 250 mm (about 7.9 GB estimated) was not run. The post-hash queue took about
1 min 54 s for the 2-D stage (04:13:00 to 04:13:29) and 1 min 23 s for the 3-D stage (04:13:33 to 04:14:56). 2-D first, `rank-primary` finished before 04:13:02.

## 8. What failed, what deviated

- First hash chain: after writing the hash file the chain stopped at a BSD `stat` call (my command, nothing run); the queue was started in a second command after checking mtime <= hash time. No run started before the hash.
- Deviations from the input gate: the two in protocol sec. 3a; the 100 and 150 spacings' circuit lengths (50 and 33 m for A_c = 5 m2) are assumed, not sourced.
- The 3-D mesh study's GCIs are "not supported" for q_up at both spacings (non-monotone voxel error) and for dT_s at 250 mm; the difference between 3-D levels is below 0.7 % in q_up and about 0.1 % in dT_s at the finest.
- No failed runs, no guard kill.
- Dry code-path tests (200 mm only) are in `results/11B/dry/`, not part of the result.

## 9. Limits

Model only. The notice was not opened; the layers are minima as quoted. Cushion and concrete conductivity assumed; aerated-concrete range from one paper at densities above the value taken. ISO 6946, ISO 10456 and
EN 1264 were not opened (values via part A). Steady state, bare mortar, one room temperature, one circuit shape; R_p' constant; equal flow per area; no bends in 3-D. Cho's measured 12.6 K spread at 200 mm is far above the model's
5.85 K and this is not resolved.

## Files

`results/11-protocol-B.md`, `results/11B/protocol.sha256`, `results/11B/queue.log`, `results/11B/footguard.log`, `results/11B/runs/` (`rank-primary.json`, `rank-oat.json`, `rank-alt.json`,
`rank-joint.json`, `select3d.json`, `solve3d-*.json`, `extra3d-*.json`, `judge3d.json`, `verify-*.json`, `mem-*.json`, logs and `.time` files), `scripts/kfloor_*.py`, `scripts/kfloor_queue.sh`.
Git-ignored: `results/11B/private/` (the downloaded papers and their text; third-party material).

## References

[1] J. Cho, B. Park, Y. Lee and W. Chong, "Experimental study on a low-temperature hot water capillary radiant floor heating system" (in Korean), *Korean J. Air-Cond. Refrig. Eng.*, vol. 30, no. 2, pp. 68-82, 2018, doi: 10.6110/KJACR.2018.30.2.068.
[2] H.-S. Kim, S.-H. Lee, J.-S. Sun and J.-M. Kim, "Physical properties of lightweight foamed concrete by lightweight aggregate and foaming agent type" (in Korean), *J. Korea Concr. Inst.*, vol. 28, no. 4, pp. 435-444, 2016, doi: 10.4334/JKCI.2016.28.4.435.
[3] T.-G. Lee, J.-Y. Lee, M.-J. Song and S.-W. Kim, "Comparison of thermal characteristics of new Han-ok floor heating for applying modern on-dol system" (in Korean), *J. KIEAE*, vol. 13, no. 3, pp. 61-?, 2013, doi: 10.12813/kieae.2013.13.3.061 (end page not recorded).
[4] D.-K. Bai, J.-B. Kim and H.-S. Kim, "Experimental study on consumption of energy and heating efficiency in floor water heating system using ondol panel of double metal rendering" (in Korean), *J. Korea Acad.-Ind. Coop. Soc.*, vol. 13, no. 12, pp. 6167-6175, 2012, doi: 10.5762/KAIS.2012.13.12.6167.
[5] I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *J. Fluids Eng.*, vol. 130, no. 7, art. 078001, 2008.

## 10. Amendment A1: the 3-D check with a serpentine U-bend (2026-11-30)

**Exploration, model only, not blind (the no-bend 3-D results above were known), not validated.** Amendment `results/11B-amendment-A1.md`, SHA-256 in `results/11B/amendment-A1.sha256` (written 04:40:08 KST; amendment file
modified 04:40:08.03, hash file 04:40:08.16, first bend run 04:40:10 on a selected spacing; `results/11B/queue.log`). The hashed protocol B and its outcome above are unchanged. The author asked for the bend; gmsh 4.15.2 (GPLv2+, Python API [6]) was
installed in `warp-fem/.venv` by the main session; nothing else was installed. The instruction to use adiabatic symmetry planes came from the main session, not from the author.

**Model.** A single serpentine U: x in [0, 2p] with full tubes at p/2 and 3p/2 and adiabatic lateral planes (the neighbours of a leg are mirror images of it at the same water temperature: in a real serpentine they have other
temperatures), straight legs 3.5 p, a 180 degree bend of radius p/2 carrying the full circuit flow, tetrahedral P1 on gmsh meshes (three levels h_p = 6, 4, 2.67 mm), water falling along the whole path including the bend. Domain
0.2 x 0.42 m (100 mm) and 0.5 x 1.02 m (250 mm). **R = 50 mm at 100 mm pitch is below common practice** (about five pipe diameters). Verification at 200 mm (not a selected spacing) before the hash: energy balance 1.3e-8; straight limit
with uniform water 0.1 to 0.4 % in flux and 0.5 to 1.7 % in spread against the 2-D section; mesh study GCI of q_up 0.24 %; memory 2.84 GB at the finest level (`bend-verify-serp/summary.json`). The earlier branched-layout draft
(`bend-verify/`) was superseded and never hashed.

**Rule (changed twice by the main session before the hash, after the 200 mm verification had shown first the bend-zone density effect and then the arrangement effect).** (a) The bend model's order of 100 against 250 mm equals the 2-D order
in whole-domain q_up and dT_s; (b) in the straight window y in [p, 2p] (at least 1.5 p from the bend) the bend model with the water drop is within 3 % in q_up and 10 % in dT_s of the no-bend strip in the same arrangement, domain and flow.

| Result (finest level, h_p = 2.67 mm) | 100 mm | 250 mm |
|---|---|---|
| (a) whole-domain q_up, bend model (2-D circuit of the same pipe) | 111.3 (109.9) W/m2 | 75.5 (73.8) W/m2 |
| (a) whole-domain dT_s, bend model (2-D) | 4.46 (2.95) K | 9.22 (7.27) K |
| order of 100 against 250 in q_up and dT_s, bend model against 2-D | same (100 > 250; 100 < 250) | same |
| (b) window, bend against no-bend strip: q_up, dT_s | 0.011 %, 0.28 % | 0.17 %, 0.45 % |
| **Verdict** | **agrees**: (a) and (b) hold at both spacings | |

**Reported, not judged.**
- *Layout effect.* The window against the 2-D section at the local water temperatures: q_up within 0.04 % (100) and 0.12 % (250), but the spread is 81 % above the section at 100 mm and 9.3 % at 250 mm. It is the same with and without the bend
  (no-bend strip: 100 mm 4.46 K, 250 mm 7.76 K, whole domain), so it is the arrangement: the 2-D section is a counterflow (spiral-like) arrangement with alternating neighbours, the 3-D U is a serpentine whose adjacent legs carry, between them, the
  whole circuit's drop (as protocol B's strip did): the legs differ by 4.1 K (38.44 and 34.35 C) in the window at 100 mm and by 2.7 K at 250 mm, and the surface spread follows. The surface spread depends on serpentine against spiral: a result in its own right,
  not a property of the bend, and one that the 2-D ranking (a spiral) does not contain. The whole-domain dT_s of the bend model is 51 % (100 mm) and 27 % (250 mm) above the 2-D value for this reason and for the domain margins.
- *Bend against no-bend, whole domain:* q_up +0.07 % (100 mm) and +1.5 % (250 mm); dT_s +0.01 % and +18.8 %; the water drop 6.44 and 4.24 K (no-bend 6.43 and 4.18). At 250 mm the larger spread (9.22 against 7.76 K) comes from the bend zone and from the cold
  outer corner of the domain (23.9 C at x = 0.5, y = 1.02, far from every pipe); it is partly an artefact of the adiabatic margins. Against protocol B's voxel strip (half pipes, 0.5 m): q_up 109.8 and 73.5, dT_s 2.83 and 7.15 K: a different domain, shown for reference.
- *Hot and cold spots.* 100 mm: the hottest point of the whole domain is at the inlet end of leg a, the adiabatic cut (33.6 C at x = 0.047, y = 0), the bend zone's maximum is 32.10 C, **1.05 K below** the window's (33.14 C): no hot spot at the bend; the coldest
  point 29.14 C at the lateral plane at the cut end. 250 mm: the bend-zone maximum is 33.11 C at the apex of the bend (x = 0.25 m, y = Ly), **1.03 K above** the window's maximum (32.08 C); the coldest point is the outer corner above.
- *Bend excess heat:* 100 mm -0.02 W (the bend zone's mean q_up, 110.1 W/m2, is a little below the window's 111.5; equivalent length -0.002 m); 250 mm +0.54 W, equivalent to 0.029 m of straight floor of width p, i.e. 1.0 % and 0.6 % of the heat of a leg of 3 m and 5 m (formula only; 100 mm: -0.06 % and -0.03 %).
- *Mesh GCI (Celik et al. [5]; h = (V / tetrahedra)^(1/3)):* whole-domain q_up 1.1 % (100 mm) and 0.32 % (250 mm); dT_s 2.3 % (not supported, oscillatory) and 0.009 %; bend-zone maximum temperature 0.04 % and 2e-5.

**Memory and timings.** Peak RSS of the finest solve 1.27 GB (100 mm) and 4.49 GB (250 mm; estimated 3.95 GB from the 200 mm fit, 14 % over, below the 30 % trigger; budget 8 GB). The queue took 3 min 45 s (04:40:08 to 04:43:53), serial, free memory
81 % at every start. No failed runs, no guard kill. The tetrahedral no-bend strip with the drop at 200, 100 and 250 mm differs from the 2-D circuit model by 0.8 %, 1.2 % and 0.7 % in q_up (`straight-*`).

**What this check does and does not say.** The bend does not change the straight part of the floor (window within 0.5 % of the no-bend strip), adds little heat (about 0.5 W per bend at 250 mm, about 1 % of a 3 m leg), puts a hot spot of about 1 K at the apex of
the 250 mm bend and none at the 100 mm bend, and does not reverse the ranking. It does not cover a real serpentine's neighbour temperatures, the manifold end, or a bend of radius other than p/2; the layout result (spread differs with serpentine against spiral)
is stated above and is not part of the 2-D ranking.

[6] C. Geuzaine and J.-F. Remacle, "Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities," *Int. J. Numer. Methods Eng.*, vol. 79, no. 11, pp. 1309-1331, 2009; gmsh 4.15.2, GPLv2+.

## 11. Corrections (2026-11-30)

- "Below common practice (about five pipe diameters)" for the 50 mm bend radius at 100 mm pitch has no source: no
  reference for the five-diameter figure was opened in this campaign; it came from the main session's instruction for
  the bend check. It also appears in the hashed `results/11-protocol-B.md` (line 134) and `results/11B-amendment-A1.md`
  (line 34), which stay unchanged. "Common practice" itself has no opened source either, so the whole comparison is
  unsourced: read only the radius itself (R = p/2 = 50 mm at 100 mm pitch); whether a pipe can take it is a question
  for the pipe's data sheet, which was not opened. No result or verdict depends on it.

## Erratum, 2026-12-02

Protocol B (`results/11-protocol-B.md` line 43, hashed, left unchanged) gives reference [4] as "Bae et al. 2012"; the
first author is Bai, as in protocol B's own reference list (line 202) and in this report's [4]. Found by the catalog
trial sort; no result depends on it.
