# 11: hydronic ground-floor circuit against IEA EBC Annex 71 Twin House O5 (part A)

2026-11-29 KST. Protocol `results/11-protocol.md`, SHA-256 `c508f229d02373e9193e7127bd6a1c10a88ddcc768aae43195e387243864dff6`, written to
`results/11/protocol.sha256` at 2026-11-29 01:26:58 KST (16:26:58 UTC); recorded hash matches the file (campaign_status.py MATCH), all ten hashed scripts
still match their recorded hashes. First comparison run (`cmp-primary`) started 01:27:15. Data: Kersken and Strachan [1], CC BY-SA 4.0;
everything derived from them is in `results/11/private/` (git-ignored); this file holds aggregate derived numbers only. One house, one room type, one winter
month is one case.

## Result

| Verdict (comparison period 2019-01-04 to 2019-01-18, 14 days, uncalibrated, robustness rule over 20 settings) | Outcome |
|---|---|
| **Fit for prediction** (P1 heat, P2 return temperature) | **not decidable under the protocol**: P1 agrees; P2 holds at the primary setting but fails at 4 of 20 settings, narrowly |
| **Fit for screening** (S1 order, S2a to S2d setpoint steps) | **fit**: all five items agree at the primary setting and at every setting |
| Reported secondary, in neither verdict: P3 downward flux at the cellar ceiling | **disagrees**: fails at the primary setting and at every setting; the model is about 0.65 W/m2 below the measurement |

What was seen before the hash (the protocol's list, sec. 1): no outcome value (no measured return temperature, delivered heat or
flux); the model's check-period predictions, the input channels and five input columns of the full2 file were seen. So the prediction
is blind to the measured outcomes only, not to the model's own behaviour. Anything below marked "post-hoc" was decided or looked at
after the hash.

Items at the primary setting (measured, ours):

| Item | Measured / ours | Band | Primary | Across the 20 settings |
|---|---|---|---|---|
| P1 total heat ratio model / measured | 1.00 (0.997) | 0.85 to 1.15 | pass | 0.937 to 1.047 |
| P1 days within 0.75 to 1.25 | 12 of 14 (0.857) | at least 85 % (12 of 14) | pass, exactly at the limit | 12 of 14 in 18 settings, 14 of 14 in `Rp-hi`, 13 of 14 in `delay` |
| P2 return temperature, 1554 steady-flow pairs: median difference | +0.21 K | within +-0.5 K | pass | +0.01 to +0.48 K |
| P2 90th percentile of the absolute difference | 0.87 K | at most 1.0 K | pass | 0.68 to 1.21 K; above 1.0 K in `Rp-hi` 1.21, `Rtop-hi` 1.02, `fscale-hi` 1.01 and `lamscr-lo` 1.00 (just over) |
| S1 Spearman of the 14 daily heats | 0.965 | at least 0.80 | pass | 0.947 to 0.982 |
| S2a/b up-step (06:00): mean change model / measured | +1579 W / +1798 W, ratio 0.88 | sign, ratio 0.70 to 1.40 | pass | ratio 0.82 to 0.92 |
| S2c/d down-step (23:00), protocol window (23:00, 02:00] (post-hoc, sec. 11) | -791 W / -924 W, ratio 0.86 (the hashed code's (23:00, 03:00]: -801 W / -945 W, 0.85) | same | pass | ratio 0.79 to 0.90 (code: 0.79 to 0.89) |
| P3 (secondary): mean daily downward flux | 0.94 vs 1.59 W/m2, difference -0.65; Spearman of the daily means 0.96; 8 of 14 days within 0.60 W/m2 | mean within 0.40, 12 of 14 days, Spearman at least 0.70 | fail (mean and days) | mean difference -0.50 to -0.79 in every setting |

So the model predicts the delivered heat of the three living circuits over two weeks to within 0.3 % in total (by chance partly: see the day pattern below; and partly because the measured channel reads below zero at zero flow, -14.6 kWh, sec. 11), its daily
order (Spearman 0.97) and its response to the setpoint steps (ratios 0.86 and 0.88), and its return temperature to within 0.2 K in the median; the rule cannot call the return
temperature "agrees" because four plausible values of the assumed inputs push the 90th percentile of the difference to 1.00 to 1.21 K, 0 to 21 % over the band.
The downward heat flux at the cellar ceiling is the weak point.

## 1. Input gate (sent to the main session before building; the author's decisions applied)

All files in `results/11/private/` (v2 zips downloaded 2026-11-28 after the server error of earlier that day cleared; `unzip -t` passed for all three; three files
with non-ASCII names did not extract and are not needed). Sources: `03_Data_Main_Experiment/Experiment1 - blind/Twin_house_O5_exp1_10min.xlsx` (inputs, outcome
columns 100 % `NA`), `.../Experiment1 - open/Twin_house_O5_exp1_full1_10min.xlsx` (inputs with room air), `.../full2_10min.xlsx` (released outcomes), `02_Additional
Documents/Instrumentation/Measurement Channel List.xlsx`, `.../Materials and Constructions/01_Constructions_TwinHouses.xlsx` sheet `floor`, specification v1.0
(sec. 3.13, Table 15, 6.2), `UFH pipeing.pdf`. Where the brief's reading differed: the heat-flux sensors are at the cellar ceiling (living) and on the living-room
ceiling (child1, attic floor), so they measure the downward flux, not the floor-surface flux (the author retargeted); a 24 mm levelling-fill layer is in the stack;
pipe depth and floor covering are not stated (bare screed in a panorama photograph); the areas in `UFH pipeing.pdf` differ slightly from Table 15; only 10-min and 60-min
files exist (no 1-min). Supply temperature is one ground-floor manifold sensor, flow is per circuit; the doorway circuit has no flow channel. The specification
says the heat pump interrupts the heating flow during domestic hot water production, and the zone valves cycle on/off (flow on-fraction 0.12 to 0.56 per day).

## 2. Protocol

See `results/11-protocol.md`. Periods from input channels only: check 2018-12-27 to 2019-01-03 (7 days), comparison 2019-01-04 to 2019-01-18 (14 days). Items, bands, the
20-setting robustness rule (each input varied alone, both ends), the calibration (R_top only), the naive baseline and the design check are as hashed. After the draft
The author narrowed ranges to what a source or a stated physical reason supports (R_top 0.085 to 0.12 not 0.17; R_bot 0.13 to 0.17; pipe axis 10 to 13 mm; R_p' 0.115 to 0.245; room
offset -0.22 to +0.21 K from the full2 input columns; cellar +-0.5 K), made P3 a secondary, and added the baseline; the stamp convention (end stamps, from the setpoint
channel) and the 21 mm pipe went to diagnostics.

## 3. Model

warp.fem 2-D vertical section of one pipe pitch (linear triangles), half pipe on each symmetry wall, Robin pipe surface (R_p'), Robin top to measured room air and bottom to
measured cellar air, 64 water cells per circuit paired as a counterflow spiral, backward Euler with dt 2.5 min, level-3 mesh (1494 nodes). Three circuits with their own measured
flow and the common measured supply. No controller: valves and heat pump act only through the measured flow and supply.

## 4. Verification (all before the hash, final scripts; `results/11/runs/verify-*.json`, `ladder.json`)

| Check | Result | Accept |
|---|---|---|
| steady 1-D stack against series resistances, 4 mesh levels | worst 2.7e-10 relative | 1e-8 |
| steady pipe-in-slab energy balance (water = up + down) | worst 2.0e-8 | 1e-6 |
| own numpy P1 assembly against warp.fem matrices | worst 6.3e-16 | 1e-12 |
| closed-form periodic line source in a homogeneous strip | 1.75 %, 0.66 %, 0.27 %, 0.09 % at levels 1 to 4 | 1.5 % at level 4 |
| P2 against P1 elements (level 3) | 419.46 against 419.62 W | same limit |
| transient step in air temperature against the 1-D series solution, 5 time steps | L2 error 5.2e-3 to 2.9e-4, order 0.94 to 1.15 | observed order reported |
| transient energy conservation | worst 3.7e-10 | 1e-8 |
| mesh / water cells / time step on the check period | observed order 1.36 / 0.98 / 0.98; estimated error at the primary 0.05 % / 0.35 % / 0.22 % of the heat, return temperature 0.02 K | small against all bands |

All pass. These verify the discretisation and the code, not the physics. 2-D against 3-D was not run (limit). The comparison code passed its selftest (13 of 13) and the whole post-hash queue
was rehearsed three times on synthetic outcomes (52 of 52 steps in the last).

## 5. Comparison (measured, ours)

See the Result table. Post-hoc description of the day pattern (it does not change any verdict): the daily ratio model / measured is 0.94 to 0.98 on the eight days with 14 to 20
kWh of heat, 1.00 to 1.08 on the four days with 9 to 14 kWh, and 1.29 to 1.31 on the last two days (about 5.8 kWh measured against 7.5 modelled, flow on-fraction 0.13 and 0.15); the total
being 0.997 is partly a cancellation of under-prediction on high-demand days against over-prediction on low-demand days. The return-temperature median difference differs by
circuit: C1 -0.06 K, C2 +0.20 K, C3 +0.70 K (C3 90th percentile 1.17 K); the three circuits were assumed identical in length; the typical on-flows are 110 to 115 l/h.
The modelled downward flux goes negative (flux upward from the cellar) on the last two days (-0.3 and -0.2 W/m2) while the measured flux stays at 0.7 to 1.0 W/m2.

## 6. Sensitivities to every assumed input (comparison period; each varied alone)

Total heat ratio / P2 median K / P2 p90 K at the primary 0.997 / +0.21 / 0.87:

| Setting | Heat ratio | P2 median | P2 p90 | Items that change at this setting |
|---|---|---|---|---|
| Rtop 0.085 / 0.12 | 1.031 / 0.956 | +0.09 / +0.37 | 0.76 / 1.02 | P2 fails at 0.12 |
| Rbot 0.13 | 0.998 | +0.21 | 0.87 | none |
| pipe axis 13 mm | 1.017 | +0.14 | 0.78 | none |
| R_p' 0.115 / 0.245 | 1.021 / 0.937 | +0.12 / +0.48 | 0.76 / 1.21 | P2 fails at 0.245 |
| L 103 m | 1.047 | +0.01 | 0.68 | none |
| levelling fill 4 / 29 mm | 0.999 / 0.997 | +0.21 / +0.22 | 0.86 / 0.87 | none |
| screed lambda 1.2 / 1.6 | 0.969 / 1.019 | +0.33 / +0.13 | 1.00 / 0.78 | P2 fails at 1.2 (p90 1.00x) |
| cellar offset -0.5 / +0.5 K | 1.000 / 0.995 | +0.21 / +0.22 | 0.86 / 0.88 | none |
| room offset -0.22 / +0.21 K | 1.024 / 0.972 | +0.12 / +0.31 | 0.79 / 0.96 | none |
| supply transport delay | 0.976 | +0.07 | 0.74 | none (P1 days 13 of 14) |
| flow x 0.95 / x 1.05 | 0.978 / 1.016 | +0.09 / +0.34 | 0.73 / 1.01 | P2 fails at x 1.05 |
| supply -0.1 / +0.1 K | 0.985 / 1.010 | +0.16 / +0.27 | 0.83 / 0.91 | none |

Under the rule: P1 agrees (holds in every setting), P2 not decidable (fails in the four settings marked), S1 and all four S2 items agree (hold in every setting), P3 disagrees (fails
in every setting). The design check before the hash had said P1 and P2 "can agree"; it could not say whether the primary lay inside the narrow window, and for P2 it did not (the p90
reaches 1.0 to 1.2 K, the check-period spread alone was 0.43 K in the median). Diagnostics outside the rule: the start-stamp reading (`diag-shift`) and the 21 mm pipe (`diag-do21`) both
keep P1, P2, S1 and S2 passing and P3 failing.

## 7. Naive baseline (reported comparator, never a verdict)

Return = measured supply - dT_c, heat = measured flow x rho c x dT_c, dT_c = 3.86 K fitted on the check period, flux = the measured check-period mean as a constant (1.26 W/m2).
Scored on the same items on the comparison period: **P1 fail** (total ratio 0.946, 11 of 14 days within the band), **P2 fail** (median +0.60 K, 90th percentile 4.10 K), **S1 fail** (Spearman 0.65),
S2 up and down **pass** (ratios 0.73 and 0.72, both signs right), P3 not met by construction. The floor model adds: the daily order (S1 0.97 against 0.65), the day-to-day heat
(P1), and above all the return temperature (90th percentile 0.9 against 4.1 K). It does not add on S2: a baseline that only knows the measured flow and supply already passes the setpoint-step items,
so S2 says little about the floor physics (as stated in the protocol).

## 8. Calibration (secondary; "calibrated", not "validated")

R_top fitted on the check period to the measured living heat (71.55 kWh): 0.1084 m2K/W, interior, inside the physical range 0.085 to 0.12; the primary 0.10 was already 1.5 % high
there, so the fit barely moves anything. Comparison period with 0.1084: total ratio 0.980, 12 of 14 days within, P2 median +0.28 K and p90 0.93 K (pass), S1/S2 pass, P3 fail. No robustness variants
were run for the calibrated setting, so no verdict is given for it.

## 9. Part B (Korean standard floor)

Not run. Its condition (sec. 0 of the protocol) is formally met by the screening verdict "fit", but that verdict is carried mostly by measured flow and supply (the baseline passes S2), and the
prediction verdict is "not decidable" with a downward flux that is wrong by about 40 %. Whether to go on to part B, which needs its own hashed protocol and a 3-D check on the top pick and a
low-ranked spacing, is for the author to decide; I did not start it.

## 10. Memory and timings

All runs serial, one worker, 4 threads, estimates 0.5 GB per model run and 0.3 GB for the others; measured 0.15 to 0.25 GB (the larger of RSS and footprint, `/usr/bin/time -l`), including all four mesh
levels. Free memory 78 to 82 % at every start. Model run on the 14-day comparison period (35 days from 2018-12-14 including spin-up): about 61 s; check period about 35 s; the post-hash queue (cmp-primary to
verdict, 51 ids) took 30.5 min (01:27:15 to 01:57:45; my ETA of 40 to 50 min was high). Other sessions' processes were running on the Mac, so these are not "ran alone" timings. The guard kill logged at
21:28:57 was another session's process, not a run of this campaign. 106 runs logged, 105 ok, 1 failed attempt.

## 11. What failed, what deviated (stated plainly)

- First `ver-steady` printed a wrong-sign energy balance (script bug in the balance line; Q and fluxes were right): rerun as `ver-steady2`.
- `floor_compare.py` was edited after the first selftest (zero-heat-day guard), then for P3, the variants and the diagnostics, always before the hash; every ladder item was rerun with the final scripts.
- The first synthetic rehearsal exposed that the 21 mm pipe variant touched the insulation; the calibration physical-range flag needed a tolerance. Both fixed before the hash.
- The first `dc-primary` design-check start (00:19:36, rc 2) was my own malformed launch (zsh did not word-split the variant list in an `xargs` line; the wrapper took a variant name as the output directory). It ran no model, left a stray `warp-fem/Rtop-hi/` folder (removed, noted in the log) and was restarted from a bash script.
- The full2 file's 110 cm living-room air is 0.1 to 0.2 K above the full1 file's (mean +0.12 K): the model uses full1; the room-offset range covers it.
- After the queue I moved the per-day measured and modelled series (`eval-*.json`, `pred-*.json`, `calibration.json`) from `results/11/runs/` to `results/11/private/runs-json/` because they are derived data files; the tracked `runs/` holds model-only verification, the design check and the verdict.
- `campaign_status.py` shows 106 planned, 106 done, 1 failed attempt (the dc-primary start above).
- The hashed protocol file still opens with "DRAFT, 2026-11-28 KST, not hashed": that header was not updated before hashing. The file
  with SHA-256 c508f229…4dff6 (`results/11/protocol.sha256`) is the protocol of record.
- Post-hoc (2026-11-29, main session, found while deriving the site figures): the hashed `floor_compare.py` line 165 ends the
  down-step's later window at 03:00, (23:00, 03:00], while the protocol (lines 168-169) defines (23:00, 02:00]; the code's
  comment says 23-02h. The up-step matches the protocol. The protocol's definition decides. Recomputed under it for every
  setting, the calibration and the baseline (`scripts/check_11_s2_window.py`, `results/11/s2-window-check.json`, which asserts
  that the code-window values equal the stored eval files): S2c and S2d agree at all 21 settings, ratio 0.79 to 0.90 (code
  0.79 to 0.89); primary -791 / -924 W, ratio 0.86 (code -801 / -945 W, 0.85); calibration 0.84 (code 0.83); baseline 0.72
  either way. The screening verdict "fit" is unchanged. The stored eval files and `verdict.json` keep the code's values. The
  main session's first check of this report recomputed from those stored files and so did not catch it.
- Post-hoc (2026-11-29, main session; `scripts/check_11_off_reading.py`, `results/11/off-reading-check.json`): the measured
  calculated power (`calc_thP`) reads below zero while a circuit has zero measured flow, where the model and the baseline give
  0 W. In the comparison period the flow is zero in 1302, 1302 and 1300 of 2016 intervals (C1, C2, C3). Those readings average
  -25, -23 and -20 W (range -50 to +70 W, in 10 W steps) and sum to -14.6 kWh, 7.9 % of the measured living heat of
  185.35 kWh. 14-day means of the living power: -111.1 W for the end stamps 03:10-06:00 (all three flows zero), -29.9 W for
  23:10-02:00 (circuits partly running). The verdicts score the data as given and stand. As an illustration only, with the
  zero-flow readings set to 0: P1 total ratio 0.925 (as given 0.997), 14 of 14 days within the band (12); S2 up ratio 0.94
  (0.88) and down ratio 0.91 (0.86); all still pass. So about 8 % of the measured heat and 111 W of the measured up-step
  (its (03:00, 06:00] window) come from this reading, and the 0.3 % total agreement is partly this offset.
- Post-hoc (2026-11-29, main session), the site clip's day: `scripts/site_floor_day.py` exports one comparison day of the
  primary model with the slab field of C1's sections 0 (manifold end) and 31 (turning end). Day rule, on an input channel
  only: per comparison day the C1 flow on-fraction (share of the 144 intervals with measured C1 flow > 0), days sorted by
  it, ties by date, the 7th of 14 (lower median): **2019-01-14**, on-fraction 0.340 (range 0.132 to 0.556). The export's
  march from 2018-12-14 reproduces the stored primary run exactly (|dTret| = 0 K, |dQ| = 0 W over 4608 intervals). Output
  only in the git-ignored `results/11/private/site-fig/floor-day.npz` and `floor-day.json`.

## 12. Limits

One house, one room type, one winter month with the heat pump's supply curve as given; no 3-D check; the circuits assumed identical in length (C3's return temperature is 0.5 to 0.8 K off the others, which an unequal length
could explain, post-hoc and untested); the downward flux is under-predicted by about 40 % in every setting (candidates, none tested: lateral heat flow and unheated edge strips, the sensor's position under the
floor, the cellar-air reference, the two interleaved zones); S1 and S2 are driven largely by the measured flow and supply; the rule's headroom is narrow, so a model with a small bias ends "not decidable"; the flow
uncertainty entry in the channel list is ambiguous; 171 missing rows in the outcome columns were handled by the day and pair filters (all 14 days and all 1554 pairs were present in the comparison period). The model is
calibrated at most by one input and then only in a secondary report. This does not validate a floor model for other floors; for the Korean 온돌 questions the result says the model reproduces delivered heat and
its day-to-day order on this floor, and that its downward heat loss is the part to fix first.

## Files

`results/11-protocol.md`, `results/11/protocol.sha256`, `results/11/queue.log`, `results/11/queue.txt`, `results/11/runs/` (`verify-*.json`, `ladder.json`, `design-check.json`, `verdict.json`, run logs and `.time` files),
`scripts/floor_data.py`, `floor_core.py`, `floor_compare.py`, `floor_calib.py`, `floor_design.py`, `floor_synth.py`, `floor_verify.py`, `floor_ladder.py`, `floor_queue.sh`, `floor_runlog.sh`.
Git-ignored (CC BY-SA data and everything derived from them): `results/11/private/` (zips, spreadsheets, specification PDFs, extracted files, derived series and evaluation JSONs).

## References

[1] M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools - Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020. [Online]. Available: https://doi.org/10.24406/fordatis/76.2 (handle: https://fordatis.fraunhofer.de/handle/fordatis/161.2)

## Post-hoc note, 2026-12-01: input and referent uncertainty (campaign 15, part 15C)

Added after campaign 15, part 15C (`results/15C-uncertainty-11.md`; protocol `results/15C-protocol.md` with amendments A1 and A2).
Nothing above is edited, and the verdicts under `results/11-protocol.md` stand.

- **P2 and P3 are not shown to be model form.** 15C gave every one of 34 inputs a range (4 stated by the sources, 1 estimated from a
  cited source, 29 assumed) and the measured channels the sensor accuracies of the specification, with the heat channel's
  off-reading bracketed by three data scenarios. All 19 quantities (heat total, mean return temperature, mean downward flux, the two
  step changes and the 14 daily heats) are "consistent" under 15C's hashed rule and under its amendment A2, with k* at most 0.07
  (A2 0.17), and an actual run reaches every measured interval. The return temperature closes with one assumed input at one end
  (pipe length 103 m); the downward flux needs combinations and rests largely on the stated items (the flux sensor's stated
  accuracy, ±0.46 W/m2, and the sheet's 4 to 29 mm levelling fill).
- **So the closing statement of sec. 12, that the downward heat loss is the part to fix first, is not established; it is not refuted
  either.** The intervals are wide (heat ±25 to 30 %) and mostly from assumed ranges, so "consistent" means "not excluded".
- The 0.3 % agreement of the heat total stays tied to the heat channel's off-reading (sec. 11): under the three data scenarios
  the measured total ranges from 185.35 to 208.00 kWh.

## References added 2026-12-02 (erratum)

The protocol's input table (`results/11-protocol.md` sec. 5) uses two standards that the References above did not list.
Titles as given in report 15C [4]; the standards' texts were not read for this note, and the protocol names no edition.

[2] ISO 6946, "Building components and building elements - Thermal resistance and thermal transmittance - Calculation
methods" (report 15C names the 2017 edition).

[3] CEN, "Water based surface embedded heating and cooling systems - Part 2: Floor heating: Prove methods for the
determination of the thermal output using calculation and test methods," EN 1264-2.
