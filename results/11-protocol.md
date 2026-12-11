# 11 protocol: hydronic ground-floor circuit against IEA EBC Annex 71 Twin House O5 (campaign 11, part A)

DRAFT, 2026-11-28 KST, not hashed. It becomes the protocol when its SHA-256 is written to `results/11/protocol.sha256`
(first line of that file; then the hashes of the scripts listed in sec. 9; the UTC time is the last line). It is not changed
after the first comparison run. A later change is an amendment (`results/11-amendment-A1.md`); the verdict stays under the
hashed version. Public data only: Kersken and Strachan (Fraunhofer IBP / University of Strathclyde), IEA EBC Annex 71
Twin House experiment, Fordatis, https://fordatis.fraunhofer.de/handle/fordatis/161 (version 2, /161.2), licence CC BY-SA 4.0.
The data and every file derived from them live only in `results/11/private/` (git-ignored). This file and the other tracked
files hold derived numbers with file, sheet and channel references only. No company data.

Part B (Korean standard floor, pipe-spacing ranking) is **not** part of this protocol. It runs only if part A is "fit" for
prediction or for screening under sec. 6, and then under its own protocol (`results/11-protocol-B.md`) hashed before any
part-B run.

## 0. The claim being tested

Given only the measured supply temperature and flow of the three living-room circuits (C1, C2, C3) of house O5 and the measured
living-room and cellar air temperatures, can the model predict (i) the delivered heat of the circuits and (ii) their return temperatures (the verdict "fit for
prediction"), and does it reproduce (iii) the day-to-day ordering of the delivered heat and (iv) the response to the
21/17 C setpoint steps (the verdict "fit for screening")? The downward heat flux at the cellar ceiling under the living
room is predicted and compared too, as a reported secondary that is in neither verdict. One house, one room, one
winter month is one case.

## 1. What was known before this hash (stated so that nothing can be read as blind)

Outcome channels = return temperatures (`o5_UFH_*_Tret`), calculated circuit power (`o5_UFH_*_calc_thP`) and the heat-flux
channels (`o5_UFH_living_HF`, `o5_UFH_child1_HF`).

- **Outcome values were not seen.** For the outcome channels I looked only at: file, sheet and column headers, and counts of
  `NA` versus numeric cells per column (the blind file `Experiment1 - blind/Twin_house_O5_exp1_10min.xlsx` has 11988 of 11988
  `NA` in all of them; `Experiment1 - open/Twin_house_O5_exp1_full2_10min.xlsx` has 171 of 11988 `NA` in each Tret and each HF
  column, 0 in the calc_thP columns and in `o5_UFH_living_Tret`). Not seen: any value, any position of the `NA` rows. The
  data reader (`scripts/floor_data.py`) refuses to read outcome columns unless this protocol's hash matches.
- **The full2 file was opened for five input columns only** (living-room air at 10, 110, 170 cm, the living globe temperature at 110 cm, and its second
  `DATE.1` column), through the whitelist reader `floor_data.load_room_profile()`; no outcome column was parsed. Over the check period I computed the mean
  and spread of (110 cm air - 10 cm air), (110 cm air - globe) and (110 cm air - 170 cm air) (sec. 5).
- **Input channels were seen** (they are inputs): per-day setpoint change times of all rooms, flow on-fractions, supply
  temperature ranges, living-room and cellar air temperatures, for all 84 days. The periods in sec. 3 were chosen from them.
- **Our own predictions were seen** for the check period (2018-12-27 .. 2019-01-03) only, in the pre-hash runs: living heat
  about 72.6 kWh in 7 days, mean return temperature of the steady-flow intervals about 23.6 C, mean downward flux about
  0.65 W/m2 (ladder, sec. 7), and the spread of these across the assumed-input settings (design check, sec. 6a). No model run on the
  comparison period was made before this hash.
- The Measurement Channel List, `01_Constructions_TwinHouses.xlsx`, the specification (v1.0, sec. 3.13, Table 15, sec. 6.2),
  `UFH pipeing.pdf`, and one panorama photograph of the living room (bare screed, no floor covering visible) were read.
- A rehearsal of the whole post-hash queue was run on SYNTHETIC outcomes built from the model itself (never from the real
  outcomes), in a scratch directory outside the repository, with the test hooks `FLOOR_SYNTH_OUTCOMES`, `FLOOR_RUNS_DIR`,
  `FLOOR_QUEUE_LOG`, `FLOOR_TEST_COMP_AS_CHECK`. None of them is set for the real runs; a real run never prints the
  "SYNTHETIC OUTCOMES" warning.

The verdict is called blind only if this list stays as it is.

## 2. Data and what the model is given

All from the main experiment of house O5 (10-min means in the data clock, UTC+1; first stamp 2018-12-07 18:10, last 2019-03-01 00:00; the zip
has 10-min and 60-min files only, no 1-min files). **The stamp is the END of the 10-min interval.** No document states this; it is settled from the
setpoint channel (an input): on all 14 switches of the check period (06:00 and 23:00 on each of its 7 days) the stamp hh:00 carries the old setpoint
and the stamp hh:10 the new one, with no intermediate value (only 17 and 21 C occur), against the specification's 23:00 / 06:00 schedule
(sec. 4.3: night setback 23:00 to 06:00). A mean over the preceding 10 min labelled with its end gives exactly this. The start-stamp reading is therefore
a diagnostic outside the rule (`diag-shift`, sec. 5).

| Model input | File / sheet / channel |
|---|---|
| supply temperature (one ground-floor manifold sensor) | blind file, sheet `Twin_house_O5_exp1_10min`, `o5_UFH_GF_Tsup` |
| flow of C1, C2, C3 (l/h) | same file, `o5_UFH_livingC1_VFR`, `_C2_`, `_C3_` |
| living-room air at 110 cm | `Experiment1 - open/Twin_house_O5_exp1_full1_10min.xlsx`, `o5_aroom_living_110_AT` (the blind file has it `NA` outside the coheating block; where both exist the values are identical). The same channel in the full2 file is 0.1 to 0.2 K higher everywhere (mean +0.12 K over the whole series; both are rounded to 0.1 K); the model uses the full1 values, and the room-offset range of sec. 5 covers the difference |
| room-air profile for the room-offset range only (not a model input) | `Experiment1 - open/Twin_house_O5_exp1_full2_10min.xlsx`, second block (header `DATE.1`): `o5_aroom_living_010_AT`, `o5_aroom_living_110_AT`, `o5_aroom_living_110_GT` (globe), `o5_aroom_living_170_AT` |
| cellar air under the ceiling (mean of the two sensors) | blind file, `o5_cellar_285_AT`, `o5_cellar_285_AT2` |
| setpoints (period choice only) | blind file, `Tset_living` etc. |
| layers | `02_Additional Documents/Materials and Constructions/01_Constructions_TwinHouses.xlsx`, sheet `floor`, rows 10 to 14 |
| pipe, spacing, lengths, areas | specification v1.0 sec. 3.13 and Table 15 (living: 3 circuits, 33.6 m2, 309 m of pipe of which 24 m "through corridor") |

Layers, cellar ceiling upward (thickness, lambda, rho, c): concrete 220 mm, 2.1, 2400, 1000; levelling fill 24 mm, 0.06, 80,
840 (sheet note "thickness between 4-29 mm"); PUR board 30 mm, 0.025, 80, 840; bonded PUR panel 33 mm, 0.023, 80, 840;
screed 65 mm, 1.4, 2000, 1000. The sheet gives Rsi 0.17 and Rse 0.04 and U 0.294 W/m2K for this floor.

Targets (released afterwards, `Experiment1 - open/..._full2_10min.xlsx`): `o5_UFH_livingC1/C2/C3_calc_thP`, `o5_UFH_livingC1/C2/C3_Tret`,
`o5_UFH_living_HF`. Sensor statements from `Measurement Channel List.xlsx`, sheet `MainExperiment_Blind`, quoted as written:
- temperatures (PT100, rows 145 to 179): sensor "±0.015K", acquisition "0.1 K". I take 0.1 K as the working uncertainty of each
  temperature and 0.14 K for a difference.
- flow (IFM type 6000, rows 147 to 180): "±2,5 l/min", resolution "0,08 l/min". Read literally, +-2.5 l/min is as large as the
  circuit flow itself (about 110 l/h = 1.8 l/min when on), so it cannot be an absolute uncertainty of these readings; I read it as
  the instrument's full-scale figure and carry **+-5 % of the reading** as the working flow uncertainty (assumed; no flow-sensor
  datasheet is in the documents). It enters the model as the input variants `fscale`, and it limits the measured calculated power.
- heat flux (Phymeas, row 171, `UFH_living_HF`, "Heat flux on living-UFH @ cellar ceiling"): "0.05" (read as 5 % of the reading,
  assumed) and resolution "0.38 W/m2". This sensor is on the underside of the slab, so it measures the downward flux, not the
  floor-surface flux.

## 3. Periods (chosen from input channels only, before any outcome value was seen)

Setpoints: the 21 C day / 17 C night (23:00 to 06:00) schedule is identical in all rooms and regular from 2018-12-19 23:10 to
2019-01-22, except 2018-12-24 07:00 to 2018-12-25 11:00 (the specification, sec. 6.2: the O5 PLC did not reboot, setpoints are 0, the
house was electrically heated) and 2019-01-23/24 (user-2 profile started early). From 2019-02-02 the room-wise user-2 profiles apply.

- **Check period** (declared not blind; used for the verification ladder and the calibration): 2018-12-27 00:00 to 2019-01-03 00:00
  (7 days; days 20 to 26 after 2018-12-07). Daily flow on-fraction 0.12 to 0.48.
- **Comparison period**: 2019-01-04 00:00 to 2019-01-18 00:00 (14 days; days 28 to 41). Regular 21/17 schedule every day, flow
  on-fraction 0.13 to 0.56, daily supply range within 15.8 to 35.6 C. One day (2019-01-03) separates the two periods.
- The model starts 2018-12-14 00:00 from the 1-D steady profile through the stack at the measured air temperatures (flows are zero
  before 2018-12-19), so at least 13 days (about 11 slab time constants) precede the check period.
- A "day" is the 144 stamps in (d x 1440, (d + 1) x 1440] minutes after 2018-12-07 00:00.

## 4. Model (`scripts/floor_core.py`, warp.fem, scipy sparse direct solves)

One living circuit is a counterflow spiral in a 2-D vertical section of width p = the pipe pitch, linear triangles, section from the
axis of pipe "a" to the axis of pipe "b" (both side walls are symmetry planes; each carries a half pipe). The pipe is a hole of the outer
diameter with a Robin condition of coefficient 1 / (R_p' pi d_o) to the local water temperature. Top face: Robin to the measured room
air through R_top; bottom face: Robin to the measured cellar air through R_bot. The circuit is N = 64 water cells; the two legs at the same
spiral position share one section, so a circuit is N/2 sections. Backward Euler with dt = 2.5 min; the 10-min inputs are held constant
within each interval. Water cells are upwind and quasi-steady (no thermal mass, no transport delay unless the `delay` variant). Heat
of the circuit = measured flow x rho c x (supply - modelled return); heat conservation of every step is checked (sec. 7).
The three circuits have identical geometry (equal pipe length) and their own measured flow. The supply temperature of all three is the
common manifold sensor. The model contains no controller: valves and the heat pump act only through the measured flow and supply.

Quantities: per 10-min interval, circuit heat (W), return temperature (K), mean downward flux at the bottom face (W/m2, mean of the three
circuits' sections). "Living heat" = C1 + C2 + C3. The measured counterparts are `calc_thP`, `Tret`, `UFH_living_HF`.

## 5. Assumed inputs, primary values and ranges

Every input not given by the source has a primary value and a range, each varied alone (both ends where the primary is inside the range).
Ranges are as narrow as a source or a stated physical reason supports. Mesh, time step and water cells are numerical settings, not assumed
inputs (sec. 7). 20 settings.

| Input | Primary | Range tested | Source or reason |
|---|---|---|---|
| room-side surface resistance R_top (convection + radiation, heat flowing UP) | 0.10 m2K/W | 0.085, 0.12 | ISO 6946 upward flow 0.10. EN 1264-2: q = 8.92 (surface - room)^1.1, i.e. a total coefficient 8.92 x dT^0.1 = 8.3 to 11.7 W/m2K for dT 0.5 to 15 K, i.e. R 0.12 to 0.085. The sheet's Rsi 0.17 is the DOWNWARD-flow value and is not used |
| cellar-ceiling-side resistance R_bot (heat flowing DOWN into the cellar air) | 0.17 | 0.13 (one-sided) | ISO 6946 internal surface, downward flow 0.17; lower end = the horizontal-flow value 0.13 (some air movement or radiation to cellar walls). The sheet's Rse 0.04 is an outdoor value and is not used |
| pipe axis height above the PUR panel | 10 mm | 13 mm (one-sided) | pipe clipped on the panel: screed cover over the pipe 48 mm (65 - 17), 1.5 mm clearance for the mesh. Upper end: pipe lifted 3 mm on a clip or rail, cover 43.5 mm, about the EN 1264-4 minimum 45 mm for cement screed. No file states the position; mid-screed (32.5 mm) would break that cover rule and is not used |
| pipe wall + water-side resistance R_p' | 0.15 mK/W | 0.115, 0.245 | wall lambda 0.40 W/mK (0.107) + water side at the typical on-flow 110 l/h in a 13 mm bore (Re about 3700, transitional; Gnielinski h about 1300 W/m2K, 0.02; laminar 4.36 would be 0.12): primary takes 0.04 for the water side. Lower end: wall lambda 0.45 (0.095) + turbulent (0.02); upper end: wall lambda 0.35 (0.123) + laminar (0.122) |
| heated pipe length per circuit L | 95 m | 103 m (one-sided) | (309 - 24) / 3 (spec Table 15); upper end counts all 309 m |
| levelling fill thickness | 24 mm | 4, 29 mm | sheet `floor` row 13 note "thickness between 4-29 mm" |
| screed conductivity | 1.4 | 1.2, 1.6 | sheet value (cement screed, 2000 kg/m3); +-15 % as a stated physical spread of screed conductivity |
| cellar air temperature offset | 0 K | -0.5, +0.5 K | the two co-located cellar sensors differ by 0.13 K on average and at most 0.60 K (input channels, all 84 days); vertical stratification under the ceiling is assumed within the same size |
| room air reference offset (reference temperature of the floor surface minus the 110 cm air) | 0 K | -0.22, +0.21 K | measured over the check period, flow-on intervals (299 of them), 10-min values: 110 cm air minus 10 cm air has mean +0.22 K (sd 0.21, 5th to 95th percentile of the whole period -0.2 to +0.5 K) so floor-level air is 0.22 K colder; 110 cm air minus globe has mean -0.21 K (sd 0.28) so the globe is 0.21 K warmer (whole period: mean -0.48 K with solar spikes down to -10.5 K, which do not occur while the floor is heated). Rule: the range is the two flow-on means; 110 cm minus 170 cm air is -0.16 K, inside it |
| supply temperature transport delay | none | plug-flow delay of the pipe volume | transit time about 7 min at 110 l/h (a missing physical effect, not a free value) |
| flow scale | 1 | 0.95, 1.05 | flow uncertainty, sec. 2 |
| supply temperature offset | 0 | -0.1, +0.1 K | acquisition uncertainty, sec. 2 |

Diagnostics outside the rule (readings judged wrong, reported only): (1) the stamp read as the interval START (`diag-shift`): the setpoint channel
shows end stamps (sec. 2). (2) pipe outer diameter 21 mm with the axis at 12 mm (`diag-do21`), i.e. the specification's wording
"nominal internal diameter 17 mm" taken literally. The manufacturer's designation "PE-RT 17 x 2.0" is outer diameter x wall (17 mm outer), so the primary
uses 17 mm outer, 2 mm wall. Removed from the rule: pitch 118 mm (an area-per-length figure, not a pipe spacing; the specification says 10 cm).

Not varied, stated as limits: equal pipe length in C1, C2, C3; the 2-D section (no 3-D run, no spiral corners, no manifold zone);
perfect contact pipe to screed; no lateral heat flow in the slab; the supply sensor is the circuit inlet; the corridor runs of the
living circuits are not modelled apart from the length range above; given sheet values (PUR, concrete, densities) carry no range.

## 6. Verdicts, agreement rules (fixed), robustness rule, calibration, baseline

Items, evaluated on the 14 days of the comparison period (a day enters a flux item only if at least 90 % of its measured 10-min values
are present):

**Fit for prediction** (both items must agree):
- **P1 heat**: living heat per day (kWh), model against `calc_thP` summed over C1..C3. Agrees if the period total ratio model / measured
  is within 0.85 to 1.15 AND at least 85 % of the days (12 of 14) have the daily ratio within 0.75 to 1.25.
  Basis: sensor-limited uncertainty of the measured power at a typical water temperature difference of 3 K and the flow uncertainty
  above is about 5 to 6 %; 15 % is about 2.5 times that.
- **P2 return temperature**: only intervals of continuous, steady flow of the circuit, decided from the flow channel alone: the flow
  in the interval and in the two before it is at least 0.8 of the circuit's typical on-flow (median of the flows above 5 l/h over the
  comparison period; 111, 115 and 110 l/h for C1, C2, C3) and the three values span at most 0.15 of it; 3 intervals cover the transit time of the
  water (about 7 min). Qualifying intervals in the comparison period: C1 519, C2 518, C3 517, pooled 1554 of 6048 (at least 100 are needed,
  otherwise "not testable"). Pooled over C1..C3, difference model - measured. Agrees if |median| <= 0.5 K AND the 90th percentile of |difference|
  <= 1.0 K. Basis: the temperature uncertainty is 0.1 to 0.14 K; 0.5 K is about 15 % of the expected water temperature difference (3 to 4 K),
  the same relative size as P1.

**Fit for screening** (all five items must agree). Stated in advance: S1 and S2 are driven largely by the measured flow and supply, which the model
takes as inputs; the baseline below shows what the floor model adds.
- **S1 order**: Spearman correlation between the 14 modelled and measured daily living heats >= 0.80.
- **S2 setpoint steps**: mean over the days of the change of the living power (10-min means) across the 06:00 up-step, (06:00, 09:00]
  minus (03:00, 06:00], and across the 23:00 down-step, (23:00, 02:00] minus (20:00, 23:00]. For each step: **sign** of the modelled mean
  equals the sign of the measured mean (S2a up, S2c down) and the **ratio** model / measured is within 0.70 to 1.40 (S2b up, S2d down).

**Reported secondary, in neither verdict: P3 downward flux** (`UFH_living_HF`, daily means, W/m2): reported as agreeing if |mean difference| <= 0.40 W/m2
(about the sensor resolution of 0.38 W/m2) AND at least 85 % of the days have |daily difference| <= 0.60 W/m2 AND the Spearman correlation of the daily
means >= 0.70. Limit stated in advance: the modelled mean flux is about 0.65 W/m2, so the absolute tolerance is a large fraction of it; P3 can only
exclude gross errors of the downward path.

**Robustness rule (kept by Kay).** An item "agrees" only if it holds at the primary setting and in every setting of sec. 5, each varied alone, at
both ends of its range; it "disagrees" only if it fails at the primary setting and in every setting; otherwise "not decidable under the protocol".
Interior points of a range are not scanned (the response is monotone in every input). Verdict of a group: "fit" if all items agree; "not fit" if at
least one item disagrees; otherwise "not decidable under the protocol". Readings known to be wrong are diagnostics outside the rule (the 21 mm pipe
above). The primary-setting pass or fail of every item is reported next to it.

**Calibration, named in advance (secondary, never the verdict).** One input: R_top. Fitted on the check period (brentq in [0.08, 0.17]) so
that the modelled living heat equals the measured living heat (sum of `calc_thP`) over the check period; if the heat does not cross, the
nearer end is used and the fit is reported "at bound". A fitted value outside the physical range 0.085 to 0.12 is reported "outside the physical
range" (it then absorbs other errors). Then the comparison period is predicted with that value and the same items are evaluated at that single
setting (no robustness variants). "Calibrated" is not "validated": the verdict is the uncalibrated one.

**Naive baseline (reported comparator, never a verdict).** Return temperature = measured supply temperature minus one constant dT_c; heat of each
circuit = measured flow x rho c x dT_c (so the baseline follows measured flow and supply only). dT_c is fitted once on the check period so that the
baseline living heat equals the measured living heat over the check period (closed form: measured kWh divided by the sum of flow x rho c x 600 s).
The baseline's downward flux is the measured check-period mean as a constant (it has no day-to-day variation, so its flux Spearman is undefined and
its P3 is "not met" by construction). It is scored on P1, P2, P3, S1 and S2 on the comparison period next to the floor model (`scripts/floor_compare.py
baseline`, which reads outcome channels and so refuses before the hash).

## 6a. Design check before the hash (model only, check period, input channels only; `results/11/runs/design-check.json`)

The primary and every one of the 20 settings (room-lo and room-hi after the range change) were run on the check period (`dc-*` in the queue log). For each item the spread of the model across the
settings is compared with the item's band. If it exceeds the band, the item cannot "agree" under the rule (built-in "not decidable"). Result:
- **No item has a spread above its band on the check period**, so none is "built-in not decidable".
- The headroom is still narrow. P1: the total heat across settings ranges 0.939 to 1.049 of the primary, 1.117 spread against the allowed 1.353; the item can
  agree only if the primary total is between 0.906 and 1.097 of the measured; every day has a spread of at most 1.12 against 1.667 (7 of 7 days). P2: the
  median return temperature moves by -0.20 to +0.23 K across settings (spread 0.43 K against the allowed 1.0 K; largest shift of the 90th percentile 0.42 K); it can
  agree only if the primary median difference is between -0.30 and +0.27 K. S1: Spearman between every setting's daily heat and the primary's is 1.00 (the order
  does not depend on the assumed inputs, only on measured flow and supply). S2 up: ratio spread 1.12 against 2.0; primary over measured must lie between 0.75
  and 1.34. S2 down: spread 1.15 against 2.0; between 0.77 and 1.33. Signs are the same in every setting.
- Settings that dominate: `Rp-hi` (-6.1 % heat, +0.23 K return), `L-hi` (+4.9 % heat, -0.20 K), `Rtop-lo/hi` (+2.9 % and -3.5 % heat), `room-lo/hi` (+2.8 % and
  -2.7 % heat, -0.10 and +0.09 K). The stamp convention no longer enters (diagnostic); it would change the S2-down mean from -253 W to -161 W.
- P3 (secondary): mean flux 0.51 to 0.80 W/m2 across settings (spread 0.29 against 0.8), driven by the cellar offset (+-0.5 K).
- This is a necessary condition on one 7-day period at model level; it says nothing about whether the model is right.

## 7. Verification ladder (model only, before the hash; results in `results/11/runs/`)

All run with the final scripts (ids `ver-*f`, `chk-*f` in the queue log). Tolerances stated here are the acceptance levels.
1. **Steady 1-D conduction** through the layer stack (pipe-free section) against the series resistances, mesh levels 1 to 4: accept <= 1e-8
   relative. (`verify-1d.json`: worst 2.7e-10.)
2. **Steady pipe-in-slab heat output**: (a) energy balance, water heat = flux up + flux down, accept <= 1e-6 (worst 2.0e-8); (b) independent
   path 1: our own numpy P1 assembly of the same mesh against the warp.fem matrices (K, M, four Robin matrices, four boundary vectors), accept
   <= 1e-12 (worst 6.3e-16); (c) independent path 2: closed form of a periodic row of line sources in a homogeneous strip between two
   (near) isothermal planes, accept <= 1.5 % at mesh level 4 (0.09 % at level 4; 1.75 %, 0.66 %, 0.27 %, 0.09 % over levels 1 to 4); (d) second element
   type: quadratic (P2) against linear (P1), levels 1 to 3 (P2 419.46 against P1 419.62 W at level 3, both toward the same limit).
3. **Transient**: a step in room-air temperature on a pipe-free homogeneous slab against the 1-D eigenfunction series solution, five time
   steps 10, 5, 2.5, 1.25, 0.625 min: relative L2 error 5.2e-3, 2.7e-3, 1.4e-3, 6.5e-4, 2.9e-4, observed order 0.94 to 1.15 (backward Euler).
   Energy conservation of a transient with supply steps and zero-flow stretches, all columns: worst residual 3.7e-10 (accept 1e-8).
4. **Mesh, water-cell and time-step study** of the compared quantities on the check period (living heat, mean return temperature of the
   steady-flow intervals, mean downward flux), `ladder.json`: section mesh levels 1 to 4 (observed order 1.36), water cells 8 to 64 (order 0.98),
   time step 10 to 1.25 min (order 0.98). At the primary settings (level 3, N = 64, dt = 2.5 min) the estimated discretisation error from the
   Richardson estimates is 0.05 % (mesh), 0.35 % (cells), 0.22 % (time step) of the living heat, and 0.02 K or less of the return temperature, 0.002 W/m2
   of the flux: small against every band of sec. 6. "Converged" is not claimed beyond these three studies.
5. **2-D against 3-D**: not run (the brief asks for 3-D only if the section cannot represent the spiral; the counterflow pairing is
   the representation). Stated as a limit.

## 8. Comparison code test before the hash

`scripts/floor_compare.py selftest` checks, on the model's own check-period output and synthetic changes of it (heat x1.3, x1.10; return
+0.7 K, +0.4 K; flux +0.7, +0.2 W/m2; time-reversed series) that every item flips where it should, the robustness rule logic (agrees,
disagrees, not decidable), and that P3 does not change either verdict. Result: 13 of 13 pass. The full post-hash queue (predict, evaluate, diagnostic,
baseline, calibration, verdict) was rehearsed on synthetic outcomes (sec. 1), three times: the last rehearsal ran all 52 steps with return code 0 (the first had exposed one failure, the 21 mm pipe variant touching the insulation, now the diagnostic `diag-do21` with its axis at 12 mm); the calibration recovered the synthetic R_top of 0.1200 exactly (check-period ratio 1.036 before the fit, 1.0000 after; flagged inside the physical range); the baseline ran and, as it should against synthetic outcomes shifted by +0.2 K, failed P2 and P3.

## 9. Runs, memory, hashed scripts

Memory rules of the brief, verbatim: the guard kills every process matching `scripts/floor_` at 36 GB combined; per-solve budget 4 GB;
`memory_pressure` shows at least 45 % free before each start; parallel runs only if the estimated peaks sum to at most 24 GB, at most 3 workers
with 4 threads each, a run above 8 GB runs alone with 6 threads; a measured peak more than 30 % over its estimate raises the estimates of
similar runs; no sudo, nothing installed; Blender only when no solve runs; after a crash or reboot nothing is relaunched.
Every run starts as `.venv/bin/python scripts/floor_...py` from `warp-fem/` through `scripts/floor_runlog.sh` (log `results/11/queue.log`,
plan `results/11/queue.txt`). Measured so far (the larger of RSS and footprint, `/usr/bin/time -l`): 0.15 to 0.25 GB for every run, all four
mesh levels included. Estimates: 0.5 GB for a model run at any level, 0.3 GB for evaluate, baseline, calibration and verdict. Serial; one worker, 4 threads.

Post-hash plan (`scripts/floor_queue.sh`, ids in `results/11/queue.txt`): `cmp-primary`; one run per assumed-input setting (20: `Rtop-lo/hi`, `Rbot-lo`,
`zc-hi`, `Rp-lo/hi`, `L-hi`, `lev-lo/hi`, `lamscr-lo/hi`, `cell-lo/hi`, `room-lo/hi`, `delay`, `fscale-lo/hi`, `dTsup-lo/hi`), each followed by its
evaluation; `cmp-diag-do21`, `cmp-diag-shift` and their evaluations (diagnostics); `bl` (naive baseline); `cal` (calibration on the check period); `cmp-cal` and `ev-cal`;
`verdict`. Estimated 30 to 40 min (my estimate: about 1 min per model run on the comparison period, calibration about 6 check-period runs of 35 s).

Scripts that the comparison uses (hashed with this protocol): `floor_data.py`, `floor_core.py`, `floor_compare.py` (includes the baseline and verdict
modes), `floor_calib.py`, `floor_design.py`, `floor_synth.py` (rehearsal helper), `floor_queue.sh`, `floor_runlog.sh`, `floor_verify.py`,
`floor_ladder.py`. No script is edited after the hash; a needed fix is an amendment with the old and new hashes and the full diff.

## 10. Not allowed after the first comparison run

Changing a band, an item, the periods, the primary values or ranges, the robustness rule, the calibration input or its fitting
quantity, the baseline definition, the model, or dropping a reported item. Anything decided after the hash is labelled "post-hoc" in the report.

## 11. Limits (stated before the result)

One house, one room type, one winter month, the heat pump's supply curve as given; no 3-D check; the downward flux target is weak
(sec. 6) and is a reported secondary only; S1 and S2 are driven largely by the measured flow and supply (the model has no controller and is given the
valve and heat-pump action as inputs), so passing them shows less than passing P1 and P2, and the baseline is there to show what the floor model adds;
the outcome channels have 171 missing rows in the return-temperature and flux columns whose position is unknown to me; 10-min
means only; the flow uncertainty entry is ambiguous (sec. 2); the rule's narrow headroom (sec. 6a) means a model with a small bias can end "not
decidable". A pass would not validate a floor model for other floors, and a fail points at the listed assumed inputs or at the modelling limits above,
not at one cause.
