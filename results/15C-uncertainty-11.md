# 15C: Input and referent uncertainty for campaign 11 (Annex 71 floor model)

Date 2026-12-01. Apple M5 Max, CPU. Data: Kersken and Strachan [1] (CC BY-SA 4.0; per-day and per-interval values only in `results/15C/private/`, not published). No company data. Protocol `results/15C-protocol.md` (SHA-256 `d8034ba1…34bf` written 2026-12-01 10:36:40 KST, `results/15C/protocol.sha256`),
amendment A1 `results/15C-protocol-A1.md` (disclosure of four ladder runs at range-end values, hash `827b0054…f728aa899`), amendment A2 `results/15C-protocol-A2.md` (the common unknowns counted once, hash `e7c27ed4…3b3c`, `results/15C/protocol-A2.sha256`). The protocol was not blind (its sec. 2). Method: campaign 14 [5].

## Answer

- **Every one of the 19 quantities is "consistent": the measured value lies inside the model's interval, with U_m* = 0, under the hashed text's independent treatment and under A2 (the common unknowns counted once).** The five headline quantities and the 14 daily heats (14 of 14 consistent):
  P1 total heat (k* 0), mean return temperature (k* 0.0077), mean downward flux (k* 0), S2 up-step (k* 0; A2 0.048), S2 down-step (k* 0.068; A2 0.169). The daily heats have k* 0 (A2: at most 0.045).
- **So the misses of campaign 11 are not shown to be model form.** Its P2 failures at four settings (return temperature, p90 1.00 to 1.21 K) and its P3 miss (downward flux 0.94 against 1.59 W/m2, "disagrees" at every setting) lie inside the interval once the inputs and the measured channels carry the uncertainties estimated here. 11's diagnosis that the
  downward heat loss is the part to fix first (`11-annex71-floor.md` sec. 12) is **not established**; it is also not refuted.
- **How the overlap arises, so that it is not over-read.** (i) The intervals are wide: P1 total [133.8, 244.0] kWh against a measured [164.5, 228.8]; the heat intervals are ±25 to 30 % and carry little discriminating power. (ii) The return temperature is the sharpest test: nominal 23.98 C against a measured interval [23.59, 23.82] C (a gap
  of 0.15 K at the nominal); a single input at one end (`L` = 103 m) closes it, and 6 of 32 vertices reach the interval. (iii) The downward flux needs **combinations**: no single-input end run reaches the measured flux interval [1.127, 2.045] W/m2 (0 of 65), but 5 of 32 vertices and 15 of 30 corner runs do; the overlap with k* 0 comes from the R1 parts alone
  (the levelling-fill thickness range 4 to 29 mm stated in the sheet moves the flux by up to +0.12 W/m2, the sensor accuracies, and the flux sensor's own stated accuracy of ±0.46 W/m2 on 1.59). (iv) Most ranges are assumed (29 of 34 by R4), 14 of them the generic ±15 %; no source supports a narrower figure, and k* is the factor by which they would have to change (0.07 or less for every quantity under the hashed text, 0.17 or less under A2).
- **No quantity is "inconsistent"; with U_m = 0 no extra measurement uncertainty is needed** (campaign-wide U_m* = 0). An actual run (not only the linear sum) reaches the measured interval for all 19 quantities. Runs inside the measured interval at k = 1, as end runs / vertices / corner runs: P1 total 65 of 65 / 31 of 32 / 9 of 30; return temperature 1 / 6 / 0 (the end run is `L` = 103 m); flux 0 / 5 / 15 (no single-input end run); S2 up 64 / 21 / 9; S2 down 55 / 17 / 9.
- **DP and IP rise from 1 to 2, UC stays 2** (sec. 11). Model form is not propagated.

## 1. What was run

Phase 2 started 10:40:43 and ended 11:56:25 KST (`results/15C/run.log`): 132 runs, all rc = 0: nominal and 65 range-end runs, 32 random vertices (seed 15), 18 distinct corner runs of the hashed text (for 38 quantity and direction pairs), 12 additional A2 corner runs (min V and max U of the 17 heat quantities, 14 distinct vectors, 2 already in the first list), 4 scenarios. Two workers, one thread each, 56 to 89 s per run (mean 68 s);
peak resident size 0.22 GB against the 1 GB budget (estimate 0.4 GB, no re-estimate needed); free memory 78 to 80 % at every start; no wait, no guard kill (`results/15/footguard.log`: no kill line). Plus the ladder before the hash (sec. 4).

## 2. Inventory (34 inputs, all epistemic)

Count by rule: **R1 4** (`th_lev`, `Tsup_off`, `room_sens`, `cell_sens`), **R3 1** (`rhoc`, Wagner and Pruss [3]), **R4 29** (of which 14 by 11's generic ±15 %, and 15 by 11's other hashed ranges or the rounding of printed digits). R2 is not used. The five widest ranges (relative width at k = 1): `th_lev` 104 % (R1: the sheet states 4 to 29 mm), `Rp` 87 % (11's hashed range for the
pipe wall and water side: wall conductivity 0.35 to 0.45 W/mK, transitional to laminar water side), `Rtop` 35 % (EN 1264-2 [4] over 0.5 to 15 K), the ±15 % group at 30 % (conductivity, density and heat capacity of the concrete, levelling fill and both PUR layers: 11's own ±15 % on the screed conductivity, applied to printed sheet values with no stated uncertainty) and `zc_rel` 30 % (pipe axis 10 to 13 mm, 11's hashed range). Offsets (nominal 0): `room_ref` -0.22 to +0.21 K,
`cell_strat` ±0.5 K, three sensor offsets ±0.115 K. Sensor random noise is aleatory and averaged over the 14-day aggregates (the flow resolution 4.8 l/h per reading gives a standard error of the mean of 0.03 l/h); the stated accuracies are propagated as fixed offsets.

| # | input | nominal | unit | R1 half-width (below / above) | R3/R4 half-width (below / above) | interval at k = 1 | physical bounds | rule | flag | class | source | reason for the range |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 15C-1 | `Rp` | 0.15 | mK/W | 0 / 0 | 0.035 / 0.095 | [0.115, 0.245] | [0.05, 0.4] | R4 | assumed | epistemic | 11's primary (wall lambda 0.40 W/mK + water side at Re about 3700), results/11-protocol.md sec. 5 | 11's hashed range 0.115 to 0.245: wall lambda 0.45 + turbulent water side (low end), wall lambda 0.35 + laminar (high end); PE-RT conductivity is not in the documents |
| 15C-2 | `d_o` | 0.017 | m | 0 / 0 | 0.0005 / 0.0005 | [0.0165, 0.0175] | [0.015, 0.02] | R4 | assumed | epistemic | specification v1.0, PDF page 34 (sec. 3.13): 'Logafix PE-RT 17 x 2.0 mm' | rounding of the printed integer (+-0.5 mm); the pipe standard's tolerance is not in the documents. The 21 mm reading (the specification's 'internal diameter 17 mm') is a scenario, not an interval |
| 15C-3 | `zc_rel` | 0.01 | m | 0 / 0 | 0 / 0.003 | [0.01, 0.013] | [0.0095, 0.0325] | R4 | assumed | epistemic | 11's primary: pipe axis above the PUR panel, 1.5 mm mesh clearance, results/11-protocol.md sec. 5 | 11's hashed one-sided range 10 to 13 mm (pipe clipped on the panel; lifted 3 mm on a clip or rail gives 43.5 mm cover, about the EN 1264-4 minimum); the position is in no file |
| 15C-4 | `L` | 95 | m | 0 / 0 | 0 / 8 | [95, 103] | [80, 110] | R4 | assumed | epistemic | specification v1.0, PDF page 35 (Table 15): living 3 circuits, 309 m of pipe of which 24 m through the corridor: (309 - 24) / 3 = 95 m | 11's hashed one-sided range 95 to 103 m (103 = all 309 m / 3) |
| 15C-5 | `p` | 0.1 | m | 0 / 0 | 0.005 / 0.005 | [0.095, 0.105] | [0.08, 0.12] | R4 | assumed | epistemic | specification v1.0, PDF page 34 (sec. 3.13): 'spacing of 10 cm' | rounding of the printed value (+-0.5 cm). The area-per-length reading 118 mm (33.6 m2 / 285 m, removed from 11's rule as not a pipe spacing) is a scenario |
| 15C-6 | `th_conc` | 0.22 | m | 0 / 0 | 0.0005 / 0.0005 | [0.2195, 0.2205] | [0.001, 1] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 14: concrete ceiling 220 mm (printed) | rounding of the printed integer (+-0.5 mm); the true tolerance (screed thickness especially) is not stated and is probably larger, k* reports the multiple needed |
| 15C-7 | `th_lev` | 0.024 | m | 0.02 / 0.005 | 0 / 0 | [0.004, 0.029] | [0.004, 0.04] | R1 | stated | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 13: 'Levelling Fill' 24 mm, note 'Thickness between 4-29 mm' | the source states the range itself (4 to 29 mm); 11's hashed range |
| 15C-8 | `th_pur1` | 0.03 | m | 0 / 0 | 0.0005 / 0.0005 | [0.0295, 0.0305] | [0.001, 1] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 12: PUR board 30 mm (printed) | rounding of the printed integer (+-0.5 mm); the true tolerance (screed thickness especially) is not stated and is probably larger, k* reports the multiple needed |
| 15C-9 | `th_pur2` | 0.033 | m | 0 / 0 | 0.0005 / 0.0005 | [0.0325, 0.0335] | [0.001, 1] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 11: bonded PUR panel 33 mm (printed) | rounding of the printed integer (+-0.5 mm); the true tolerance (screed thickness especially) is not stated and is probably larger, k* reports the multiple needed |
| 15C-10 | `th_scr` | 0.065 | m | 0 / 0 | 0.0005 / 0.0005 | [0.0645, 0.0655] | [0.001, 1] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 10: screed 65 mm (printed) | rounding of the printed integer (+-0.5 mm); the true tolerance (screed thickness especially) is not stated and is probably larger, k* reports the multiple needed |
| 15C-11 | `lam_conc` | 2.1 | W/mK | 0 / 0 | 0.315 / 0.315 | [1.785, 2.415] | [1.05, 4.2] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 14: concrete ceiling lambda 2.1 (printed) | 11's hashed +-15 % of the screed conductivity (a 'stated physical spread of screed conductivity', results/11-protocol.md sec. 5), applied to this printed sheet value with no stated uncertainty |
| 15C-12 | `lam_lev` | 0.06 | W/mK | 0 / 0 | 0.009 / 0.009 | [0.051, 0.069] | [0.03, 0.12] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 13: levelling fill lambda 0.06 (printed) | 11's hashed +-15 % of the screed conductivity (a 'stated physical spread of screed conductivity', results/11-protocol.md sec. 5), applied to this printed sheet value with no stated uncertainty |
| 15C-13 | `lam_pur1` | 0.025 | W/mK | 0 / 0 | 0.00375 / 0.00375 | [0.02125, 0.02875] | [0.0125, 0.05] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 12: PUR board lambda 0.025 (printed) | 11's hashed +-15 % of the screed conductivity (a 'stated physical spread of screed conductivity', results/11-protocol.md sec. 5), applied to this printed sheet value with no stated uncertainty |
| 15C-14 | `lam_pur2` | 0.023 | W/mK | 0 / 0 | 0.00345 / 0.00345 | [0.01955, 0.02645] | [0.0115, 0.046] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 11: bonded PUR panel lambda 0.023 (printed) | 11's hashed +-15 % of the screed conductivity (a 'stated physical spread of screed conductivity', results/11-protocol.md sec. 5), applied to this printed sheet value with no stated uncertainty |
| 15C-15 | `lam_scr` | 1.4 | W/mK | 0 / 0 | 0.2 / 0.2 | [1.2, 1.6] | [0.3, 3] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 10: screed lambda 1.4 (printed) | 11's hashed range 1.2 to 1.6 (+-15 % stated physical spread of screed conductivity) |
| 15C-16 | `rho_conc` | 2400 | kg/m3 | 0 / 0 | 360 / 360 | [2040, 2760] | [1200, 4800] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 14: concrete ceiling density 2400 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-17 | `rho_lev` | 80 | kg/m3 | 0 / 0 | 12 / 12 | [68, 92] | [40, 160] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 13: levelling fill density 80 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-18 | `rho_pur1` | 80 | kg/m3 | 0 / 0 | 12 / 12 | [68, 92] | [40, 160] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 12: PUR board density 80 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-19 | `rho_pur2` | 80 | kg/m3 | 0 / 0 | 12 / 12 | [68, 92] | [40, 160] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 11: bonded PUR panel density 80 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-20 | `rho_scr` | 2000 | kg/m3 | 0 / 0 | 300 / 300 | [1700, 2300] | [1000, 4000] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 10: screed density 2000 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-21 | `c_conc` | 1000 | J/kgK | 0 / 0 | 150 / 150 | [850, 1150] | [500, 2000] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 14: concrete ceiling heat capacity 1000 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-22 | `c_lev` | 840 | J/kgK | 0 / 0 | 126 / 126 | [714, 966] | [420, 1680] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 13: levelling fill heat capacity 840 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-23 | `c_pur1` | 840 | J/kgK | 0 / 0 | 126 / 126 | [714, 966] | [420, 1680] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 12: PUR board heat capacity 840 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-24 | `c_pur2` | 840 | J/kgK | 0 / 0 | 126 / 126 | [714, 966] | [420, 1680] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 11: bonded PUR panel heat capacity 840 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-25 | `c_scr` | 1000 | J/kgK | 0 / 0 | 150 / 150 | [850, 1150] | [500, 2000] | R4 | assumed | epistemic | 01_Constructions_TwinHouses.xlsx, sheet `floor`, row 10: screed heat capacity 1000 (printed) | 11's hashed +-15 % (screed conductivity spread) applied to this printed value with no stated uncertainty |
| 15C-26 | `Rtop` | 0.1 | m2K/W | 0 / 0 | 0.015 / 0.02 | [0.085, 0.12] | [0.04, 0.17] | R4 | assumed | epistemic | 11's primary (ISO 6946 upward flow 0.10), results/11-protocol.md sec. 5 | 11's hashed range 0.085 to 0.12 from EN 1264-2 (coefficient 8.92 x dT^0.1 over dT 0.5 to 15 K); the sheet's 0.17 is the downward value |
| 15C-27 | `Rbot` | 0.17 | m2K/W | 0 / 0 | 0.04 / 0 | [0.13, 0.17] | [0.04, 0.17] | R4 | assumed | epistemic | 11's primary (ISO 6946 downward flow 0.17), results/11-protocol.md sec. 5 | 11's hashed one-sided range 0.13 to 0.17 (0.13 = the horizontal-flow value); the sheet's Rse 0.04 is an outdoor value |
| 15C-28 | `Tsup_off` | 0 | K | 0.115 / 0.115 | 0 / 0 | [-0.115, 0.115] | [-, -] | R1 | stated | epistemic | Measurement Channel List.xlsx, sheet MainExperiment_Blind, row 166 (UFH_GF_Tsup): PT100, sensor '±0.015K', acquisition '0.1 K' | stated accuracies added linearly (0.015 + 0.1 = 0.115 K) as one fixed offset; random noise averaged over the period is a separate item (aleatory, not propagated) |
| 15C-29 | `room_sens` | 0 | K | 0.115 / 0.115 | 0 / 0 | [-0.115, 0.115] | [-, -] | R1 | stated | epistemic | Measurement Channel List.xlsx, sheet MainExperiment_Blind, row 93 (aroom_living_110_AT): PT100, sensor '±0.015K (±1.5K under full sol. irradiation)', acquisition '0.1 K' | stated accuracy outside full solar irradiation, 0.015 + 0.1 = 0.115 K; the +-1.5 K under full irradiation is a scenario, not an interval (winter, mostly night heating) |
| 15C-30 | `room_ref` | 0 | K | 0 / 0 | 0.22 / 0.21 | [-0.22, 0.21] | [-, -] | R4 | assumed | epistemic | 11's measured profile (full2 file, input columns, check period flow-on means), results/11-protocol.md sec. 5 | 11's hashed range -0.22 to +0.21 K: floor-level air 0.22 K colder, globe 0.21 K warmer than the 110 cm air; reference temperature of the floor surface minus the 110 cm air |
| 15C-31 | `cell_sens` | 0 | K | 0.115 / 0.115 | 0 / 0 | [-0.115, 0.115] | [-, -] | R1 | stated | epistemic | Measurement Channel List.xlsx, sheet MainExperiment_Blind, row 107-108 (cellar_285_AT, _AT2): PT100, sensor '±0.015K', acquisition '0.1 K' | stated accuracies added linearly (0.115 K), one fixed offset applied to the mean of the two sensors |
| 15C-32 | `cell_strat` | 0 | K | 0 / 0 | 0.5 / 0.5 | [-0.5, 0.5] | [-, -] | R4 | assumed | epistemic | 11's range, results/11-protocol.md sec. 5 | 11's hashed +-0.5 K: the two co-located cellar sensors differ by 0.13 K on average and 0.60 K at most (input channels); stratification under the ceiling assumed of the same size |
| 15C-33 | `flow_gain` | 1 | - | 0 / 0 | 0.05 / 0.05 | [0.95, 1.05] | [0.5, 1.5] | R4 | assumed | epistemic | Measurement Channel List.xlsx, sheet MainExperiment_Blind, row 147-180 (UFH_*_VFR): IFM type 6000, '±2,5 l/min', resolution '0,08 l/min'; 11's working value +-5 % | the stated '±2,5 l/min' is as large as the circuit flow itself (110 l/h = 1.8 l/min) and the flow channel reads exactly 0 at zero flow, so it is not used as stated; 11's hashed +-5 % of the reading as a gain error, assumed. The literal reading is a scenario for the measured side |
| 15C-34 | `rhoc` | 1 | - | 0 / 0 | 0.005 / 0.005 | [0.995, 1.005] | [0.9, 1.1] | R3 | estimated | epistemic | 11's constant rho c = 995 x 4180 J/m3K (floor_core.py), water at 30 C | R3: Wagner and Pruss, J. Phys. Chem. Ref. Data 31(2), 387-535, 2002, doi:10.1063/1.1461829 (IAPWS-95): rho c of liquid water between 20 and 40 C lies within 0.4 % of the value used; +-0.5 % taken |

**Measured values** (R1; `results/15C/measured-aggregate.json`; per-day rows in `results/15C/private/measured.json`, not published). Heat channel (`o5_UFH_livingC1..3_calc_thP`): the data show a negative reading at zero measured flow (-24.7, -23.2, -19.5 W; sum -14.62 kWh, 7.9 % of 185.35 kWh); the measured interval is the hull of three scenarios (as given; zero-flow readings set to 0; mean zero-flow reading removed),
widened by the two PT100 (0.23 K x 45.40 kWh/K = 10.44 kWh) and a k-scaled assumed flow gain of ±5 %. P1 total: value 185.35, hull [185.35, 208.00], interval at k = 1 [164.51, 228.84] kWh. S2 up: 1798.4, interval [1519.4, 1967.0] W; S2 down: -924.4, interval [-1010.4, -788.0] W; the 14 daily heats: relative hull width 8 to 39 %. Return temperature (`_Tret`, 1554 pairs): 23.708 ±0.115 C (one PT100).
Flux (`o5_UFH_living_HF`): 1.586 ±0.459 W/m2 (the Channel List's "0.05" read as 5 % of the reading, assumed reading, plus the stated 0.38 W/m2). The Channel List's flow accuracy "±2,5 l/min" is not used as stated (as large as the circuit flow, and the flow reads exactly 0 at zero flow); read literally it would make the measured heat span about ±136 % and any model interval overlap it (reported, not used).

## 3. Protocol, amendments

Quantities (19 from one run, one input vector shared): `P1_total`, `heat_d00..13`, `Tret_mean`, `flux_mean`, `S2_up`, `S2_down` (S2 down with the protocol window (23:00, 02:00], as campaign 12 did, not the hashed code's (23:00, 03:00]). Interval at k = [x0 - e1 - k e_lo, x0 + e1 + k e_hi] clipped at the physical bounds (R1 never scaled); slopes by central differences between the range ends of every input; intervals by campaign 14's linear and one-sided corners, widened to every
end, vertex and corner run at k = 1, plus the numerical uncertainty from 11's own studies (0.62 % of the heat quantities: mesh 0.05 %, cells 0.35 %, time step 0.22 %; 0.0226 K on the return temperature; 0.0037 W/m2 on the flux). Verdict rule as in the brief. **A1** (disclosure): the ladder had run four vectors equal to range-end values (`Rp` 0.245 and 0.115, `Rtop` 0.12, flow gain 0.95) to reproduce 11's stored runs; their outputs were seen,
no range changed, none was reused. **A2** (analysis only, before any propagation run): flow gain, `rhoc` and the supply-sensor offset are the same unknowns in the model and in the measured heat, so for the heat quantities the referent is evaluated per run at that run's values (true heat = s (calc + (ds - dr) K), s = flow_gain x rhoc), keeping on the measured side only the zero-flow hull and the return sensor; V = q - hi(x), U = q - lo(x); overlap iff min V <= 0 <= max U.
Both treatments are reported; the hashed text's independent treatment stays the protocol's verdict.

## 4. Verification (check runs before the hash, declared not blind; `results/15C/ladder/`)

| step | check | worst difference | tolerance | result |
|---|---|---|---|---|
| repro | 11's primary through the `uq15c_` wrapper: 19 quantities and the Q, Tret, qdown series against `results/11/private/runs/pred-cmp-primary.npz` (not published) | 0 (bit-identical) | 1e-6 | pass |
| repro-items | P1 total ratio 0.99744449, P2 median 0.21462834 K and p90 0.86998944 K, P3 mean difference -0.64666603 W/m2, S2 up 1578.5521 W, S2 down (protocol window) -791.06854 W against `eval-cmp-primary.json` (not published) and `s2-window-check.json` | 0 | 1e-6 | pass |
| repro-ends | four end vectors (Rp 0.245, Rp 0.115, Rtop 0.12, flow gain 0.95) against 11's stored cmp-Rp-hi, -Rp-lo, -Rtop-hi, -fscale-lo | 0 | 1e-6 | pass |
| slope | dP1_total/dRp, wrapper against 11's stored runs: -120.2014 kWh per mK/W; small-step slope -124.2106 (3.3 % curvature) | 0 | 1e-6 | pass |
| asserts | 12 wrong vectors rejected, 5 right accepted, 102 planned jobs asserted; every record of the propagation is asserted again by the worker, and the analysis asserts that each end record carries the protocol end | - | all | pass |
| pool | 2 workers x 1 thread, 61 s per run, 0.20 GB | - | - | pass |
| analysis | `uq15c_analyze.py selftest`, `uq15c_a2.py selftest` (a measured value the independent treatment accepts through a measured ±5 % flow gain is rejected under A2), synthetic end-to-end run in a scratch directory | - | - | pass |

After the runs: the propagation's own end runs reproduce the ladder's four (the nominal quantities and the Rp-hi total are identical to the stored values); the end vectors equal the protocol ends (asserted in `build()`).
**Linearity** (asymmetry of the two one-sided slopes, from the range-end runs): 11 to 14 of the 31 two-sided inputs per quantity exceed 10 %, mostly layer properties with small effects (for example `rho_pur1` and `c_pur1` on the flux, near-zero slope with changing sign). Among the five widest contributors: `Rp` 6.5 to 9.7 %, `Rtop` 2.4 to 9.1 %, `flow_gain` 5.3 to 6.8 %,
`lam_scr` **21 to 24 %** (a top-five input for the total, the return temperature and both steps), `th_lev` 12 % and `lam_pur1/2` 16 to 18 % (flux). The linear corner is approximate there; the runs show it: the runs exceeded the predicted linear corner (widened to them, protocol rule): P1 total by +4.99 kWh above, return temperature by 0.032 K below, flux by 0.139 W/m2 above, S2 up by 30 W above, S2 down by 22 W below, the daily heats by up to 0.63 kWh above.

## 5. Propagation and verdicts, hashed text (independent treatment)

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured interval k = 1 | verdict | k* | U_m* | run reaches measured |
|---|---|---|---|---|---|---|---|---|---|
| P1_total | 184.88 | [133.81, 243.99] | [156.09, 215.33] | [89.262, 285.19] | [164.51, 228.84] | consistent | 0 | 0 | True |
| Tret_mean | 23.976 | [22.64, 25.201] | [23.252, 24.658] | [21.539, 26.286] | [23.593, 23.823] | consistent | 0.00771 | 0 | True |
| flux_mean | 0.93952 | [0.23197, 1.8144] | [0.53671, 1.4025] | [-0.37436, 2.2204] | [1.1269, 2.0455] | consistent | 0 | 0 | True |
| S2_up | 1578.6 | [1151.3, 2045.1] | [1336.4, 1826.2] | [781.18, 2384.4] | [1519.4, 1967] | consistent | 0 | 0 | True |
| S2_down | -791.07 | [-1041.9, -574.96] | [-918.61, -670.48] | [-1217.2, -383.93] | [-1010.4, -788.02] | consistent | 0.0677 | 0 | True |

**The 14 daily heats** (per-day values in `results/15C/private/tables-daily.md`, not published): verdict counts {'consistent': 14}, k* from 0 to 0, largest U_m* 0 kWh, 14 of 14 reached by an actual run.

**Five widest contributions per headline quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| P1_total | `Rp` -11.4 / +4.43 | `Rtop` -7.95 / +6.27 | `lam_scr` -5.27 / +4.67 | `room_ref` -4.63 / +4.85 | `L` +0 / +9.22 |
| Tret_mean | `Rp` -0.1 / +0.258 | `Rtop` -0.128 / +0.162 | `flow_gain` -0.136 / +0.132 | `lam_scr` -0.107 / +0.12 | `L` -0.214 / -0 |
| flux_mean | `cell_strat` -0.147 / +0.147 | `th_lev` -0.0298 / +0.122 | `lam_pur2` -0.0781 / +0.0719 | `Rtop` -0.0568 / +0.0721 | `lam_pur1` -0.0659 / +0.06 |
| S2_up | `Rp` -104 / +40.4 | `Rtop` -58.7 / +44.6 | `room_ref` -40.9 / +42.9 | `lam_scr` -43.8 / +38.7 | `flow_gain` -36.6 / +35.4 |
| S2_down | `Rp` -23.4 / +58.9 | `Rtop` -25 / +31.6 | `lam_scr` -22.2 / +24.8 | `L` -40.4 / -0 | `room_ref` -18.1 / +17.3 |

**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| P1_total | [136.15, 237.85] | [134.96, 236.66] | [141.65, 242.84] (116) | 0 / 4.99 | lam_conc, rho_scr, c_scr, lam_lev, lam_scr, c_conc, rho_conc, lam_pur1 |
| Tret_mean | [22.695, 25.152] | [22.721, 25.178] | [22.663, 25.065] (116) | 0.0319 / 0 | lam_conc, lam_lev, lam_scr, rho_scr, c_scr, lam_pur1, c_conc, rho_conc |
| flux_mean | [0.2498, 1.6715] | [0.23563, 1.6573] | [0.33465, 1.8108] (116) | 0 / 0.139 | rho_pur1, c_pur1, lam_conc, rho_conc, c_conc, lam_lev, rho_scr, c_scr |
| S2_up | [1178.3, 2005.3] | [1161.2, 1988.3] | [1220.5, 2035.3] (116) | 0 / 30 | rho_scr, c_scr, rho_pur1, c_pur1, lam_conc, lam_lev, lam_scr, rho_conc |
| S2_down | [-1014.9, -583.67] | [-1011.1, -579.9] | [-1037, -607.91] (116) | 22.1 / 0 | rho_conc, c_conc, lam_conc, lam_lev, rho_scr, c_scr, rho_pur1, c_pur1 |

All five headline quantities are "consistent" (overlap at k = 1 and at k = 0.5). Nominal against measured: the model's nominal P1 total is 184.88 kWh (measured 185.35, hull to 208.00); the nominal return temperature is 0.27 K above the measured value; the nominal flux 0.94 against 1.59 W/m2; S2 up 1578.6 against 1798.4 W and S2 down -791.1 against -924.4 W (ratios 0.88 and 0.86, as in 11).
**The 14 daily heats**: 14 of 14 consistent, k* 0 for every day, U_m* 0, 14 of 14 reached by an actual run; the per-day rows are in the private folder.

## 6. Amendment A2: the common unknowns counted once

| quantity | verdict A2 | k* A2 | U_m* A2 | run reaches A2 | verdict hashed text | k* hashed | U_m* hashed |
|---|---|---|---|---|---|---|---|
| P1_total | consistent | 0 | 0 | True | consistent | 0 | 0 |
| S2_up | consistent | 0.0484 | 0 | True | consistent | 0 | 0 |
| S2_down | consistent | 0.169 | 0 | True | consistent | 0.0677 | 0 |
| Tret_mean | consistent | 0.00771 | 0 | True | consistent | 0.00771 | 0 |
| flux_mean | consistent | 0 | 0 | True | consistent | 0 | 0 |

The 14 daily heats: A2 verdict counts {'consistent': 14}, k* 0 to 0.0446, largest U_m* 0 kWh, 14 of 14 reached by a run; hashed text: {'consistent': 14}, k* 0 to 0, 14 of 14 reached.

Dropping the double counting of the flow gain and the supply sensor tightens the overlap only slightly: S2 up k* 0 to 0.048 (U_m* 0), S2 down 0.068 to 0.169, daily heats 0 to at most 0.045; P1 total stays 0. **No verdict changes.** The five widest contributions to V (the model-minus-referent bound) are `Rp`, `flow_gain`, `Rtop`, `lam_scr`, `room_ref` for the total (the flow gain now enters V with -7.2 / +7.1 kWh, about as large as the measured side's ±5 % did before), the same inputs for S2 up, and `Rp`, `flow_gain`, `Rtop`, `lam_scr`, `L` for S2 down.
The return temperature and the flux are unchanged by A2 (measured-side-only sensors).

## 7. The scenarios (discrete reading choices of 11, run beside; no verdict)

| scenario | P1 total (kWh) | mean return temperature (C) | mean flux (W/m2) | S2 up (W) | S2 down (W) |
|---|---|---|---|---|---|
| nominal | 184.88 | 23.976 | 0.940 | 1578.6 | -791.1 |
| delay (supply transport delay) | 180.94 | 23.858 | 0.922 | 1511.6 | -784.3 |
| start stamp | 184.88 | 23.795 | 0.940 | 1512.8 | -698.2 |
| 21 mm pipe, axis 12 mm | 189.00 | 23.885 | 0.950 | 1615.8 | -812.5 |
| pitch 118 mm | 195.96 | 23.717 | 0.858 | 1651.2 | -832.0 |

All five are inside the k = 1 intervals of Sec. 5. The pitch scenario brings the return temperature to 23.717 C, 0.009 K from the measured value; it is a reading of the area per pipe length (11 removed it from its rule), not a result.

## 8. Five largest contributions per quantity

In the table of Sec. 5 (corner contribution at k = 1, lo / hi): P1 total: `Rp` -11.4 / +4.4 kWh, `Rtop` -8.0 / +6.3, `lam_scr` -5.3 / +4.7, `room_ref` -4.6 / +4.9, `L` 0 / +9.2. Return temperature: `Rp` -0.10 / +0.26 K, `Rtop` -0.13 / +0.16, `flow_gain` -0.14 / +0.13, `lam_scr` -0.11 / +0.12, `L` -0.21 / 0. Flux: `cell_strat` ±0.147, `th_lev` -0.03 / +0.12, `lam_pur2` ±0.075, `Rtop` -0.06 / +0.07, `lam_pur1` ±0.063 W/m2.
S2 up: `Rp` -104 / +40 W, `Rtop` -59 / +45, `room_ref` ±42, `lam_scr` -44 / +39, `flow_gain` ±36. S2 down: `Rp` -23 / +59, `Rtop` -25 / +32, `lam_scr` -22 / +25, `L` -40 / 0, `room_ref` ±18. The daily heats' widest contributions are `Rtop`, `Rp`, `room_ref`, `L`, `lam_scr`.

## 9. What this means for 11's diagnosis

- **P2 (return temperature) and P3 (downward flux) are not shown to be model form.** The inputs and the measured channels, with the uncertainties the sources support (and the generic ±15 % where they do not), can account for both without any change to the model. The return temperature needs one assumed input at one end (the pipe length) or the sensor offsets together; the flux needs several inputs and the stated sensor and sheet ranges together.
- **They are not shown to be input uncertainty either.** The intervals are wide (heat ±25 to 30 %), most ranges are assumed, and the overlap says only that the measured values are not excluded. 12's finding that joint variation of 11's own ranges passes P3 at 1 of 129 settings (by 0.004 W/m2) is consistent with this: with the measured side's ±0.46 W/m2 added, the flux overlap is easy, and without it the downward flux is too low in every setting.
- **11's other readings stand as they were:** P1 and the screening items (S1, S2) were not failures; the naive baseline still shows that S1 and S2 are driven largely by the measured flow and supply. Model form is not propagated and sits beside the intervals: the 2-D section (no 3-D run), the three circuits assumed identical in length (C3's return temperature 0.7 K off in 11), no controller, quasi-steady water, and 11's P3 candidates
  (lateral heat flow and unheated edge strips, the flux sensor's position under the floor, the cellar-air reference, the two interleaved zones).
- The heat quantities carry the heat channel's own off-reading: 7.9 % of the measured heat, which 11's note had flagged; under the hull of the three data scenarios the measured total ranges from 185.35 to 208.00 kWh, and the 0.3 % total agreement is not independent of it.

## 10. Limits

Wide intervals, hence little power to refute: a "consistent" verdict means not excluded. Ranges are assumed for 29 of 34 inputs and the generic ±15 % carries 14 of them; k* is the factor on them. The measured heat's interval rests on three scenarios of the off-reading, a stated sensor accuracy and an assumed gain; the flow meter's accuracy entry is ambiguous and was not used as stated. 14 days of one house, one 2-D section; the numerical uncertainty is from a convergence
study on the check period applied to the comparison period. The linear corner is approximate for the layer properties (asymmetry above 10 %), which the runs widen. Model form and the flow-meter and flux-sensor installation (position, contact) are not propagated. Per-day and per-interval results stay private; this report holds aggregates. The levels below are what the standard's own words support, not a change to the credibility report.

## 11. DP, IP and UC of 11 after this work (by the standard's words; `credibility-7009B.md` (not published) is not edited)

Before: DP 1, IP 1, UC 2 (`credibility-7009B.md` (not published) sec. 5).
- **DP 1 to 2.** Level 2 (Table 7): “Most data are known and traceable to formal documentation. Processes to establish significant data are known. Uncertainties in all data are at least estimated.” [2] The measured channels are in a documented data set with a specification [1], and each of the three measured quantities now has an uncertainty estimated by a stated rule: the stated PT100 accuracies, the stated flux accuracy (with an assumed reading of "0.05"), and the heat channel's off-reading bracketed by three data scenarios with an assumed ±5 % gain. Not level 3 (“All significant data are acceptable in terms of accuracy, precision and uncertainty”) [2]:
  the heat channel reads below zero at zero flow (7.9 % of the measured heat) and the flow meter's accuracy entry cannot be read as stated.
- **IP 1 to 2.** Level 2 (Table 16): “Most input data are known and traceable to formal documentation. Processes to establish significant data are known. Uncertainties in all data are at least estimated.” [2] All 34 inputs carry a range by a written rule (4 stated, 1 estimated from a cited source, 29 assumed with a reason). Not level 3: the ranges that carry the overlap are mostly assumed, not shown acceptable.
- **UC stays 2.** Level 2 (Table 17): “Most sources of uncertainty are identified, expressed quantitatively, and correctly classified based on SME opinions and/or by deduction from experimental data. Propagation of the uncertainty to output quantities are addressed by reduced order (e.g., monotonic or boundary analysis) and/or reduced dimension propagation.” [2] Range-end, corner and vertex runs are boundary analysis. Level 3 is “Quantitative estimates of uncertainties are reported for most output quantities after a propagation of all known sources of uncertainty.” [2] Model form (the 2-D section, the identical circuits, the P3 candidates) is a known source and is not propagated.
- VAL is not asked here: the standard's minimum for a favourable comparison is “some overlap between the uncertainty intervals around the means” (E.3.4) [2]; overlap exists for every quantity, with the caveats of Sec. 9 and 10.

## Files

`results/15C-protocol.md`, `results/15C-protocol-A1.md`, `results/15C-protocol-A2.md`, `results/15C/protocol.sha256`, `protocol-A1.sha256`, `protocol-A2.sha256`, `results/15C/run.log`, `results/15C/inventory.md`, `results/15C/measured-aggregate.json`, `results/15C/summary.json`, `summary-a2.json`, `tables.md`, `tables-a2.md`, `results/15C/jobs/`, `results/15C/ladder/`, `viz/15C-intervals.png`
(a chart of the five headline quantities: model interval at k = 1, 0.5 and 2, run extremes, measured interval, verdict, k*, U_m*, no per-day value),
`scripts/uq15c_inputs.py`, `uq15c_quant.py`, `uq15c_model.py`, `uq15c_worker.py`, `uq15c_pool.py`, `uq15c_plan.py`, `uq15c_analyze.py`, `uq15c_verify.py`, `uq15c_chart.py`, `uq15c_a2.py`, `uq15c_phase2.sh`.
Git-ignored (data and everything per day or per interval): `results/15C/private/` (run records, measured values, per-day tables, ladder series; not published).

## References

[1] M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools - Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020, doi: 10.24406/fordatis/76.2 (handle https://fordatis.fraunhofer.de/handle/fordatis/161.2).
[2] NASA, "Standard for Models and Simulations," NASA-STD-7009B, Mar. 2024.
[3] W. Wagner and A. Pruss, "The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use," J. Phys. Chem. Ref. Data, vol. 31, no. 2, pp. 387-535, 2002, doi: 10.1063/1.1461829.
[4] CEN, "Water based surface embedded heating and cooling systems - Part 2: Floor heating: Prove methods for the determination of the thermal output using calculation and test methods," EN 1264-2; ISO 6946:2017, "Building components and building elements - Thermal resistance and thermal transmittance - Calculation methods"; both as cited in `results/11-protocol.md` sec. 5, text not re-read.
[5] `results/14-uncertainty-03-04.md` and `results/14-protocol.md` (campaign 14, the method).
