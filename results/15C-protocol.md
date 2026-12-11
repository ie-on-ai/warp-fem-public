# 15C protocol: input and referent uncertainty for campaign 11 (Annex 71 floor model)

Written 2026-12-01 (KST; the time is in `results/15C/protocol.sha256`) **before any propagation run**. It is not changed after the hash is taken; a later change is an amendment
(`results/15C-protocol-A1.md`, hashed before its first run) and the verdict stays under this text. Its SHA-256 and the SHA-256 of every `scripts/uq15c_*.py` are in
`results/15C/protocol.sha256`. Data: Kersken and Strachan, IEA EBC Annex 71 Twin House O5 [1] (CC BY-SA 4.0), in `results/11/private/` and, for everything derived per day or per interval,
only in `results/15C/private/` (git-ignored). Claude only; no company data. The brief is `physicsnemo/.dispatch/CAMPAIGN-15-UNCERTAINTY.md` (part C). Campaign 11's and 12's files are imported, never edited.
Method: campaign 14's (`results/14-protocol.md`, rules R1 to R4, corner and vertex runs, k*, U_m*), applied to campaign 11's model.

## 1. Question

Campaign 11 compared the floor model with the measurements and gave verdicts (prediction "not decidable", screening "fit", P3 downward flux "disagrees") without an uncertainty on the inputs
or on the measured values; 12 varied 11's assumed inputs jointly but not the measured values. Do the measured values lie inside the model's interval once every input and every measured value carries an
uncertainty estimated from the sources? Inside: 11's P2 failures at four settings and its P3 miss are not shown to be model form. Outside even with doubled ranges: the diagnosis (the downward heat loss is the part to fix first) stands on
firmer ground. The answer also bears on DP, IP and UC of 11 in the credibility report (NASA-STD-7009B [2], E.3.4: overlap of uncertainty intervals).

## 2. What was known when this was written (this protocol is not blind)

- Every baseline model value of 11 (primary P1 total ratio 0.997, P2 median +0.21 K and p90 0.87 K, P3 0.94 against 1.59 W/m2, S2 up/down ratios 0.88 / 0.86) and every measured value were known and are in `results/11-annex71-floor.md`; 12's
  129 joint settings and 11's off-reading note (the heat channel reads below zero at zero flow, -14.6 kWh, 7.9 % of the measured heat) were known.
- The measured intervals of Sec. 5 were computed before this hash (`scripts/uq15c_analyze.py measured`; aggregates in `results/15C/measured-aggregate.json`) so their numbers are written here; the 14 daily values are in `results/15C/private/measured.json`.
- Check runs before the hash, declared not blind (Sec. 9): the wrapper reproduces 11's stored primary and three one-at-a-time settings (bit-identically), two small-step runs for the slope check, and a two-job pool test.
  **No range-end run, corner run or random-vertex run of this protocol has been made**; the linearity report (asymmetry of the one-sided slopes) is computed from the range-end runs, so it comes with the propagation.
- Ranges follow rules R1 to R4 only, never their effect on the result. Where 11 hashed a range, that range is used as the campaign's own hashed bound (R4) and said so; 11's hashed ranges were themselves chosen before 11's comparison runs.

## 3. Quantities (11's definitions; its verdicts are not changed)

Level-3 model (1494 nodes), N = 64 water cells, dt = 2.5 min, comparison period 2019-01-04 to 2019-01-18, uncalibrated, as 11's primary (`floor_compare.run_model`, `floor_core.py`). 19 quantities, all from one run, so one input vector is shared by all of them:

| quantity | meaning |
|---|---|
| `P1_total` | total delivered heat of the three living circuits over the 14 days, kWh |
| `heat_d00` to `heat_d13` | the 14 daily heats, kWh (day d = stamps in (d x 1440, (d + 1) x 1440] minutes after 2018-12-07 00:00) |
| `Tret_mean` | mean return temperature over the 1554 steady-flow pairs of 11 (pooled C1 to C3), C; model and measurement at the same stamps |
| `flux_mean` | P3: mean over the 14 days of the daily mean downward heat flux at the cellar ceiling (`o5_UFH_living_HF`), W/m2 |
| `S2_up` | mean over the days of the change of the living power across the 06:00 up-step, (06:00, 09:00] minus (03:00, 06:00], W |
| `S2_down` | the same across the 23:00 down-step, protocol window (23:00, 02:00] minus (20:00, 23:00], W |

Refinement of the brief's list, with the reason: (a) the S2 down-step uses the protocol's window (23:00, 02:00], as campaign 12 did, not the hashed `floor_compare.py:165` window (23:00, 03:00], which 11's report records as a deviation
(model -791 W, not -801 W); (b) P2's own criteria (median and 90th percentile of the pair differences) are not intervals of one quantity, so the brief's mean return temperature over the same pairs is used; 11's P2 items are reproduced
only as the check of Sec. 9; (c) no other quantity of 11 (P1's day fraction, S1's Spearman, S2's ratios) is a measured value with its own interval: they are functions of the 19, and the daily heats and the two step means carry them.
The per-day and per-interval values of these quantities stay in `results/15C/private/`.

## 4. Inventory of inputs

### 4.1 Rules and classification

- **R1** the source states a tolerance, accuracy, range, resolution or sample count: use it, never scaled by k. **R2** (read from a figure) is not used: nothing here is read from a figure. **R3** printed value without uncertainty: a cited
  public source for the variability of that property class, flagged "estimated". **R4** assumed: a range with a written reason (a physical bound, the source's own text, or 11's hashed ranges, `results/11-protocol.md` sec. 5), flagged "assumed".
- Interval at factor k on the R3/R4 half-widths: [x0 - e1 - k e_lo, x0 + e1 + k e_hi], clipped at the physical bounds in the table; e1 is the R1 part. **All inputs are epistemic**: the value is fixed but unknown for this house, propagated as an interval,
  no distribution given. Sensor random noise (aleatory) is not an input: the stated accuracies are treated as fixed calibration offsets (one value per sensor for the period); the random part averages out over the 14-day aggregates (the flow channel's resolution 0,08 l/min = 4.8 l/h
  per reading, uniform, gives a standard error of the mean flow of 4.8/sqrt(12)/sqrt(2016) = 0.03 l/h, negligible; the heat channel's 10 W steps likewise) and the source gives no noise figure to propagate.
- Generic widths: the +-15 % of the printed layer conductivities, densities and heat capacities is 11's own hashed +-15 % on the screed conductivity ("stated physical spread of screed conductivity"), applied to values with no stated uncertainty; no source here supports a narrower or
  wider figure, k* reports the factor. Layer thicknesses and the pipe spacing and diameter get the rounding of the last printed digit, the smallest range the source supports; the true tolerances are probably larger and are not invented.
- Curves: none (the model has no curve input). Discrete reading choices are scenarios (Sec. 6), not intervals.
- Count by rule: **34 inputs: R1 4 (`th_lev`, `Tsup_off`, `room_sens`, `cell_sens`), R3 1 (`rhoc`), R4 29.** Five widest ranges (relative width at k = 1): `th_lev` 104 % (R1, the sheet's own note 4 to 29 mm), `Rp` 87 % (11's hashed range for the pipe wall plus water-side resistance),
  `Rtop` 35 % (EN 1264-2 over 0.5 to 15 K), then the +-15 % group at 30 % (insulation conductivities, densities and heat capacities) and `zc_rel` 30 % (the pipe axis, 10 to 13 mm). Offsets (nominal 0): `room_ref` -0.22 to +0.21 K, `cell_strat` +-0.5 K, the three sensor offsets +-0.115 K.
- Not inputs and not propagated: the model form of Sec. 7. Water properties enter only as the product `rhoc` x `flow_gain` (flow enters the model only through m c), implemented as one factor `fscale`.

### 4.2 The inventory (every input: nominal, range, rule, class, reason)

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

Implementation notes: `rho_*` and `c_*` are separate inputs and enter 11's model as the product rc = rho c; `room_sens` and `room_ref` add into 11's `dT_room`, `cell_sens` and `cell_strat` into `dT_cell`, `flow_gain` and `rhoc` multiply into `fscale`, `Tsup_off` is `dtsup`
(`scripts/uq15c_inputs.py`, `to_run`). Wherever an input is at its nominal value 11's literal is kept, so the nominal run is 11's primary (Sec. 9).

## 5. Measured values and their reading uncertainty (R1; `scripts/uq15c_quant.py`, `measured_intervals`)

All from `Experiment1 - open/Twin_house_O5_exp1_full2_10min.xlsx` (`o5_UFH_livingC1/C2/C3_calc_thP`, `_Tret`, `o5_UFH_living_HF`) and the Annex 71 Measurement Channel List [1]; the source states no flow-meter datasheet. The interval at factor k is
[hull_lo - r1 - k h4, hull_hi + r1 + k h4]; r1 is R1 and fixed, h4 is the R4 part that scales with k.

- **Heat (`P1_total`, the 14 daily heats, `S2_up`, `S2_down`).** The data show how the heat channel reads at zero true heat: with a circuit's measured flow at zero, `calc_thP` averages -24.7, -23.2 and -19.5 W (C1, C2, C3; 1302, 1302 and 1300 of 2016 intervals, sum -14.62 kWh, 7.9 % of the
  measured 185.35 kWh), where the model gives 0 W. Three data scenarios bracket the reading, and the **measured interval is their hull**: (A) as given; (B) readings at zero flow set to 0 (the off-reading is an artefact of zero flow only); (C) the mean zero-flow reading of each circuit removed from every reading
  (a constant channel offset). P1 total: A 185.35, B 199.97, C 208.00 kWh, hull [185.35, 208.00]. S2 up: A 1798.4, B 1688.0 W (C leaves the step unchanged), S2 down: A -924.4, B -874.0 W. The daily heats get the same three scenarios day by day (relative hull width 8 % to 39 %).
  Added to the hull, fixed (R1): the two temperature sensors of the heat calculation (supply and return PT100, each sensor "±0.015K" plus acquisition "0.1 K" = 0.115 K, linear sum 0.23 K) times the measured flow x rho c: 0.23 K x 45.40 kWh/K = **10.44 kWh** on the total
  (0.27 to 1.19 kWh per day), 0.23 K x 342.0 W/K = 78.7 W on `S2_up`, 0.23 K x 173.1 W/K = 39.8 W on `S2_down`. Added with k (R4, assumed): the flow gain of the meter, **+-5 %** of the largest absolute value of the hull (10.40 kWh on the total, 89.9 W on `S2_up`, 46.2 W on `S2_down`). The channel list's
  flow accuracy "±2,5 l/min" is not used as stated (it is as large as the circuit flow itself, 110 l/h = 1.8 l/min, and the flow reads exactly 0 at zero flow); its literal reading is a scenario for the measured side only: an error of 2.5 l/min on 110 l/h would make the measured heat interval span about +-136 % of its value, so any model interval would overlap it; this is reported, not used for the verdict.
  The flow gain is one unknown in both the model (input `flow_gain`) and the measured heat; treating them as independent intervals is wider than treating them as one common value, so it is the conservative choice for an "inconsistent" verdict.
- **Mean return temperature (`Tret_mean`).** 23.708 C over the 1554 pairs; R1: one PT100, 0.115 K (interval at k = 1: [23.593, 23.823] C). The synchronism of the 1 s measurement with the 10-min model (transport delay about 7 min) is model form, a scenario (Sec. 6).
- **Mean downward flux (`flux_mean`).** 1.5862 W/m2 (14 days, all valid); R1: the channel list's "0.05" read as 5 % of the reading (assumed reading of an unlabelled number) plus the stated 0.38 W/m2: half-width 0.0793 + 0.38 = 0.4593 W/m2 (interval [1.127, 2.045]).
- **Measured values at k = 1**: `P1_total` [164.51, 228.84] kWh; `S2_up` [1519.4, 1967.0] W; `S2_down` [-1010.4, -788.0] W. If the measured value had no stated uncertainty, U_m* would be reported instead (Sec. 8): it is reported for every quantity here as well.
- Classification: the zero-flow offset, the temperature offsets and the flux accuracy are epistemic (fixed for the period); the 10-min noise is aleatory and averaged out (above).

## 6. Scenarios (discrete reading choices; run beside, no verdict; the verdict is under the reading 11 used)

`sc-delay` (plug-flow transport delay of the supply temperature, 11's `delay`); `sc-shift` (the 10-min stamp read as the start of the interval, 11's `diag-shift`; the setpoint channel shows end stamps); `sc-do21` (pipe outer diameter 21 mm with the axis at 12 mm: the specification's
"nominal internal diameter 17 mm" read literally; 11's `diag-do21`); `sc-pitch118` (pipe pitch 118 mm = 33.6 m2 / 285 m, removed from 11's rule as an area per length, not a spacing). One run each at the nominal values of every other input; their 19 quantities are reported next to the intervals.

## 7. Propagation

- **Slopes** of every quantity by central differences between the runs at the two ends of the k = 1 interval of each input (the other 33 inputs nominal): 65 end runs (31 inputs two-sided, 3 one-sided: `zc_rel`, `L`, `Rbot`) and the nominal run. s- = (q0 - q(lo))/(x0 - lo),
  s+ = (q(hi) - q0)/(hi - x0), secant (q(hi) - q(lo))/(hi - lo) (no adjoint gradient exists in 11's model). The asymmetry |s+ - s-|/max is reported per input and quantity; above 10 % the linear corner is approximate there and the corner runs are relied on.
- **Interval at k** by campaign 14's two corners (`scripts/uq14_logic.py`, imported): the linear corner (secant slopes) and the one-sided corner (s- below, s+ above), union, plus the numerical uncertainty. At k = 1 widened to every end, vertex and corner run. For k > 1 it contains the k = 1 interval.
- **Corner runs:** for every one of the 19 quantities one forward run at the vertex predicted to give its minimum and one for its maximum (distinct vertices only, at most 38 jobs, `uq15c_analyze.py corners`), **plus 32 random vertices** of the k = 1 box (seed 15, `numpy.random.default_rng(15)`, each input at its lower or upper end with equal probability;
  every input has a range, so each vertex sets all 34). If any run exceeds the predicted extremes the interval is widened to it and the exceedance is reported.
- **Numerical uncertainty** (from 11's own convergence studies on the check period, `results/11/runs/ladder.json`; mesh level 3, water cells 64, time step 2.5 min, Richardson estimates minus the values at those settings): relative 0.62 % of the heat quantities (mesh 0.05 %, cells 0.35 %, time step 0.22 %; applied to `P1_total`,
  the daily heats and the two step means), 0.0226 K on `Tret_mean`, 0.0037 W/m2 on `flux_mean`; added on both sides of the model interval. The studies were made on the check period and are applied to the comparison period by that rule (an extrapolation, stated).
- **Reuse of campaign 12's runs: none.** 12's design A varies six inputs at 11's ranges; this protocol's ranges for the same inputs differ in the sensor parts (the `Tsup_off`, `room_sens`, `cell_sens` offsets are 0.115 K here, 11 had 0.1 K and no sensor part on the room and cellar), so no 12 setting equals a vertex here.
  11's 21 stored one-at-a-time series are used only as the check of Sec. 9 (Rp-hi, Rp-lo, Rtop-hi, fscale-lo have the same input values as the wrapper's end runs).
- **Model form is not propagated**, and is listed beside the intervals, not added: the 2-D section (no 3-D run, no spiral corners, no manifold zone); the three circuits assumed identical in length (C3's return temperature is 0.7 K off in 11, C1 -0.06 K); no controller (valves and heat pump act only through the measured flow and supply);
  quasi-steady water without transport delay; perfect pipe-to-screed contact and no lateral heat flow in the slab. **11's P3 candidates** (post-hoc, none tested in 11): lateral heat flow and unheated edge strips, the flux sensor's position under the floor (its x, y is unknown), the cellar-air reference temperature,
  and the two interleaved zones. 12's finding that joint variation of the assumed inputs overturns P3 at 1 of 129 settings, by 0.004 W/m2, is also listed there.

## 8. Verdict rules, k*, U_m*

For each of the 19 quantities, with U_m = 0 (reading uncertainty only; measured interval of Sec. 5, whose R4 flow-gain part scales with k together with every R3/R4 half-width of the inputs):
- **inconsistent** if the model and measured intervals do not overlap at the protocol ranges (k = 1, widened) and still do not with every R3 and R4 half-width doubled (k = 2, clipped at the physical bounds of the table);
- **consistent** if they overlap at k = 1 and still do with every R3 and R4 half-width halved (k = 0.5);
- otherwise **not decidable under the protocol**.
**k\*** is the smallest factor on all R3/R4 half-widths (inputs and the measured flow-gain part) at which the intervals overlap (0 if they overlap with the R1 parts alone, found by bisection on k in [0, 1000], "inf" if they do not overlap even at the physical bounds).
**U_m\*** is the gap between the two intervals at k = 1 (0 if they overlap); the campaign-wide value is the maximum over the quantities. Also reported for every quantity: whether an actual run (the range of all end, vertex and corner runs, plus the numerical uncertainty) reaches the measured interval at k = 1 (not only the linear sum),
the five widest contributions, and the runs against the predicted linear corner. The 14 daily heats are reported as counts of verdicts, the range of k*, the largest U_m* and the number reached by a run; their per-day rows are private.

## 9. Verification ladder (check runs, declared not blind; `results/15C/ladder/`, log lines `ladder-*` in `results/15C/run.log`)

| step | check | worst difference | tolerance | result |
|---|---|---|---|---|
| repro | 11's primary through the wrapper: the 19 quantities and the Q, Tret, qdown series against `results/11/private/runs/pred-cmp-primary.npz` | 0 (bit-identical) | 1e-6 relative | pass |
| repro-items | P1 total ratio 0.99744449, P2 median +0.21462834 K and p90 0.86998944 K, P3 mean difference -0.64666603 W/m2, S2 up 1578.5521 W and S2 down (protocol window) -791.06854 W, against `results/11/private/runs-json/eval-cmp-primary.json` and `results/11/s2-window-check.json` | 0 | 1e-6 | pass |
| repro-ends | the wrapper's end runs Rp-hi (0.245), Rp-lo (0.115), Rtop-hi (0.12), flow gain 0.95 against 11's stored cmp-Rp-hi, cmp-Rp-lo, cmp-Rtop-hi, cmp-fscale-lo | 0 (bit-identical) | 1e-6 | pass |
| slope | dP1_total/dRp from the wrapper's two runs and from 11's two stored runs: -120.2014 kWh per mK/W both; small-step central slope (+-1 % of Rp): -124.2106, 3.3 % from the range secant (curvature, expected) | 0 | 1e-6 | pass |
| asserts | the wrapper rejects 12 wrong vectors (wrong end, outside the interval, extra or unknown input, wrong kind) and accepts 5 right; the 102 planned jobs pass the same assertions | - | all | pass |
| pool | 2 workers x 1 thread, two check jobs, logs with the resolved overrides, 61 s each, 0.20 GB | - | - | pass |
| analysis | `uq15c_analyze.py selftest` (synthetic model, verdict, k*, U_m*, corner vertices) and `uq15c_verify.py synthetic` (planner to report on synthetic run records of the real 34-input inventory, in a scratch directory outside `results/`): the corner, vertex, widening, verdict and table code ran end to end | - | - | pass |

- The one-at-a-time ranges of 11 equal this protocol's end values for `Rp`, `Rtop`, `flow_gain`, `lam_scr`, `Rbot`, `zc_rel`, `L`, `th_lev` (and `room_ref`, `cell_strat` as one-sided parts); the check above uses the four with stored series.
- Linearity (asymmetry of the one-sided slopes per input) is reported with the propagation (Sec. 7): it needs the range-end runs.
- Every planner and worker asserts the variant and the range it is running (`uq15c_model.assert_vector`, called by the planner when it writes a job and by the worker before it runs it; the resolved overrides of 11's parameters are in the log line and the record; the analysis asserts that every end record carries
  the protocol end of its input).

## 10. Memory and run rules (brief, verbatim in substance)

The memory guard (36 GB, pattern `(scripts/(uq15[abc]|chen|sun|floor|joint12)_|warp-fem/\.venv/bin/python)`, log `results/15/footguard.log`, until 2026-12-02 16:15 KST) is the main session's; none is started here. All runs start as `.venv/bin/python scripts/uq15c_...` from `warp-fem` with `VIRTUAL_ENV` unset,
log lines `HH:MM:SS start <id> free=<n>% :: <args>` and `HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>` in `results/15C/run.log`; results are appended to `results/15C/private/runs/*.jsonl` after every run. `memory_pressure | tail -1` must show >= 45 % free before each start (polled every 30 s by the worker).
Per-solve budget 1 GB: measured peak 0.20 GB (`/usr/bin/time -l`, the first run, 1 thread; 0.20 to 0.21 GB in the ladder), so the estimate is 0.4 GB per run; 15C's share of the parallel budget is 2 GB with at most 2 workers x 1 thread: 2 x 0.4 = 0.8 GB, within it. If a measured peak exceeds its estimate by more than 30 % the
estimates are raised before the next start. A guard kill is a failed run: logged and the load reduced; after a crash or reboot nothing is relaunched, what was running is reported. Blender is not used. If a permission check refuses a start the runs continue serially and the main session is told. Never touched: `~/workspace/ts-models`, `~/workspace/ai-brief`; nothing installed; steps are chained with `&&`.

**Run plan (phase 2, after the main session's "go"):** (1) `uq15c_plan.py ends` jobs: nominal + 65 end runs (`jobs/ends.jsonl`); (2) `uq15c_analyze.py corners` then the corner jobs (at most 38, `jobs/corners.jsonl`); (3) 32 random vertices (`jobs/rv.jsonl`); (4) 4 scenarios (`jobs/scen.jsonl`); (5) `uq15c_analyze.py report`, `uq15c_chart.py`.
At most 140 runs of about 61 s on 2 workers: my estimate 70 to 75 min.

## 11. Amendments

Any change after the hash is an amendment file `results/15C-protocol-A1.md` (numbered), with its reason and its own hash, written before its first run; the verdict stays under this hashed text and the amendment is reported next to it.

## References

[1] M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools - Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020, doi: 10.24406/fordatis/76.2 (handle https://fordatis.fraunhofer.de/handle/fordatis/161.2), including the experimental specification v1.0, the Measurement Channel List and `01_Constructions_TwinHouses.xlsx`.
[2] NASA, "Standard for Models and Simulations," NASA-STD-7009B, 2024.
[3] W. Wagner and A. Pruss, "The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use," J. Phys. Chem. Ref. Data, vol. 31, no. 2, pp. 387-535, 2002, doi: 10.1063/1.1461829.
[4] CEN, "Water based surface embedded heating and cooling systems - Part 2: Floor heating: Prove methods for the determination of the thermal output using calculation and test methods," EN 1264-2; and ISO 6946:2017, "Building components and building elements - Thermal resistance and thermal transmittance - Calculation methods": both as cited in `results/11-protocol.md` sec. 5; their text was not re-read for this protocol.
