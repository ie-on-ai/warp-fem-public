# 04 and 06: do the model trends follow the measured trends? (HU-TREND-001)

Re-run 2026-12-11. Post-hoc description of data already seen. It is a description, not a verdict. No pass/fail
rule was set before looking, none is invented here, and nothing was solved: every model number is read from a
stored run output.

Records re-run 2026-12-11: outputs, timings and memory are those of that re-run (results/rerun-2026-12-11/REPORT.md).

## What was compared

- **Measured (15 values, µm, unsigned maxima):** `results/04-protocol.md` lines 40-44 (Fig. 12 data labels;
  step 5 also Table 5); same numbers in `results/06/nl-q-h10.json`, key `meas.L/S/D`. 04 and 06 agree on
  them. The paper states no method, support, orientation, temperature or sample count
  (`results/06-hu-nonlinear.md` line 61).
- **Model cases:** the six cases the two campaigns report on their reporting meshes:
  04 model P (linear, free, h = 12.5 mm, protocol); 06 case (i) nonlinear free panel and the four assumed
  supports of case (ii) (nonlinear, quarter, h = 10 mm, protocol). Flat-table values use k = 10 N/mm3, as
  06 reports them after its penalty rule (`results/06/nl-q-h10-kc10-all.json`, keys `steps.N`,
  `supports.N.<case>`; the pins cases do not depend on k). 04 and 06 do not disagree on any shared case:
  P (04) and the free NL panel (06 (i)) are different models, so both are shown. The 04 paper-setting runs
  and variants are not used.
- **Magnitudes.** Measured values carry no sign, so protocol 04 compares magnitudes. Trends are therefore on
  |model|; the signed model value is shown next to it. Positions: L, S, D as the protocols define them.
- All model values are read from JSON keys, none from a figure. Nothing needed was missing, except the
  measurement repeatability (below).

## The three checks

(a) **Sign** of the change in magnitude between consecutive steps, at each position: 4 transitions x 3
positions = 12 per case. (b) **Ordering** of L, S, D within each step: 5 per case. (c) **Ratio** of the largest
to the smallest absolute change between steps, per position.

Chance rates: a sign matches by chance 1/2 (12 signs per case: 6 expected). An ordering of 3 positions matches by
chance 1/3! = 1/6 (5 orderings per case: 0.83 expected). Ratio (c) has no chance rate and no match rule here;
both ratios are shown.

## Summary

| Case | Signs matching (of 12) | Orderings matching (of 5) | Ratio largest/smallest change, L / S / D (measured: 46.9 / 58.9 / 83.2) |
|---|---|---|---|
| 04 P (linear, free) | 7 | 1 | 1.4 / 1.4 / 1.4 |
| 06 (i) NL free | 4 | 1 | 6.0 / 2.0 / 1.1 |
| 06 (ii) flat table, RDL up | 7 | 1 | 3.5 / 3.3 / 3.9 |
| 06 (ii) flat table, RDL down | 8 | 1 | 27,260 / 25,065 / 414 (ill-conditioned, see limits) |
| 06 (ii) corner pins, RDL up | 7 | 1 | 2.6 / 1.3 / 1.3 |
| 06 (ii) corner pins, RDL down | 9 | 1 | 129.5 / 36.6 / 1.8 |
| **Total** | **42 of 72** (chance 36) | **6 of 30** (chance 5) | |

- **Signs:** 42 of 72 match, against 36 expected by chance. Split by transition (a description chosen after
  seeing the data, not a rule): for steps 3-4 and 4-5, where the measured change is 70 to 298 µm, 31 of 36
  match; for steps 1-2 and 2-3, where the measured change is 2.6 to 16.9 µm, 11 of 36 match. The late
  transitions are growth in the measured values and in every model; this is mostly "both grow", not a finer
  agreement. The exception is NL free (4 of 6 late) and pins-down (3 of 6 late, then 6 of 6 early).
- **Orderings:** 6 of 30 match, against 5 expected by chance. Each case matches exactly one step of five. In
  04 P, NL free and both pins cases the matched step is step 2 (D > S > L); these models order D > S > L at
  every step (pins-down at step 5: L > S > D), while the measurement has S > D > L at step 1, L > D > S at steps
  3 and 4 and D > L > S at step 5. The two flat-table cases order D > L > S from step 2 on and match only step 5,
  the one step where the measurement has that order; for flat-down that step-5 order is a near-tie (2,027 / 2,025 /
  2,048 µm), and step 4 is a near-tie too. The nonlinear free panel bends along y: L is near zero at step 5
  (0.02 : 0.83 : 1 against the measured 0.94 : 0.55 : 1, `results/06-hu-nonlinear.md` line 351).
- **Ratios:** the measured ratio is 47 to 83. The model ratios are 1.1 to 6.0 for four cases, so the models
  change by similar amounts between steps where the measurement changes by very different amounts. The two
  larger values (flat-down, pins-down) come from a smallest change near zero and are ill-conditioned.

## Per-case tables

Δ meas and Δ model are the change from the previous step in the magnitude. "Order" columns are filled on the
L row of each step. Near-tie means max/min of the three model magnitudes < 1.02.

### 04 P (linear, free)

Source: `results/04/runs/P-h12.5.json, stages.stepN.L/S/D`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | -91.1 | – | – | – | S > D > L | D > S > L | no |
| 1 | S | 47.8 | -124.0 | – | – | – |  |  |  |
| 1 | D | 45.41 | -215.0 | – | – | – |  |  |  |
| 2 | L | 26.2 | +1206.9 | -4.70 | +1115.8 | no | D > S > L | D > S > L | yes |
| 2 | S | 30.9 | +1642.7 | -16.90 | +1518.7 | no |  |  |  |
| 2 | D | 41.83 | +2849.5 | -3.58 | +2634.5 | no |  |  |  |
| 3 | L | 39.8 | +2790.1 | +13.60 | +1583.2 | yes | L > D > S | D > S > L | no |
| 3 | S | 28.3 | +3803.7 | -2.60 | +2161.0 | no |  |  |  |
| 3 | D | 30.36 | +6631.0 | -11.47 | +3781.5 | no |  |  |  |
| 4 | L | 213.9 | +4041.4 | +174.10 | +1251.3 | yes | L > D > S | D > S > L | no |
| 4 | S | 98.1 | +5508.6 | +69.80 | +1705.0 | yes |  |  |  |
| 4 | D | 161.73 | +9598.0 | +131.37 | +2967.0 | yes |  |  |  |
| 5 | L | 434.2 | +5335.4 | +220.30 | +1294.0 | yes | D > L > S | D > S > L | no |
| 5 | S | 251.3 | +7271.1 | +153.20 | +1762.5 | yes |  |  |  |
| 5 | D | 459.75 | +12661.9 | +298.02 | +3063.9 | yes |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 1583.2 / 1115.8 | 1.4 |
| S | 153.20 / 2.60 | 58.9 | 2161.0 / 1518.7 | 1.4 |
| D | 298.02 / 3.58 | 83.2 | 3781.5 / 2634.5 | 1.4 |

Signs matching: 7 of 12. Orderings matching: 1 of 5.

### 06 (i) NL free

Source: `results/06/nl-q-h10-kc10-all.json, steps.N.L/S/D (identical to nl-q-h10.json)`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | -90.7 | – | – | – | S > D > L | D > S > L | no |
| 1 | S | 47.8 | -123.5 | – | – | – |  |  |  |
| 1 | D | 45.41 | -214.4 | – | – | – |  |  |  |
| 2 | L | 26.2 | +878.7 | -4.70 | +788.0 | no | D > S > L | D > S > L | yes |
| 2 | S | 30.9 | +1239.1 | -16.90 | +1115.6 | no |  |  |  |
| 2 | D | 41.83 | +2241.2 | -3.58 | +2026.8 | no |  |  |  |
| 3 | L | 39.8 | +747.2 | +13.60 | -131.5 | no | L > D > S | D > S > L | no |
| 3 | S | 28.3 | +3125.2 | -2.60 | +1886.1 | no |  |  |  |
| 3 | D | 30.36 | +4485.0 | -11.47 | +2243.8 | no |  |  |  |
| 4 | L | 213.9 | +368.1 | +174.10 | -379.1 | no | L > D > S | D > S > L | no |
| 4 | S | 98.1 | +5356.0 | +69.80 | +2230.8 | yes |  |  |  |
| 4 | D | 161.73 | +6714.3 | +131.37 | +2229.3 | yes |  |  |  |
| 5 | L | 434.2 | +189.5 | +220.30 | -178.6 | no | D > L > S | D > S > L | no |
| 5 | S | 251.3 | +7447.0 | +153.20 | +2091.0 | yes |  |  |  |
| 5 | D | 459.75 | +8962.7 | +298.02 | +2248.4 | yes |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 788.0 / 131.5 | 6.0 |
| S | 153.20 / 2.60 | 58.9 | 2230.8 / 1115.6 | 2.0 |
| D | 298.02 / 3.58 | 83.2 | 2248.4 / 2026.8 | 1.1 |

Signs matching: 4 of 12. Orderings matching: 1 of 5.

### 06 (ii) flat table, RDL up

Source: `results/06/nl-q-h10-kc10-all.json, supports.N.flat-up.L/S/D`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | -0.1 | – | – | – | S > D > L | D > L > S | no |
| 1 | S | 47.8 | -0.1 | – | – | – |  |  |  |
| 1 | D | 45.41 | -0.2 | – | – | – |  |  |  |
| 2 | L | 26.2 | +164.7 | -4.70 | +164.6 | no | D > S > L | D > L > S | no |
| 2 | S | 30.9 | +155.0 | -16.90 | +154.9 | no |  |  |  |
| 2 | D | 41.83 | +381.8 | -3.58 | +381.6 | no |  |  |  |
| 3 | L | 39.8 | +744.8 | +13.60 | +580.1 | yes | L > D > S | D > L > S | no |
| 3 | S | 28.3 | +669.4 | -2.60 | +514.4 | no |  |  |  |
| 3 | D | 30.36 | +1873.4 | -11.47 | +1491.6 | no |  |  |  |
| 4 | L | 213.9 | +1269.0 | +174.10 | +524.2 | yes | L > D > S | D > L > S | no |
| 4 | S | 98.1 | +1074.3 | +69.80 | +405.0 | yes |  |  |  |
| 4 | D | 161.73 | +3095.5 | +131.37 | +1222.2 | yes |  |  |  |
| 5 | L | 434.2 | +1847.3 | +220.30 | +578.3 | yes | D > L > S | D > L > S | yes |
| 5 | S | 251.3 | +1271.2 | +153.20 | +196.9 | yes |  |  |  |
| 5 | D | 459.75 | +4139.8 | +298.02 | +1044.3 | yes |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 580.1 / 164.6 | 3.5 |
| S | 153.20 / 2.60 | 58.9 | 514.4 / 154.9 | 3.3 |
| D | 298.02 / 3.58 | 83.2 | 1491.6 / 381.6 | 3.9 |

Signs matching: 7 of 12. Orderings matching: 1 of 5.

### 06 (ii) flat table, RDL down

Source: `results/06/nl-q-h10-kc10-all.json, supports.N.flat-down.L/S/D`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | -1.1 | – | – | – | S > D > L | D > S > L | no |
| 1 | S | 47.8 | -1.1 | – | – | – |  |  |  |
| 1 | D | 45.41 | -2.2 | – | – | – |  |  |  |
| 2 | L | 26.2 | +1.1 | -4.70 | +0.0 | no | D > S > L | D > L > S | no |
| 2 | S | 30.9 | +1.0 | -16.90 | -0.0 | yes |  |  |  |
| 2 | D | 41.83 | +4.5 | -3.58 | +2.3 | no |  |  |  |
| 3 | L | 39.8 | +300.2 | +13.60 | +299.1 | yes | L > D > S | D > L > S | no |
| 3 | S | 28.3 | +299.6 | -2.60 | +298.6 | no |  |  |  |
| 3 | D | 30.36 | +310.3 | -11.47 | +305.7 | no |  |  |  |
| 4 | L | 213.9 | +1253.5 | +174.10 | +953.3 | yes | L > D > S | D > L > S (near-tie <2 %) | no |
| 4 | S | 98.1 | +1251.7 | +69.80 | +952.1 | yes |  |  |  |
| 4 | D | 161.73 | +1268.8 | +131.37 | +958.6 | yes |  |  |  |
| 5 | L | 434.2 | +2027.3 | +220.30 | +773.8 | yes | D > L > S | D > L > S (near-tie <2 %) | yes |
| 5 | S | 251.3 | +2024.8 | +153.20 | +773.1 | yes |  |  |  |
| 5 | D | 459.75 | +2048.4 | +298.02 | +779.6 | yes |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 953.3 / 0.0 | 27260.5 |
| S | 153.20 / 2.60 | 58.9 | 952.1 / 0.0 | 25065.3 |
| D | 298.02 / 3.58 | 83.2 | 958.6 / 2.3 | 414.1 |

Signs matching: 8 of 12. Orderings matching: 1 of 5.

### 06 (ii) corner pins, RDL up

Source: `results/06/nl-q-h10-kc10-all.json, supports.N.pins-up.L/S/D`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | -99.7 | – | – | – | S > D > L | D > S > L | no |
| 1 | S | 47.8 | +6492.7 | – | – | – |  |  |  |
| 1 | D | 45.41 | +11768.2 | – | – | – |  |  |  |
| 2 | L | 26.2 | -206.5 | -4.70 | +106.8 | no | D > S > L | D > S > L | yes |
| 2 | S | 30.9 | +8266.6 | -16.90 | +1773.9 | no |  |  |  |
| 2 | D | 41.83 | +14073.5 | -3.58 | +2305.3 | no |  |  |  |
| 3 | L | 39.8 | -298.1 | +13.60 | +91.6 | yes | L > D > S | D > S > L | no |
| 3 | S | 28.3 | +10427.6 | -2.60 | +2161.1 | no |  |  |  |
| 3 | D | 30.36 | +16893.6 | -11.47 | +2820.1 | no |  |  |  |
| 4 | L | 213.9 | -355.8 | +174.10 | +57.6 | yes | L > D > S | D > S > L | no |
| 4 | S | 98.1 | +12146.6 | +69.80 | +1719.0 | yes |  |  |  |
| 4 | D | 161.73 | +19094.4 | +131.37 | +2200.7 | yes |  |  |  |
| 5 | L | 434.2 | -397.5 | +220.30 | +41.7 | yes | D > L > S | D > S > L | no |
| 5 | S | 251.3 | +13936.8 | +153.20 | +1790.1 | yes |  |  |  |
| 5 | D | 459.75 | +21356.4 | +298.02 | +2262.1 | yes |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 106.8 / 41.7 | 2.6 |
| S | 153.20 / 2.60 | 58.9 | 2161.1 / 1719.0 | 1.3 |
| D | 298.02 / 3.58 | 83.2 | 2820.1 / 2200.7 | 1.3 |

Signs matching: 7 of 12. Orderings matching: 1 of 5.

### 06 (ii) corner pins, RDL down

Source: `results/06/nl-q-h10-kc10-all.json, supports.N.pins-down.L/S/D`.

| Step | Pos | Measured (µm) | Model signed (µm) | Δ meas (µm) | Δ model, magnitude (µm) | Sign match | Order meas | Order model | Order match |
|---|---|---|---|---|---|---|---|---|---|
| 1 | L | 30.9 | +115.2 | – | – | – | S > D > L | D > S > L | no |
| 1 | S | 47.8 | -6736.7 | – | – | – |  |  |  |
| 1 | D | 45.41 | -12086.5 | – | – | – |  |  |  |
| 2 | L | 26.2 | +8.8 | -4.70 | -106.4 | yes | D > S > L | D > S > L | yes |
| 2 | S | 30.9 | -5048.6 | -16.90 | -1688.1 | yes |  |  |  |
| 2 | D | 41.83 | -9858.4 | -3.58 | -2228.1 | yes |  |  |  |
| 3 | L | 39.8 | -27.3 | +13.60 | +18.5 | yes | L > D > S | D > S > L | no |
| 3 | S | 28.3 | -3110.6 | -2.60 | -1938.0 | yes |  |  |  |
| 3 | D | 30.36 | -7037.1 | -11.47 | -2821.3 | yes |  |  |  |
| 4 | L | 213.9 | +352.7 | +174.10 | +325.4 | yes | L > D > S | D > S > L | no |
| 4 | S | 98.1 | -1472.0 | +69.80 | -1638.6 | no |  |  |  |
| 4 | D | 161.73 | -4338.7 | +131.37 | -2698.4 | no |  |  |  |
| 5 | L | 434.2 | +2746.6 | +220.30 | +2393.9 | yes | D > L > S | L > S > D | no |
| 5 | S | 251.3 | +1524.9 | +153.20 | +52.9 | yes |  |  |  |
| 5 | D | 459.75 | +408.2 | +298.02 | -3930.6 | no |  |  |  |

Largest/smallest absolute change between steps (4 changes per position, magnitudes):

| Pos | Measured: max / min (µm) | ratio | Model: max / min (µm) | ratio |
|---|---|---|---|---|
| L | 220.30 / 4.70 | 46.9 | 2393.9 / 18.5 | 129.5 |
| S | 153.20 / 2.60 | 58.9 | 1938.0 / 52.9 | 36.6 |
| D | 298.02 / 3.58 | 83.2 | 3930.6 / 2228.1 | 1.8 |

Signs matching: 9 of 12. Orderings matching: 1 of 5.

## Limits

- **Post-hoc, not independent.** The checks were chosen after the values were seen (04 and 06 comparisons were
  already reported). The six cases share one layer stack and one process path, so their counts are not six
  independent trials. The chance rates apply to a single check read against an unrelated model, not to a
  best-of-six.
- **Repeatability: not stated.** Neither the paper nor 04/06 gives it (sample count and scatter are unknown,
  `results/04-hu2026-foplp.md` line 549). Measured changes at steps 1-3 are 2.6 to 16.9 µm, which may be inside
  it; the smallest measured change is 2.6 µm (S, step 2-3). Every ratio (c) uses these as the smallest change
  and is therefore ill-conditioned, measured ratios included. The model ratios of flat-down (27,260 and
  25,065) have a smallest change of 0.0 µm (L, S) and 2.3 µm (D) and carry no information. Getting the
  repeatability would need the paper's authors or a repeat-measurement set.
- **Unsigned measurements.** The measured warpage direction is not stated, so signs of the changes are on
  magnitude; a model whose signed value changes sign (all do between step 1 and 2) can still count as matching
  a growing magnitude. Whether a measured dish turned into a different shape cannot be checked.
- **Supports are assumed** (all four; `results/06-protocol.md`). No support case is known to be the measured
  one. Magnitudes are not part of this note; 06 reports every case at 10 to 560 times the measured 30 µm at step 3
  (`results/06-hu-nonlinear.md` line 41; not re-derived here), so nothing here says the model is validated against the measurement.
- **Mesh and step 1.** Values used are those of the reporting meshes (04: h = 12.5 mm; 06: h = 10 mm). 06
  reports mesh changes of 0.10 % at step 5 for its cases; the step 1-3 values of the flat cases are small
  (under 5 µm for flat-down at steps 1-2) and their relative mesh sensitivity was not examined.
- **Ordering of three items** carries little information per check (1/6 chance, 5 checks per case), so a
  count of 6 of 30 is a description of a poor agreement of L, S, D proportions and is not a statistical test.
