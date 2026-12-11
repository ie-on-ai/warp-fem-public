# Campaign 12: campaign 11's robustness rule under joint variation of the assumed inputs

Post-hoc, not blind to 11's outcomes. Nothing here changes 11's hashed verdict of record (prediction "not decidable under the protocol", screening "fit").
Protocol `results/12-protocol.md`, hashed 2026-11-29 02:44:51Z (`results/12/protocol.sha256`) before any run that reads an outcome channel. Data: IEA EBC Annex 71 (CC BY-SA 4.0);
per-day and per-interval series only in `results/12/private/`.

## 1. Design and ranges
Level 3, comparison period (2019-01-04 to 01-18), uncalibrated, N = 64, dt = 2.5 min, 11's ranges. 129 settings: primary `P`; design A, all 64 corners of Rp (0.115, 0.245), Rtop (0.085, 0.12),
L (95, 103 m), flow scale (0.95, 1.05), lam_scr (1.2, 1.6), dT_room (-0.22, +0.21 K); design B, 64-point scrambled Sobol (seed 1212) over all 12 assumed inputs of 11 (delay on in 32 of 64).
Items and rules are 11's (`floor_compare`, imported, not edited); S2c/S2d use the protocol's down-step window (23:00, 02:00]. Each item is recomputed from the model series and the outcome channels.

## 2. Verification
- Reproduction check (model only, before the hash): primary, Rp-hi, fscale-lo reproduce 11's stored series bit-identically (max |diff| 0 in Tret and Q, equal NaN pattern).
- Assertions in the evaluation (all passed): for the primary and the 20 one-at-a-time settings the recomputed P1 total ratio, P2 median and p90, S1 Spearman and up-step ratio equal 11's stored values to 1e-9; the
  recomputed S2c sign, S2d ratio and model/measured down-step power equal `results/11/s2-window-check.json` (protocol window) to 1e-9. Every run printed and asserted its P (inside 11's ranges, others at the default).
- Mesh as 11 (level 3); no new mesh study; no time-step change.

## 3. Per-item counts, both directions (holds / fails)
| Item | All 129 | Design A (64) | Design B (64) | Survives joint variation | 11 one-at-a-time (21) |
|---|---|---|---|---|---|
| P1 heat | 127 / 2 | 62 / 2 | 64 / 0 | **no** | 21 / 0 |
| P2 return temperature | 96 / 33 | 40 / 24 | 55 / 9 | no | 17 / 4 |
| S1 order | 129 / 0 | 64 / 0 | 64 / 0 | yes | 21 / 0 |
| S2a up sign | 129 / 0 | 64 / 0 | 64 / 0 | yes | 21 / 0 |
| S2b up ratio | 129 / 0 | 64 / 0 | 64 / 0 | yes | 21 / 0 |
| S2c down sign | 129 / 0 | 64 / 0 | 64 / 0 | yes | 21 / 0 |
| S2d down ratio | 129 / 0 | 64 / 0 | 64 / 0 | yes | 21 / 0 |
| P3 flux (secondary) | 1 / 128 | 0 / 64 | 1 / 63 | no (not overturned in general) | 0 / 21 |

The primary `P` holds P1, P2, S1, S2 and fails P3; it is in the 129 and in neither design column. The one-at-a-time column is the same code on 11's 21 stored series (20 settings + primary).
Fraction: P1 98.4 %, P2 74.4 % (A 62.5 %, B 85.9 %).

**Reading.** S1 and the four S2 items survive joint variation: they hold at all 129 settings. P1, which 11 called "agrees", does not survive: it fails at 2 of the 128 joint settings, both design-A corners.
P2 fails at 33 settings. P3 ("disagrees" in 11) is overturned at exactly one setting, narrowly (below).

## 4. Margins (positive = holds), distribution over the 129 settings against 11's one-at-a-time range
| Margin | min (worst setting) | 10th pct | median | 90th pct | max | primary | 11 one-at-a-time min to max |
|---|---|---|---|---|---|---|---|
| P1 total (min of ratio-0.85, 1.15-ratio) | -0.036 (A028) | 0.054 | 0.109 | 0.144 | 0.150 | 0.147 | 0.087 to 0.150 |
| P1 day fraction - 0.85 | -0.064 (A028) | 0.007 | 0.007 | 0.150 | 0.150 | 0.007 | 0.007 to 0.150 |
| P2 1.0 - p90 (K) | -0.742 (A043) | -0.221 | 0.185 | 0.370 | 0.396 | 0.130 | -0.206 to 0.320 |
| P2 0.5 - abs(median) (K) | -0.420 (A043) | 0.003 | 0.286 | 0.454 | 0.493 | 0.285 | 0.022 to 0.490 |
| S1 Spearman - 0.80 | 0.130 (B044) | 0.147 | 0.169 | 0.179 | 0.191 | 0.165 | 0.147 to 0.182 |
| S2b up ratio | 0.035 (A035) | 0.103 | 0.168 | 0.240 | 0.336 | 0.178 | 0.121 to 0.217 |
| S2d down ratio | 0.015 (A035) | 0.089 | 0.162 | 0.223 | 0.320 | 0.156 | 0.094 to 0.199 |

Worst settings (design A index bit: lo/hi end):
- **P1**: A028 (Rp lo, Rtop lo, L hi, fscale hi, lam_scr hi, room lo): total ratio 1.186, days within 11 of 14; A035 (Rp hi, Rtop hi, L lo, fscale lo, lam_scr lo, room hi): total ratio 0.840, 14 of 14.
  Both are corners where all six inputs push heat the same way (up, down). The day fraction sits at 12 of 14 (margin 0.007) at the primary and in most settings.
- **P2**: A043 (Rp hi, Rtop hi, L lo, fscale hi, lam_scr lo, room hi): p90 1.742 K, abs median 0.920 K (n 1554). Of the 33 failures, 21 fail only on the p90, 12 on both, none only on the median.
  In design A the fails sit at Rp hi (19 of 24), fscale hi (18), Rtop hi (16), room hi (14), L lo (15), lam_scr lo (15).
- **S2**: smallest margins are at A035 (up ratio 0.735, down 0.715: still inside 0.70 to 1.40, by 0.035 and 0.015). Signs are right everywhere.

## 5. Main effects and interactions, design A (64 corners; effect on the margin, high minus low; descriptive, no replicate)
| Margin | Rp | Rtop | L | fscale | lam_scr | room |
|---|---|---|---|---|---|---|
| P1 total | -0.001 | +0.002 | +0.003 | -0.004 | 0.000 | -0.001 |
| P1 day fraction | +0.083 | +0.020 | -0.033 | -0.033 | -0.033 | +0.038 |
| P2 1.0 - p90 | -0.322 | -0.147 | +0.159 | -0.196 | +0.146 | -0.101 |
| P2 0.5 - abs(median) | -0.186 | -0.123 | +0.103 | -0.131 | +0.093 | -0.090 |
| S1 Spearman | -0.006 | -0.010 | 0.000 | 0.000 | +0.001 | -0.003 |
| S2b up ratio | -0.078 | -0.056 | +0.039 | +0.039 | +0.041 | -0.046 |
| S2d down ratio | -0.086 | -0.058 | +0.043 | +0.032 | +0.046 | -0.038 |

The P1 total margin has near-zero main effects because it is a minimum of two sides (the sign flips between the corners); the corner failures come from the sum of effects. Largest two-way interactions (all 15 in `results/12/summary.json`):
P1 total: Rp x Rtop -0.042, Rp x room -0.026; P2 p90: Rp x fscale -0.087, Rp x L +0.071, Rp x lam_scr +0.069, Rtop x fscale -0.069; P2 median: Rp x Rtop -0.106, Rp x fscale -0.103, Rp x L +0.081.
Rp is the dominant factor in every P2 and S2 margin, and its interactions with the others are the largest. S1 does not move (interactions at most 0.003).

## 6. P3 (secondary), both directions
P3 holds at one setting, **B062** (zc 11.1 mm, Rp 0.143, Rtop 0.1186, Rbot 0.156, L 96.9 m, th_lev 10.9 mm, lam_scr 1.25, dT_cell -0.363 K, dT_room 0.0006 K): mean difference -0.3957 W/m2 (limit 0.40, margin 0.004),
12 of 14 days within 0.60 (0.857, limit 0.85, margin 0.007), Spearman 0.95 (margin 0.25); model mean 1.19, measured 1.59 W/m2. Everywhere else it fails; the mean difference is negative at all 129 settings (-0.84 to -0.40 W/m2),
i.e. the downward flux is under-predicted everywhere and joint variation (mostly the cellar offset and Rbot) only just reaches the tolerance once. So joint variation overturns "disagrees" in the formal sense at 1 of 129, with margins of 0.004 and 0.007; it does not change the picture of a flux that is too low.

## 7. Comparison with 11's one-at-a-time ranges
P1: one-at-a-time margins 0.087 to 0.150 (always holds) against -0.036 to 0.150 jointly; P2: 17 of 21 hold one-at-a-time, 96 of 129 jointly, p90 margin range widens from -0.21..+0.32 to -0.74..+0.40 K;
S2 margins narrow from 0.094 (down) to 0.015, still positive; S1 margin range 0.147 to 0.182 against 0.130 to 0.191. Interaction matters most where several inputs move heat the same way.

## 8. Run, memory, timings, what failed
- 129 model runs (P, A, B): 129 ok, 0 failed, no guard kill (log `results/12/queue.log`, per-run logs and `/usr/bin/time -l` in `results/12/runs/logs/`). Peak 0.21 GB per run (estimate 0.3 GB), 3 workers x 4 threads,
  free memory 80 % at starts; mean wall 69 s per run, max 80 s (3 in parallel; 71 to 82 s alone).
- The queue paused at 12:32 KST (after B060) when my session hit the usage limit and resumed at 16:33; B061 to B063 were added then, with the same scripts. The protocol is unchanged, so this is not an amendment.
- Erratum (noticed after the hash, 2026-11-30): `results/12-protocol.md` line 15 says "two test runs" but lists three (P, A000, A063); it should read "three test runs", as line 61 has it. The hashed file is left unchanged; no rule or verdict depends on the count.
- Evaluation and analysis: `joint12_eval.py eval` and `analyze` once each, after all 129 runs. The both-directions table, the P3 setting and the effect tables were read from `results/12/summary.json` and the per-setting eval files (reporting only, no rule involved).

## 9. Limits
Post-hoc and not blind. One house, one 14-day period, 2-D section; 11's ranges are themselves assumptions, corners overstate joint extremes, Sobol points are uniform in a box (not a probability); effects are one realisation, no replicate. Margins show distance to the limits of 11's rules, not model correctness.
The measured zero-flow readings (11's off-reading note) stay in; they affect P1 and S2 margins by about 8 % of the measured heat and are the same in all settings.

## Files
`results/12-protocol.md`, `results/12/protocol.sha256`, `results/12/queue.log`, `results/12/repro.log`, `results/12/summary.json`, `results/12/runs/` (`pred-<id>.json`, `eval-<id>.json` aggregates, logs), `results/12/ids.txt`,
`scripts/joint12_design.py`, `joint12_run.py`, `joint12_eval.py`, `joint12_one.sh`, `joint12_queue.sh`, `joint12_runlog.sh`. Git-ignored: `results/12/private/` (series).

## References (added 2026-12-02)

[1] M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools -
Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020. [Online]. Available:
https://doi.org/10.24406/fordatis/76.2 (the data set named at the top of this report; DOI as in `results/12-protocol.md`).

[2] A. Saltelli, K. Aleksankina, W. Becker, P. Fennell, F. Ferretti, N. Holst, S. Li, and Q. Wu, "Why so many published
sensitivity analyses are false: A systematic review of sensitivity analysis practices," Environ. Model. Softw., vol. 114,
pp. 29-39, 2019, doi:10.1016/j.envsoft.2019.01.012 (preprint arXiv:1711.11359, as cited in `results/12-protocol.md` sec. 0).
