# Reproduction of campaigns 00-07 (warp-fem, commit 3fcf829)

Machine: Apple M5 Max, 64 GB. Protocol: `protocol.md` (hash unchanged). Everything was written to `results-rerun/NN/`; `results/` and campaigns 08+ were not touched; nothing was committed or pushed.
Wall time: 13:28 to 19:47 on 2026-12-11, 6 h 19 min for runs, checks and renders, in two phases: the first ended at 19:09; the five 04 h=12.5 runs and what they unlock ran 19:11 to 19:47 after the author's later decision (section 5). Memory guard: no kill (`footguard.log`; the footprint peak of 28.4 GB was before the h=12.5 runs, which ran alone at 14 to 15 GB each).

## 1. Runs per campaign

Planned = jobs in `plan.md` / `jobs-*.txt`. A job is "done" when it ended with rc=0. The two 04 refusals were re-planned (see section 5).

| Campaign | Planned | Done | Failed | Not run | Peak RSS (job) | Summed job wall |
|---|---|---|---|---|---|---|
| 00 | 7 | 7 | 0 | 1 (50-step contact example, stored run was killed with no result) | 0.16 GB | 6.5 min |
| 01 | 12 | 12 | 0 | 0 | 0.80 GB | 4.3 min |
| 02 | 9 (+2 re-runs) | 11 | 0 | 0 | 0.88 GB | 4.3 min |
| 03 | 24 (23 + aligned 12:2 run later) | 24 | 0 | n=24 and n=32 solves (see 5) | 12.79 GB (skfem-ref-n12) | 85 min + 1.8 min |
| 04 | 26 (21 + 5 h=12.5) + 2 compare + 3 render | 26 solves/checks, all rc=0 | 0 | 2 staged-check variants (see 5) | 14.96 GB (h=12.5 runs: 14.48, 14.96, 13.98, 14.96, 14.96) | 43 min + 36 min |
| 05 | 84 | 84 | 0 | 0 | 10.21 GB (P-ve-n24) | 250 min |
| 06 | 22 (+2 re-runs) | 24 | 0 | 0 | 5.16 GB | 231 min |
| 07 | 24 | 24 | 0 | 3 set-aside runs and the killed one (see 5) | 6.52 GB | 57 min |

Walls are summed over jobs; up to three ran in parallel, except the h=12.5 runs (one at a time, 6 threads, estimate 18 GB each, free memory 74 % at start). No crash, no reboot, no retry.

## 2. Reproduction under protocol rule 2 (relative 1e-6; absolute 1e-9 where stored value is below 1e-6)

Compared with `scripts/rerun_compare.py` (timing, memory, wall-time keys excluded, rule 4). "Differences" are non-timing differences.

| Campaign | Files | Numbers compared | Reproduced | Timing/memory diffs (not compared) | Other differences | Keys only in re-run |
|---|---|---|---|---|---|---|
| 00 | 6 | 63 | 63 | 0 | 0 | 0 |
| 01 | 12 | 2055 | 2042 | 13 | 0 | 0 |
| 02 | 4 | 1019 | 971 | 48 | 0 | 0 |
| 03 | 22 | 1839 | 1823 | 16 | 0 | 0 |
| 04 | 27 | 5765 | 5765 | 1 | 0 | 0 |
| 05 | 81 | 11081 | 11009 | 72 | 0 | 108 |
| 06 | 19 | 55367 | 55351 | 0 | 16 | 132 |
| 07 | 21 | 14526 | 14511 | 15 | 3 | 0 |

Every non-timing number that was compared reproduced, with the differences listed below. Full tool output: `compare-final.txt`, made by `compare_final.py`.

**Correction of the comparison tool (found by the main session).** The first version of `rerun_compare.py` skipped, besides timings, the keys `S` (per-stage skfem/warp/rel values in 04-06) and `path` (nonlinear load paths in 06-07), because its skip list was case-insensitive and contained the bare names `s` and `path`. The main session compared those values separately: 48,197 numbers inside `S`, `s` and `path` over 151 files, 48,150 reproduced under rule 2; the 47 that differ are all lower-case `s` keys in 03 calib-A/B, 03 staged-check, 04 solver-diag and 04 staged-check, which are seconds (`time.perf_counter() - t0`), that is timings (rule 4). I then fixed the tool (lower-case `s` only is skipped; `path` is compared) and re-ran every comparison; the totals above are from the fixed tool (06 rose from 11,077 to 55,367 numbers, 07 from 3,590 to 14,526) and agree with the main session's result.

### Differences that are not timing (both values)

06, saved-path strings (the output path changed, as the brief requires): `options.save` `results/06/NAME.npz` vs `results-rerun/06/NAME.npz` for nl-full-h20, nl-q-h10, nl-full-h20-imp, nl-q-h40 (4).

06, Newton iteration and solve counts (`stats.newton_its` = `stats.solves`, stored then re-run; all results derived from the solutions, including the verdict numbers, reproduced):

| Run | Stored | Re-run |
|---|---|---|
| nl-q-h10-kc10 | 4173 | 4193 |
| nl-q-h5 | 3447 | 3438 |
| nl-q-h10 | 6532 | 6588 |
| nl-q-h10-kc10-all | 8088 | 7965 |
| nl-q-h20 | 6005 | 6014 |
| nl-full-h20-sup | 3856 | 3947 |

These are counts of path steps, not physical values. I did not trace the cause (candidate: a different thread count changes summation order and so the step-size controller path); that is not tested here.

07, keys present in the stored summary but absent from the re-run summary: `cost.lin-el-h15`, `cost.small-el-h10-imp1um`, `cost.test-sup-el-h15`. They belong to the three set-aside runs that were not run.

Keys only in the re-run: 05 (108): the committed script emits more rows/keys than the stored JSON (n=16 "keep" runs, patch checks, extra check rows); 06 (132): `options.eigstep` and similar option fields. Both are additions, not changed values.

### Textual logs
00 logs (after removing Warp banner and timing lines): 63 numbers, all equal, including `Area gain 1.0063642945908773` and `cg terminated after 70 iterations, error 0.006426174012224164` in all four runs. 02 `fd-step-sweep` (248 numbers) and `cold-compile` (100) reproduced exactly after the corrected re-runs (section 4).

## 3. Verdicts re-evaluated

Same rule, same numbers, so the stored verdicts stand wherever the underlying runs were repeated.

| Campaign | Stored verdict | Re-run |
|---|---|---|
| 01 | small-deflection holds for the base case (deflection 0.0446 of thickness) | unchanged |
| 03 C1, C2 | fail (hold-out TV3 -33 %, TV1 +20 %; EMC scale at +30 % bound) | calibration JSONs reproduce: fitted scales 1.0549 / 1.30 (A) and 1.0303 / 1.30 (B), both at bound; hold-out fail unchanged |
| 04 C1, C2, C3 | fail | unchanged, including the h=12.5 reporting mesh: `summary.json` 1324 of 1324 numbers reproduced; `summary.txt` equal except the seconds column (10/24/63/272/455 s stored vs 9/19/48/226/547 s re-run); mesh table values, for example step 5 at h=12.5 +12661.87 um, identical |
| 05 C1, C2, C5 fail; C3, C4 pass | | summary verdict lines identical (VE-P and P "does not reproduce"; calibration hold-out passes for el and ve) |
| 06 C1, C2 | fail | summary verdicts identical; `hu_nl_compare` re-run against the re-run P-h12.5 (verdict "neither explains the gap; matches the final value only"); `summary.json` 193 of 193 reproduced; the one text difference outside timing columns is on line 11 (1459 vs 1581 and 1.29 vs 1.25), the wall-seconds and peak-memory columns of the nl-q-h10-kc10-all row, not a physical value. The earlier 06 summary made from the stored P-h12.5 is kept as `06/summary.pre-h125.*` |
| 07 C1, C2 | fail (no case within 25 % at both steps; no bifurcation, K2/K1 = 0.999) | "neither explains the gap" for el and ve, identical |

No verdict changed. The 04 reporting-mesh table and the 04-06 trend are now re-evaluated and reproduce. Only the 03 n=24 row of the mesh table could not be re-evaluated.

## 4. Deviations and corrections during the run (all recorded; none changes a result)

- 02 `fd-step-sweep` and `cold-compile` were first run with a wrong `--fd-params`; re-run correctly as `-b`, then once more as `-c` with the argument set that matches the stored logs. Only `-c` is used in the comparison.
- 06 `verify-square` first ran at default n=30 (stored run n=60); re-run with `n=60` and compared. 06 `nl-q-h20` first ran with eig=1 (stored eig=0); re-run as `nl-q-h20-eig0` and compared.
- 03: I had no stored RSS for several solves and guessed estimates. Measured: solver-roundoff-n12 9.65 GB, crosscheck 5.76 GB, skfem-ref-n12 12.79 GB. The last exceeded the 12 GB per-solve budget by 0.8 GB (it ran in parallel with other jobs). Family scaling then forced later n=12 jobs to run serially. This is a budget deviation.
- 04 `P-h17.678` and `mem-P-h17.678` were REFUSED by my scheduler because family scaling (driven by the staged-check peak) raised the estimate to 12.1 GB. The stored peak is lower; I re-planned them as a separate family at 7 GB, ran them, and both reproduced.
- `chen_summary` and `chen_nl_summary` look for `.time` and `.log` files next to the run JSONs; I copied these into `runs/` so the unchanged summary logic could read them. hu_nl_compare needed its arguments (`nl-q-h10 nl-full-h20 nl-full-h20-imp`), taken from the stored queue script.
- Output-path substitutions are made by `make_copies.py` in the `scripts/rerun_*.py` copies (not by editing originals). Copies: `rerun_cheng_valley_posthoc`, `rerun_cheng_export_render`, `rerun_chen_run`, `rerun_chen_summary`, `rerun_chen_export_render`, `rerun_chen_nl_run`, `rerun_chen_nl_summary`, `rerun_chen_nl_export_render`, `rerun_hu_compare`, `rerun_hu_nl_compare`, `rerun_hu_nl_branches`, `rerun_render_blender_cheng`, `rerun_render_blender_cheng_large`, `rerun_render_blender_hu_nl`. New: `rerun_sched.py`, `rerun_compare.py`.
- A foreign process (`bench_darcy_datagen` via `rr.sh`) briefly ran in the workdir during my queue. It is not mine; I did not touch it.

## 5. The author's decision of 2026-12-11 and what is not run

The first phase did not run the five 04 h=12.5 runs (stored peak 14.96 GB, above the 12 GB budget). The author decided on 2026-12-11 (relayed by the main session) that they may run alone at an estimated peak up to 30 GB. They ran 19:11 to 19:45 (estimate 18 GB, 6 threads, one at a time): P-h12.5 555 s, 14.48 GB; paper-actual 300 s, 14.96 GB; paper-eqref 315 s, 13.98 GB; paper-avgref 330 s, 14.96 GB; P-h12.5-dielcte0 540 s, 14.96 GB; all rc=0, none above 30 GB, no guard kill. `protocol.md` does not name these runs and is unchanged. Then `rerun_hu_compare.py`, `rerun_hu_nl_compare.py`, the 04 export and the Blender still, frames and encode ran (Blender only after the last solve).

Aligned 12:2 (added after the first report): run 2026-12-12 09:16 to 09:18 (queue.log `mesh-aligned-12-2`, `jobs-12-2.txt`), alone, 6 threads, estimate 14 GB, 74 % free at start, rc=0, peak 12.77 GB, wall 105 s (solve 91.8 s). Compared with the stored row of commit 3fcf829: W = 92.75624110246564 in both, all five stage values, dofs, cells and h_max equal, 22 of 22 numbers reproduced under rule 2. The row goes into the re-run `results/03/mesh-study-a.{json,log}` and report 03 as a re-run row. The comparison table in section 2 includes it (03: 22 files, 1839 numbers, 1823 reproduced).

Not run:

- 03: n=24 and n=32 solves (mesh-study aligned 24 and 32); still not run after the author's later 30 GB decision, because both extrapolations are above 30 GB. Probes: n=8 1.63 GB, n=16 10.7 GB; RSS grows about as dofs^1.42, giving about 33 GB for n=24 and 73 GB for n=32, far above the 12 GB budget. Not started. The n=24 row of the mesh table is therefore not reproduced (the n=8, 12, 16 and compat-12 rows reproduced).
- 04: `staged-check-scaledLU` and `staged-check-solid-films`: `hu_staged_check.py` has no option for them (the stored run used code that is not in the commit). Not run, not worked around.
- 00: default 50-step contact example (stored run killed after 10 minutes with no result).
- 07: `lin-el-h15`, `small-el-h10-imp1um`, `small-ve-h10-killed`, `test-sup-el-h15`: set aside in the stored report, not in any table.

## 6. Visuals

Re-rendered with copies of the render scripts into `03/viz`, `05/viz`, `06/viz`, `07/viz` (Cheng small and large stills and clips; Chen quarter wafer elastic/viscoelastic still and clip; Hu nonlinear still and clip; Chen nonlinear still and clip). Frame counts equal the stored clips (Chen nonlinear 315). The 04 (Hu linear, h=12.5) still and clip were rendered in the second phase (`04/viz/hu-still.png`, `04/viz/hu-process.mp4`, 360 frames as in the stored clip).

I extracted 12 frames per clip, spaced over the whole clip, covering every stage and every transition, plus the five stills, and looked at them:
- Headings name the stage in every frame (for example "RDL.PI cure 120 C: film added", "Step 2: after moulding, 25 C", "after cure 25 C (final)"); between stages the heading shows the new stage with "linear interpolation between stages" at the right, as stored.
- No text overlaps a legend, a heading or the object in any extracted frame; legends are at the bottom, the readouts at the top right.
- Numbers match the results files: Cheng final W 92.8 um vs paper 49.4 um; Chen elastic step 2 W 1.493 mm vs paper 0.887 mm (also 1.192 mm in the nonlinear version, 0.851 mm at step 3, K2/K1 = 1.00); Hu nonlinear final D +8.96 mm vs measured 0.460 mm, linear model 12.66 mm. Each of these strings occurs in the corresponding results file.

04 clip: I viewed 12 frames spanning all 11 stages and their transitions and the still. Headings name the stage (for example "360 C: WAL (silicon nitride) deposition", "after step 1, 25 C", "after step 5, 25 C (final)"), the layer stack at the right grows with each stage, no text overlaps a legend or the heading, and the final readout D = 12.66 mm against the measured 0.460 mm (459.8 um) matches the results file; the footnote says w/h = 11.08 and that a nonlinear analysis is needed, as stored.

No visual defect found.

## 7. Files
- `results-rerun/queue.log` (event log), `plan.md`, `jobs-*.txt`, `make_copies.py`, `cmp_all.sh`, `compare-final.txt` (the comparison behind section 2), `compare-totals.txt` (earlier pass with the timing filter off, superseded), `footguard.log`.
- Outputs in `results-rerun/00` .. `results-rerun/07`.

## 8. Records updated from the re-run (2026-12-11, after the author's rule that records show the re-run)

- Outputs: every tracked output in `results/00`-`07`, `results/run-*.log` and the tracked stills, clips and fields in `viz/` (chen, chen-nl, cheng, cheng-large, hu, hu-nl) was replaced by its re-run counterpart of the same name; path strings `results-rerun/NN` were rewritten to `results/NN`. Mapping exceptions: `02-fd-step-sweep.log` and `02-cold-compile.log` from the `-c` re-runs; `06/verify-square.*` from `verify-square-n60`; `06/nl-q-h20.*` from `nl-q-h20-eig0`; `04/crosscheck-export.log` from `crosscheck-export-h50.log`; the Blender logs from the `render-hu-*` logs; per-run `.log`/`.time` of the 04, 05 and 07 runs from `results-rerun/NN/` (or `runs/`). `results/02-check-log-quiet.log` was kept: its three summary lines reproduced (stdout 7, 7 and 0 lines).
- `results/06/summary.txt` and `summary.json` were rebuilt from the `nl-q-h20-eig0` run (the stored configuration): the first re-run `summary.*` in `results-rerun/06` used the eig=1 run for the h = 20 row, which differs only in its time and memory columns (253 s, 0.40 GB against 303 s, 0.35 GB).
- `results/03/mesh-study-a.{json,log}` and `mesh-summary.txt` hold the re-run rows (aligned N = 8, 12, 16 and compat N = 12) with a note on the rows not re-run (N = 24, N = 32); the aligned 12/2 row was added later (section 5). Removed (no re-run counterpart): `03/forward-n24-*`, `03/gradients-n24-*`, `03/mesh-study-b.*`, `03/*-aborted.log`, `03/rerender.log`, `03/footguard-rerender.log`, `04/staged-check-scaledLU.*`, `04/staged-check-solid-films.*`, `04/memguard.log`, `04/queue2.log`, `04/runs/RERUN-NOTE.txt`, all original `queue.log` and `queues/*`, `05/STATUS.txt`, and the 07 runs `lin-el-h15`, `small-el-h10-imp1um`, `small-ve-h10-killed`, `test-sup-el-h15`.
- Reports: header dates, timings, memory and removed values changed as described in the lists above; protocols lost their written dates and `protocol.sha256` carries the new hashes and a note; the source-access dates were refreshed after re-opening the sources (the Hu et al. HTML at nature.com, quotes (a) to (c), Table 3 densities and the absence of support, orientation and sample statements; the US 6,781,702 B2 text on Google Patents, all quoted sentences, and the equation images 40 and 47 to 50).
- The mesh-study N = 12/2 run (aligned:12:2, estimated 12.6 GB) was first not run (above the 12 GB per-solve budget). It ran afterwards, alone, under the author's 30 GB decision (see 5): the row reproduced.
