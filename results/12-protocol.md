# 12 protocol: campaign 11's robustness rule under joint variation of the assumed inputs

Protocol of campaign 12, 2026-11-29 KST. Its SHA-256 is the first line of `results/12/protocol.sha256` (then the hashes of the sec. 9 scripts; the UTC time is the last line). It is not changed after the first run that reads an outcome channel; a later change is an amendment. Data: IEA EBC Annex 71 Twin House O5, Kersken and Strachan 2020, doi:10.24406/fordatis/76.2, CC BY-SA 4.0.
Everything per day or per interval derived from them stays in `results/12/private/` (git-ignored); tracked files hold aggregates only.
No company data. Nothing here changes campaign 11's hashed verdict of record (prediction "not decidable under the protocol", screening
"fit"); this is a **separate, post-hoc result and not blind**: the outcomes of 11, including its one-at-a-time results, are known.

## 0. Question
Do 11's "agrees" items (P1, S1, S2a to S2d) still hold when the assumed inputs vary together, and how far does P2 fail? Motivation:
one-at-a-time variation misses interactions (Saltelli et al. 2019, arXiv 1711.11359). P3 (downward flux) is reported as a secondary, as in 11.

## 1. What was known before this hash
- 11's results are known to the main session and to me through `results/11-annex71-floor.md` (sec. 6 sensitivities, sec. 11 post-hoc bullets).
  From it: P1 holds in all 21 one-at-a-time settings, S1 and S2 hold, P2 fails in four (Rtop-hi, Rp-hi, lamscr-lo, fscale-hi), P3 fails in all.
- I have opened no outcome channel in this campaign. I ran the model only: the reproduction check (sec. 6) and two test runs (P, A000, A063; heat 184.88, 191.18, 178.19 kWh, model aggregates only).
- A prior, stated so it can be judged: I expect P2 to fail in a large share of the joint settings (its headroom at the primary is 0.29 K in the median and
  about 0.13 K in the p90 at the primary), P1 and S2 to hold in nearly all, S1 in all. This is a guess, not a result.

## 2. Settings (level 3, comparison period 2019-01-04 .. 2019-01-18, uncalibrated, N = 64, dt = 2.5 min, as 11's primary)
Ranges are 11's (results/11-protocol.md sec. 5; `floor_compare.VARIANTS`); numerical settings are not varied. 129 settings:
- **P**: the primary (id `P`).
- **Design A** (ids `A000`..`A063`): all 2^6 corners of Rp (0.115, 0.245), Rtop (0.085, 0.12), L (95, 103 m, one-sided), flow scale (0.95, 1.05),
  lam_scr (1.2, 1.6), dT_room (-0.22, +0.21 K). Index bit k (k = 0..5, in that order Rp, Rtop, L, fscale, lamscr, room) = 1 means the high end. The other inputs are at the primary.
  These six dominated 11's sensitivities.
- **Design B** (ids `B000`..`B063`): scrambled Sobol, `scipy.stats.qmc.Sobol(d=12, scramble=True, seed=1212).random_base2(6)`, 64 points over the 12 assumed inputs of 11,
  columns in this order: Rtop [0.085, 0.12], Rbot [0.17 -> 0.13], zc_rel [0.010 -> 0.013], Rp [0.115, 0.245], L [95 -> 103], th_lev [0.004, 0.029], lam_scr [1.2, 1.6],
  dT_cell [-0.5, 0.5], dT_room [-0.22, 0.21], delay (on if the coordinate >= 0.5), flow scale [0.95, 1.05], dT_sup [-0.1, 0.1]; value = lo + u (hi - lo). Diagnostics (diag-*) are excluded.
Every run prints its P overrides and asserts that each assumed input lies inside 11's range and every other input equals the default (`joint12_design.check_ranges`).

## 3. Items and rules
Exactly 11's (`floor_compare.RULES`, `quantities`, `evaluate_items`, imported, not edited), data as given, zero-flow readings included:
P1 total ratio in [0.85, 1.15] and >= 85 % of the 14 days with daily ratio in [0.75, 1.25]; P2 pooled steady-flow difference model - measured, |median| <= 0.5 K and p90 of |difference| <= 1.0 K
(at least 100 intervals); S1 Spearman of the 14 daily heats >= 0.80; S2a/S2b up-step ((06:00, 09:00] minus (03:00, 06:00]), S2c/S2d down-step; sign equal and ratio in [0.70, 1.40].
**Exception, as 11 defined it in writing:** the down-step is (23:00, 02:00] minus (20:00, 23:00] (11-protocol lines 168-169), not floor_compare.py:165's (23:00, 03:00]; the code's
`down_step_W` is replaced by this window for the model and the measured series alike (`joint12_eval.down_step`, as `scripts/check_11_s2_window.py`). P3 reported secondary.
Every item is recomputed from the model series and the outcome channels; stored summaries of 11 are only an assertion: for the primary and the 20 one-at-a-time settings, recomputed with this code,
P1 total ratio, P2 median and p90, S1 Spearman and the up-step ratio must equal 11's stored values to 1e-9, and the recomputed S2c sign, S2d ratio, model and measured down-step power on the protocol window must equal `results/11/s2-window-check.json` (`settings[<id>]["protocol"]`: S2c_down_sign, S2d_down_ratio, model_down_W, measured_down_W) to 1e-9 (an independent implementation of the same window; ids: primary, Rtop-lo, ...).

## 4. Reported per item
Number of the 129 settings (primary + 64 + 64; also A and B separately) where the item holds. **"Survives joint variation" only if it holds at every setting**; otherwise the fraction, the worst setting
(smallest margin), and on design A the 6 main effects and 15 two-way interactions of the item's continuous margin (margin = distance to the limit, positive when the item holds):
P1 total = min(ratio - 0.85, 1.15 - ratio) and day fraction - 0.85; P2 1.0 - p90 and 0.5 - |median|; S1 Spearman - 0.80; S2 up and down min(ratio - 0.70, 1.40 - ratio).
Main effect of factor i = mean(margin | high) - mean(margin | low); interaction ij = mean(margin | x_i x_j = +1) - mean(margin | x_i x_j = -1), x = -1/+1. Margin distributions (min, 10th percentile, median,
90th percentile, max) per item; comparison with the one-at-a-time range of 11 (the same code on 11's 21 stored series). No threshold on a margin or on an effect is set; effects are descriptive (64 runs, no replicate).
Label of every number: post-hoc, not blind to 11's outcomes.

## 5. Not allowed after the first run that reads an outcome channel
Changing a band, an item, the periods, the ranges, the seed, the designs, the window, or dropping a reported item. Anything decided after is labelled post-hoc.

## 6. Verification ladder (before comparison)
Reproduction check, model only (`scripts/joint12_run.py repro`, log `results/12/repro.log`): my driver reproduces 11's stored primary and the one-at-a-time variants Rp-hi and fscale-lo
(`results/11/private/runs/pred-cmp-*.npz`) in Tret and Q with equal NaN pattern; accept <= 1e-9. **Result: all three bit-identical (max |diff| 0), 15174 values each, 71 to 82 s per run.**
Mesh: level 3 as 11 (its ladder: mesh 0.05 %, cells 0.35 %, time step 0.22 % of the living heat); no new mesh study, no time-step change. Analysis code test: `joint12_eval.py selftest`
(identical synthetic outcomes pass every item with the expected margins; heat x1.3 and return +0.7 K fail P1 and P2; the contrast code recovers a planted main effect and interaction).

## 7. Memory and runs
Rules of the brief, verbatim: a guard kills every process matching `(scripts/(joint12|twin13|twin|floor|cheng|site_floor)_|warp-fem/\.venv/bin/python)` at 36 GB combined; per-solve budget 1 GB;
`memory_pressure | tail -1` shows at least 45 % free before each start (the wrapper polls every 30 s); parallel only if the estimated peaks of the running runs plus the new one are <= 24 GB, at most 3 workers
with 4 threads, a run above 8 GB alone with 6 threads; a measured peak above its estimate by more than 30 % raises the estimates of similar runs; one log line per start and per done; after a crash
or reboot nothing is relaunched. Measured: 0.21 GB peak (RSS 0.207, footprint 0.168) per run at level 3; estimate for every run 0.3 GB, so 3 workers are about 1 GB. Plan: 126 model runs
(P, A, B; the 3 test runs are kept), 3 workers x 4 threads, about 78 s each with 3 in parallel, about 45 to 60 min; batches of at most 8.5 min per call (`scripts/joint12_queue.sh <seconds> <ids>`).
Campaign 13 runs under the same guard at the same time; I keep to 3 workers.

## 8. Limits
Post-hoc and not blind. One house, one period, 2-D section, 11's ranges (the ranges themselves are assumptions); corners overstate the chance of joint extremes, Sobol points sample the box
uniformly (not a probability of the inputs); 11's verdict of record stands whatever this shows. Margins are one realisation of 14 days, so the effects describe this period only.

## 9. Hashed with this file
`scripts/joint12_design.py`, `joint12_run.py`, `joint12_eval.py`, `joint12_one.sh`, `joint12_queue.sh`, `joint12_runlog.sh`. The imported 11 scripts keep their own hashes in `results/11/protocol.sha256`
(`floor_compare.py`, `floor_core.py`, `floor_data.py` are unchanged; they are not edited).
