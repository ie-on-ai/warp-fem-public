# 08 run plan (written 2026-11-27 17:12, after the protocol hash of 16:48:02)

Measured so far (n = 8, one process): EL 1.15 GB peak, 418 s (assembly of the tangent about 1.8 s per Newton
iteration, 3.2 iterations per 10-C substep); verification ladder items tangent (FD error 6e-11), rigid
rotation / uniaxial stretch, Newton convergence and disc bifurcation at n = 8 (1.4736 against 07's plate
1.474) are done. Peak memory scales as the 05 linear solids times about 2.3 (05 EL: 0.50 / 1.08 / 1.94 / 4.56 GB
at n = 8 / 12 / 16 / 24; here 1.15 at n = 8); time about 4x per n = 8 -> 16, 9x to 24 (VE: about 253 steps x 2-3
iterations). Scheduler `scripts/chen_nls_sched.py` (queue `results/08/queue.txt`): at most 3 workers with 4
threads, estimated peaks <= 24 GB, an estimate above 8 GB alone with 6 threads, free memory >= 45 %.

| Run | est. peak | est. wall | note |
|---|---|---|---|
| S-ve-n16 (reporting mesh, VE) | 6 GB | 3.0-3.5 h | started 17:09 |
| S-ve-n12, S-ve-n8 (running) | 3.5 / 1.5 GB | 1.3 h / 0.5 h | mesh study VE |
| S-el-n12, S-el-n16 | 3 / 4.5 GB | 0.3 / 0.6 h | mesh study EL (n = 8 done) |
| C-ve-n12-c240 | 3.5 GB | 2.5 h | time-step check |
| C-el-n8-dT5, C-el-n12-z2 | 1.5 / 3.5 GB | 0.15 / 0.4 h | substep, through-thickness |
| L-{el,ve}-n8-a1e-3 and -lin | 1.5 GB each | 0.1-0.5 h | small-load limit |
| verify-disc-n12, n16 | 1.5 / 2.5 GB | 0.1-0.3 h | closed form on finer meshes |
| C-ve-n12-z2 | 4 GB | 1.5 h | through-thickness VE, if room |
| S-el-n24 | 10.5 GB, alone, 6 threads | 1.5-2 h | last |
| S-ve-n24 | about 11 GB | about 9 h | **not run**: ends after 05:00 (protocol condition) |

Expected finish of all runs about 23:00 on 2026-11-27 (critical path: S-ve-n16, then S-el-n24 alone), then
comparison script, figure and report. Peak sum with three workers about 13 GB; guard cap 36 GB.

## Update 2026-11-27 18:35

- Measured EL peaks 1.15 / 2.86 / 5.61 GB at n = 8 / 12 / 16 (05's linear ones x 2.3 to 2.9; n = 16 was 25 % above my
  estimate of 4.5 GB, inside the 30 % rule). Extrapolated EL n = 24: about 12.5-13 GB, **above the 12 GB budget:
  S-el-n24 is not run** (the brief forbids starting it). The EL mesh error then rests on n = 8, 12, 16.
- VE n = 24 is not run either (above the budget as well, and about 9 h).
- A sign error of the viscoelastic history stress was found at 17:28 by VE step 1 (0.174 against 05's 0.128);
  fixed, the two VE runs started with it were stopped and restarted at 17:31 (queue.log).
- Runs started from the scheduler: S-ve-n16 17:31 (estimate now about 4-5 h, end about 22:30), S-ve-n12 17:32,
  S-el-n12 17:42, S-el-n16 18:00 (done 18:30), C-ve-n12-c240 18:30. Expected end of all runs about 23:00.

## Final account (2026-11-27, about 21:00)

Run limits were changed by the author at 18:30 and amendment A1 at 18:56 (budget 16 GB for the two n = 24 runs); the
main session started S-el-n24 (19:03, done 20:20, 14.66 GB, 4 604 s) and S-ve-n24 (19:27, estimated end about
04:00, not finished at the time of the report). Done as planned: all of the table above except S-ve-n24 and
C-ve-n12-z2 (running). Actual wall times and peaks are in section 8 of `results/08-chen-nl-solid.md`.
