# 08 amendment A1: per-solve memory budget for the two n = 24 runs

Decided by Kay on 2026-11-27 at 18:56, choosing option (a) of the main session's proposal of 18:50. This file
records the amendment. The hashed protocol `results/08-protocol.md` (SHA-256 a662ca81…, 16:48:02) is not edited.
The SHA-256 of this file is in `results/08/amendment-A1.sha256`.

## Change

The per-solve memory budget rises from 12 GB to **16 GB** (estimated peak), **for S-el-n24 and S-ve-n24 only**.
Read the protocol's two references to the 12 GB budget as follows for these two runs:

- §Mesh and time: "VE: n = 12 and 16; n = 24 only if its estimated peak is <= **16 GB** and its estimated
  wall time ends before 05:00 on 2026-11-28".
- §Memory and runs: "no run is started above the **16 GB** budget" (S-el-n24, S-ve-n24). Every other run keeps
  12 GB.

The estimate is made as before: the measured peak RSS (`/usr/bin/time -l`) of the coarser meshes, extrapolated.
The 30 % overshoot rule still applies.

## Not changed

Model S, model P, the history, the stress-free temperatures, the quantities, the reporting mesh n = 16, the
agreement rule, the verdict rule, the 05:00 condition for VE n = 24, the secondary-report definitions and the
verification list.

## Reason

The measured EL peaks are 1.15, 2.86 and 5.61 GB at n = 8, 12 and 16. At the observed growth (exponent about
2.3 in n, close to 05's linear solids, whose ratio n24/n16 was 2.35), S-el-n24 needs about 13-14.5 GB, above the
12 GB budget. S-ve-n24 is likely the same (05: VE n = 24 was 10.78 GB against 3.92 GB at n = 16). Under the
12 GB budget both runs of the protocol's own mesh study could not start. The amendment lets the pre-registered
mesh study run. It cannot change a decision directly: the decision stays on n = 16. The n = 24 results enter
only the stated mesh error and the "not robust" marks.

## What was known when this was decided (not blind)

| Run | step 1 | step 2 | step 3 |
|---|---|---|---|
| S-el-n8 | 0.158187 | 1.333441 | 0.946262 |
| S-el-n12 | 0.158181 | 1.333800 | 0.946343 |
| S-el-n16 | 0.158179 | 1.334183 | 0.946496 |
| S-ve-n12 | 0.127495 | 1.189670 | 0.849233 |
| S-ve-n16 | 0.127494 (only step 1 finished) | | |
| C-el-n8-dT5 | 0.158187 | 1.333441 | 0.946262 |

Against the protocol's plate values, the plate is above the solid by 0.2-0.4 % at every step known so far.

## Run limits changed at the same time (not protocol items)

Kay, 18:30 ("we can increase limit to expedite.. as memory usage is too little"):
- at most 6 workers;
- estimated peaks of running runs summed ≤ 36 GB;
- free memory ≥ 30 % before each start;
- runs above 8 GB may run alongside others, at most two at once;
- memory guard cap 44 GB, until 12:30 on 2026-11-28.

These replace the brief's parallel rule. They are not part of the hashed protocol.
