# 15C protocol, amendment A1: disclosure of four check runs at range-end values (no rule or range changes)

Written 2026-12-01 KST, before the first propagation run and after the main session's correction to the brief (linearity and range-end runs belong to the propagation after "go"). The hashed text is not edited;
this file has its own hash, `results/15C/protocol-A1.sha256`. It changes no range, rule, quantity, scenario or script.

## What the hashed protocol says and what is true
`results/15C-protocol.md` sec. 2 says that no range-end run of this protocol had been made. That is **not accurate**: the ladder (`scripts/uq15c_verify.py repro`, log `ladder-repro` in `results/15C/run.log`, 10:26 to 10:34 KST) ran four
vectors that coincide with k = 1 range ends of the protocol, because they were chosen to equal campaign 11's stored one-at-a-time settings:
| ladder run | input vector | equals the protocol end run | stored run of 11 it was compared with |
|---|---|---|---|
| Rp-hi | `Rp` = 0.245 | `end-Rp-hi` | `results/11/private/runs/pred-cmp-Rp-hi.npz` |
| Rp-lo | `Rp` = 0.115 | `end-Rp-lo` | `pred-cmp-Rp-lo.npz` |
| Rtop-hi | `Rtop` = 0.12 | `end-Rtop-hi` | `pred-cmp-Rtop-hi.npz` |
| fscale-lo | `flow_gain` = 0.95 | `end-flow_gain-lo` | `pred-cmp-fscale-lo.npz` |
Two further runs at `Rp` = 0.1485 and 0.1515 (+-1 % of the nominal, inside the k = 1 box, not range ends) and the two pool-test jobs (the same two vectors) were run for the small-step slope and the plumbing test.

## Purpose and outputs seen
Purpose: reproduce 11's stored runs through the wrapper (<= 1e-6) and check one finite-difference slope against stored runs. Outputs seen: all 19 quantities of each run (they equal 11's stored series bit-identically); the slope
dP1_total/dRp = -120.2014 kWh per mK/W from the 0.115 and 0.245 runs, and -124.2106 from the +-1 % runs (3.3 % curvature). So the sign and size of the heat total's response to `Rp`, and the response of the other 18 quantities to `Rp`, `Rtop` (high end) and `flow_gain` (low end), were seen before the
propagation. No other end, corner or vertex vector was run. The series of these runs are in `results/15C/private/ladder/`.

## Consequences
- **No range changed afterwards**: every range in the hashed inventory is as written; the ranges were fixed (and for `Rp`, `Rtop`, `flow_gain`, `lam_scr`, `Rbot`, `zc_rel`, `L`, `th_lev` equal to 11's hashed ranges) before these runs.
- **None of these runs is reused** as a propagation end run: `jobs/ends.jsonl` contains all 65 end runs, including the four above, which are run again after "go" and recorded with the propagation (their quantities are expected to equal the ladder's bit-identically; the analysis uses only the propagation records).
- The linearity report (asymmetry of the one-sided slopes) is produced from the propagation's range-end runs, not from the ladder; the +-1 % slope above is a check of one slope, not the linearity report.
- The sentence of sec. 2 and the first bullet of sec. 9 of the hashed text ("no range-end run has been made") are superseded by this amendment; the verdict stays under the hashed text.
