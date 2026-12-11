# 15A protocol, amendment A1: disclosure of the pre-hash coarse range-end runs (no change of any range, rule or script)

Written 2026-12-01 after the hash of `results/15A-protocol.md` and before any propagation run, on the main session's correction of the brief. The hashed text is not edited; this amendment adds to its "not blind" section and changes nothing else. Own hash: `results/15A/protocol-A1.sha256`.

## What the hashed text said and what in fact ran
The protocol (Sec. 2 and Sec. 9) describes `scripts/uq15a_plumb.py` as a coarse-mesh plumbing check "with no information on the intervals". It did evaluate the model at range ends: 54 forward runs (one per input, at the upper end of the k = 1 interval, or the lower end where the upper is nominal), on the coarse setting n = 4, 24 steps per cooling, plus one nominal run of that setting (10:24 to 10:31 KST, log `results/15A/run.log`, `results/15A/ladder/plumb.log`, `plumb.json`, kept as records). The brief allows only baselines, finite-difference checks against stored sensitivities and plumbing that does not evaluate range ends; these runs go beyond that, and the hashed text should have listed them.

## Not blind: what was seen
- Purpose: to confirm that every input reaches the model (a change of W at the upper end), after campaign 14's A1/A2 defects.
- Outputs seen: for each input the relative change of W of the three steps at the coarse setting (printed in the log; I looked at the first 14 lines while the run was going and at the largest effects afterwards). The largest, at n = 4: `cu_T` +2.2 (step 1), `ox_T` 0.80, `pi_T` 0.48, `emc_a1` 0.46, `pi_a` 0.32, `pi_Efac` 0.30; `emc_a2` and `emc_Tg` no effect. These are coarse-mesh values, not the propagation values (n = 12, 120 steps); they say which inputs matter more, not the interval of any quantity.
- No corner run, random-vertex run or lower-end run (except where the upper end is nominal) was made before the hash, and no run at the propagation setting.

## Did any range, rule or scenario change after those runs?
No. `scripts/uq15a_inputs.py` (every range and rule) was last written at 10:20:41 and `scripts/uq15a_chen.py` at 10:21:14, before the plumbing run started (10:24:16), and neither was edited afterwards (their hashes are in `results/15A/protocol.sha256`). The only edits after the plumbing run were the phase-2 memory estimates (2.5 to 3.3 GB per 3-D run, from the ladder peaks) and the protocol text itself. There is no earlier value to report. The verdict stays under the hashed text; the plumbing outputs are not used for any interval, slope or verdict.
