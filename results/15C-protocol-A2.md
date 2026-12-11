# 15C protocol, amendment A2: the common unknowns of the model and the measured heat counted once (analysis only; no run changes)

Written 2026-12-01 KST, **before the first propagation run**, on the main session's review of `results/15C-protocol.md`. The hashed text is not edited; this file has its own hash, `results/15C/protocol-A2.sha256`
(this file, `scripts/uq15c_a2.py`, `scripts/uq15c_phase2.sh`, then the UTC time). It changes no range, no input, no scenario, no run of the hashed plan and no script of the hashed set.

## Problem
Sec. 5 of the hashed text puts the flow gain on the measured heat as an independent R4 +-5 % and the supply sensor offset as a fixed R1 part of its temperature term. Both are also model inputs (`flow_gain` through `fscale`, and `Tsup_off`). The model is driven by the same flow meter and the
same supply sensor that produce the measured heat, so each is one unknown with one value in both; treating them as independent counts them twice. That is conservative for "inconsistent" but makes "consistent" easier, and "consistent" is the verdict that matters here.
The same holds for the water property factor `rhoc` (11's model and the heat calculation use the same rho c).

## Rule (heat quantities only: P1 total, the 14 daily heats, S2 up, S2 down)
Per run, the referent (the true heat) is evaluated at that run's values: true heat = s (calc + (ds - dr) K), with s = `flow_gain` x `rhoc`, ds = `Tsup_off`, dr the return sensor's offset (measured side only, +-0.115 K, R1), K the measured flow x rho c weights
(kWh per K for the total and the days, W per K and signed for the steps; `results/15C/private/measured.json`). calc ranges over the zero-flow hull [h_lo, h_hi] of Sec. 5 (measured side only). So
 lo(x) = s (h_lo + ds K - 0.115 |K|),  hi(x) = s (h_hi + ds K + 0.115 |K|).
What stays on the measured side alone: the zero-flow hull and the return sensor; the +-5 % flow-gain part and the supply-sensor part of the hashed measured interval are dropped (they are in the model inputs now).
Per run V = q - hi(x) and U = q - lo(x). The model and referent intervals overlap at some input vector of the box iff min V <= 0 <= max U (V <= U always, the box is connected, q is continuous). Verdict, k*, U_m* and "an actual run reaches" follow from the intervals of V and U:
the same linear and one-sided corners, widened to the runs, plus the numerical uncertainty of the model (`uq15c_a2.py`). Overlap at k: min V(k) <= 0 <= max U(k), with every R3/R4 half-width of the inputs scaled by k (the measured side has no k-scaled part under A2, its R1 parts are fixed);
verdict classes at k = 2, 1, 0.5 and k* as in Sec. 8 of the hashed text; U_m* = the gap at k = 1 (max(0, min V, -max U)); a run reaches the measured interval if some run has V <= 0 <= U (within the numerical uncertainty).
`Tret_mean` and `flux_mean` are unchanged: the return sensor and the flux sensor are measured-side only, and no model input is the same unknown as either.

## Runs
No run of the hashed plan changes. Added: corner jobs for the extremes of V and U (min V and max U per heat quantity, distinct vertices not already in the hashed corner list, at most 34 more; `uq15c_a2.py corners`, run after the end runs, results in `private/runs/corners-a2.w*.jsonl`).
They are vertices of the k = 1 box, so they also enter the A2 observed set; the hashed analysis reads only its own corner file and its observed set is unchanged. My estimate for the whole of phase 2 (`scripts/uq15c_phase2.sh`): 80 to 90 min at 2 workers x 1 thread.

## Reporting
Both treatments are reported side by side, as campaign 14 did: **the hashed text's independent treatment stays the protocol's verdict**; the A2 verdict is the one with the common unknowns counted once. `results/15C/summary.json` and `tables.md` carry the hashed treatment, `summary-a2.json` and `tables-a2.md` the A2 treatment.
The analysis was tested on a synthetic model (`uq15c_a2.py selftest`: a measured value the independent treatment accepts through a measured +-5 % flow gain is rejected under A2 because model and measurement scale together) and end to end on synthetic run records in a scratch directory.
