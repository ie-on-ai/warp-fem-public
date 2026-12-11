# 14 protocol, amendment A2: implementation fix of the A1 end runs in 04

Written 2026-11-30 after phase 2 and before the A2 reruns. An implementation fix only; no rule changes. The A1 text (T_diel and T_rel: [168.5, 230] C) is what the A1 verdict is computed under. Own hash: `results/14/protocol-A2.sha256`.

## Bug and evidence
`scripts/uq14_phase2.sh` called `uq14_plan.py ends04A1` without `UQ14_VARIANT=A1`, so the two A1 end jobs `04-A1-T_diel-lo` and `04-A1-T_rel-lo` ran at 68.03 C, the hashed-text lower end (`results/14/jobs/04-A1-ends.jsonl`). The A1 corner jobs, planned with the variant set, used 168.5 C. Evidence: the T_diel contribution to step-5 D is -10,174 um in both `uq-04.json` and `uq-04-A1.json`; under A1 it should be about -3.9e3 um. The 68.03 C runs also entered the A1 "observed" set through the `04-A1-ends` file pattern. Every A1 verdict, k* and table of that run (`uq-04-A1.json`, `tables-04-A1.md`, `a1-provisional.md`) is superseded. The hashed-text results (`uq-03.json`, `uq-04.json`) are unaffected: their end runs match the protocol intervals (checked for all 74 jobs of 03 and 77 of 04).

## Fix
- `uq14_plan.py`: the A1 end jobs get new ids `04-A2-T_diel-lo`, `04-A2-T_rel-lo` (file `jobs/04-A2-ends.jsonl`), and the planner asserts `UQ14_VARIANT == "A1"`.
- `uq14_analyze.py`: the A1 analysis reads the A2 end runs and the A2 corner runs (`04-A2-corner-*`), and no longer reads the 04-A1 runs.
- `uq14_phase2.sh`: sets the variable for that call and uses the A2 names.
- Reruns: the two end jobs at 168.5 C, then the A1 corner jobs recomputed from the corrected slopes and rerun under new ids; the 04-A1 and 68.03 C records are kept. Analysis redone.
