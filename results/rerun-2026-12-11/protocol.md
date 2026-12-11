# Re-run of campaigns 00-07: reproduction protocol

Kay, 2026-12-11: "re-run... fem". Every solve, check and render behind results/00-feasibility.md to
results/07-chen-nonlinear.md runs again with the scripts and inputs at warp-fem commit 3fcf82997e4e.
Nothing in results/ is edited; the re-run writes only to results-rerun/NN/ (NN = 00..07).

## Agreement rule (fixed before any comparison; never changed after one)
1. Every number in each report's results tables and in each stored .json output is compared with its re-run value.
2. "Reproduced": equal at the precision the report prints; for .json floats, relative difference <= 1e-6, or
   absolute difference <= 1e-9 where the stored value is below 1e-6 in magnitude.
3. Any other difference is listed with both values. Each verdict a report states under its own hashed rule is
   evaluated again with the re-run values: "verdict unchanged" or "verdict changes", one line per verdict.
4. Timings and memory are recorded, not compared.
5. A failed run (rc != 0 or a guard kill) is retried once at the same settings; a second failure is "not reproduced".
6. A later change to this file is an amendment, reported as such; the comparison stays under this version.

## Scope
Campaigns 00-07: every run their reports and logs name (mesh studies, sensitivities, checks, cross-checks), and the
Blender stills and clips, re-rendered from the re-run fields with the same render scripts.
