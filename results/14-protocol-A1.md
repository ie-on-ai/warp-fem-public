# 14 protocol, amendment A1: stress-free temperature of the dielectric and the release layer in 04

Written 2026-11-30, before the first propagation run, on the main session's review of `results/14-protocol.md` (hash in `results/14/protocol.sha256`). The hashed text is not edited. This file has its own hash, `results/14/protocol-A1.sha256`.

## Reason
Inventory rows 04-11 (`T_diel`) and 04-12 (`T_rel`) took 68.03 C from Hu Table 4 [1] as the lower end of the dielectric's stress-free temperature. Table 4 lists the equivalent reference temperature of the RM mixture from Eq. 24, a weighted mean of the dielectric's 230 C and the copper's 25 C (`results/14/private/hu/hu-pdf.txt`, lines about 486 to 497). Model P carries the copper plated at 25 C as a separate part, so using 68.03 C for the dielectric counts the copper twice. The paper gives no lower value for the dielectric itself; its text gives 230 C for the dielectric stacking. The release layer is not part of the RM mixture at all.

## Change
- `T_diel` and `T_rel`: the generic rule of Sec. 4.1 on the (T - 25 C) scale: +-30 % of 205 K = 61.5 K, so the interval at k = 1 is [168.5, 230] C. The upper end stays the physical bound 230 C. k scales the lower extent; the lower clip is 25 C. Rule R4, flagged assumed.
- Everything else of the hashed text is unchanged.
- Scripts changed: `uq14_inputs.py` (variant switch `UQ14_VARIANT=A1`), `uq14_plan.py` (job list `ends04A1`), `uq14_analyze.py` (A1 variant: end runs, corner runs, `uq-04-A1.json`, `tables-04-A1.md`), `uq14_chart.py` (A1 verdict shown as a second line), `uq14_phase2.sh` (A1 stages). New runs: two end runs (`T_diel` and `T_rel` at 168.5 C) and 30 corner runs predicted under A1.

## Reporting
Both range sets are run. Every 04 quantity gets two verdicts: **the hashed text's** and **A1, the corrected-source reading**, side by side; the hashed-text verdict stays the protocol verdict (Sec. 10), A1 is the reading with the corrected source.

[1] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.
