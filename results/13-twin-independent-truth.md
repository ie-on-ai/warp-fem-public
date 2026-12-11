# 13: the 09 calibration twin with an independent truth (campaign 13)

Date 2026-11-29 (KST). Synthetic data, public Cheng et al. [1] package (CC BY 4.0). No company data.
Protocol `results/13-protocol.md`, SHA-256 `1e1e81dd...66df` (`results/13/protocol.sha256`, 2026-11-29 02:54:13 UTC = 11:54:13 KST;
file mtime 11:52:42; first strategy start 11:54:13). Amendment `results/13-amendment-A1.md` (see section 7). Scripts hashed in `results/13/scripts.sha256`.

## 1. Result
**09's result holds under the independent truth** (all three parts, sigma = 1.0 um): (a) against all 27 candidates the rule gives
"fewer"; (b) against random order the rule gives "not fewer" (median criterion holds, 3 <= 0.7 x 6, but q75(seq) = 4.25 is not
below q25(rand) = 4, the IQRs overlap); (c) 1 of 100 seeds "not reached" in each arm (seed 1089, which fails even with all 27).

| sigma 1.0 um | median | q25 to q75 | min to max | not reached | 09 (median, IQR, not reached) |
|---|---|---|---|---|---|
| sequential D-optimal | 3 | 3 to 4.25 | 3 to 28 | 1 | 3, 3 to 4, 0 |
| random order | 6 | 4 to 10.25 | 3 to 28 | 1 | 6, 4 to 10, 0 |
| all candidates | 27 | 27 to 27 | 27 to 28 | 1 | 27, 27, 0 |

Success fraction (criteria hold at exactly k), this campaign minus 09, no threshold: k = 3: sequential 0.86 (difference 0.00),
random 0.30 (+0.01); k = 6: sequential 0.94 (0.00), random 0.65 (-0.04).

Secondary, sigma = 2.0 um (same three parts): also "holds". Sequential 6 [4 to 15], random 14 [7 to 22], all 27; 13 of 100 not reached in
every arm (09: 15). k = 3: 0.36 / 0.12 (differences 0.00 / 0.00); k = 6: 0.64 / 0.38 (-0.01 / 0.00).

The only change from 09 is one seed (1089) that now fails at k = 27 and a q75 shift of 0.25 in the sequential and random counts.
The verdict is the same, as expected from the zero-noise diagnostic (section 3). "Holds" is a statement about
independence of the fit's in-plane discretisation, with the limits of section 6; it is not a claim about real measurements.

## 2. Truth mesh and nestedness
Truth: the 09 kernel and truth values (1.12, 0.86, 213.4 C, 2.2e-4), aligned N = 16, one Q2 element per slab (81,675 dofs), noise-free
W for 10 designs x 3 temperatures (`results/13/runs/truth-n16*.json`). Maximum in-plane cell size 0.478 x 0.486 mm (fit N = 8:
1.067 x 1.025 mm). Of the N = 8 in-plane nodes 9 of 81 (11.1 %) are in the N = 16 mesh (only the grid lines x, y = 0, die edge, outer
edge). z levels are shared (one element per slab in both).

## 3. Verification and zero-noise diagnostic (seen before the hash)
- Design 0 at N = 16 reproduces 09's `lad-mesh-n16` bit for bit (45.679728, -3.913117, 29.721530 um); this checks setup and files only.
- One seed recomputed outside the script (1000, sequential, k = 27): the fit to W16 + sigma z agrees with the stored estimate to 1.7e-15.
- W16 - W8 over the 27 candidates: mean -1.270 um (min -1.448, max -1.148); held-out -1.35, -1.32, -1.32 um. Zero-noise fit, all 27:
  parameter bias -0.09, +0.10, -0.04, +0.03 of the tolerances (T_bond -0.39 C); held-out error 0.05, 0.03, -0.09 um; residual rms 0.04 um.
  The shift is nearly a constant offset, absorbed mostly by T_bond.
- Through-thickness (model only): TV1, N = 8, 2 elements per slab against 1: W +0.0010, +0.0006, +0.0008 um at 25 / 100 / 150 C (negligible, 2.78 GB).

## 4. Memory and timing
Each N = 16 truth process peaked at 7.36 to 7.56 GB (under 8 GB); 46 to 54 s per solve; two ran in parallel (about 15 GB), no guard kill.
Strategy runs: 3 s each, 0.07 GB. Whole campaign 11:37 to 11:54.

## 5. What failed
No run failed. One procedure error (section 7).

## 6. Limits
- The shift between truths is nearly a constant offset, so this is a mild test; a truth that differs in shape between designs or temperatures would be harder.
- N = 16 is itself not converged (09 section 5.1); the truth is finer, not exact.
- Nested in z (shown negligible for TV1 at N = 8 only); one truth point; same emulator, tolerances and seeds as 09.
- sigma 1.0 and 2.0 only; truth values, tolerances and noise are assumed, as in 09.

## 7. Procedure error
The two planned pre-hash edits to the protocol (final opening wording, z-shift paragraph) failed to apply in my edit script, and
the hash and the strategy runs went ahead because the commands were chained with `;`. The hashed protocol still has the DRAFT opening
and lacks the z-shift number. No rule or number changed. Recorded in `results/13-amendment-A1.md`; the hashed file was not touched.

## Files
`scripts/twin13_{truth,common,zero_noise,zshift,strategies,verdict}.py`, `twin13_run.sh`; `results/13/runs/` (`queue.log`, `truth-n16*.json`,
`zero-noise.*`, `zshift-n8-nz2.json`, `strat13-*.json`, `s2-*.json`, `verdict-s1.json`, `verdict-s2.json`).

## References

[1] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.
