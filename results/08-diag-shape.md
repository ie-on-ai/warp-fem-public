# 08 diagnosis: the solid's K2/K1 and eigenvalue anomalies

Date: 2026-11-28. The author (2026-11-28): "commit first then continue investigation", on the decision recorded in
`results/08-chen-nl-solid.md` section 7 (investigate the K2/K1 difference and the eigenvalue anomaly before any
study of the wafer's shape relies on the plate). Diagnosis only: no W value, protocol rule or decision of 08
changes, and 08's run records stay as computed. Public paper only (Chen et al. [1],
CC BY 4.0); no company data. The scripts import 08's and 07's code unchanged.

**Result.**

- **Both anomalies are artefacts of how the two quantities were measured**, not properties of model S or of
  07's plate. Measured like for like, the solid and the plate agree in shape as well as in W, for every mode
  the quarter solid can represent.
- **K2/K1.** 08 fitted the quadratic over the quarter's nodes only. On x, y >= 0 the xy term picks up the r^4
  part of a round bowl, so the fit returns Kxx = Kyy exactly, a nonzero Kxy, and principal axes at 45 deg.
  Mirrored to the full disc, as 07 fits its full-wafer plate, the solid's K2/K1 is **1.00000 at every record
  of every run** (was 0.960 EL / 0.967 VE at step 2). Model S is exactly mirror-symmetric under x <-> y
  (nodes to 2e-14 mm, package map exactly), so its cos 2 theta content is zero unless it bifurcates, and no
  negative pivot was found.
- **Solid eigenvalues.** 08's `lowest_eigs` kept only the dofs with mass (`K[act][:, act]`). That fixed every
  node of the unborn (step 1) or removed (step 3) mould at zero, and the mould's 1e-6 residual stiffness then
  acted as a spring bed under the whole wafer. With those dofs left free and massless, the lowest eigenvalue
  is **2.02e-4 at step 1 (was 0.267) and 3.36e-4 at step 3 (was 0.235)**. Step 2, with no inactive dof, is
  unchanged at 3.09e-4. The 1000-fold "fall" at step 2 was the spring bed disappearing.
- **07's "lowest eigenvalue (the double cos 2 theta mode)" is not the cos 2 theta mode.** 07's free plate fixes
  w, w_x and w_y at the centre node (`bc_free`). That turns the two rigid tilts into an elastic pair, odd
  about an axis, whose value falls with the mesh (5.75e-5 at h = 15 to 4.25e-5 at h = 5, while the round mode
  stays within 0.4 %). The plate's cos 2 theta pair is its 4th and 5th eigenvalue: 3.19e-4 at step 1,
  3.99e-4 at step 2 and 3.49e-4 at step 3.
- **Like for like** (solid n = 8 with the mould free; plate h = 7.5): the round and cos 2 theta eigenvalues
  agree to **0.2-2.6 % at every record**. Both models show the same swap at step 2, where cos 2 theta drops
  below the round mode.
- **For shape studies:** for modes even about both axes, the solid confirms the plate in K2/K1 and in its
  lowest eigenvalues. Modes odd about an axis (tilt, sin 2 theta) are not represented in the quarter solid
  and remain unchecked; a study that depends on them needs a full-wafer solid.

## 1. K2/K1: quarter fit against full-disc fit

`scripts/chen_nls_diag.py kfit`, from the stored fields (`results/08/runs/*.npz`), outer face of carrier 1,
r <= 75 mm. Quarter: 08's fit `[1, X, Y, X^2/2, Y^2/2, XY]` over the quarter's nodes. Full disc: the same fit
over the quarter mirrored by its two symmetry planes (w even in x and y, which the symmetry conditions impose).

| Run | step 1 quarter / full | step 2 quarter / full | step 3 quarter / full | quarter axes |
|---|---|---|---|---|
| S-el-n8 | 0.9985 / 1.00000 | 0.9604 / 1.00000 | 0.9718 / 1.00000 | 45 deg |
| S-el-n16 | 0.9985 / 1.00000 | 0.9596 / 1.00000 | 0.9712 / 1.00000 | 45 deg |
| S-el-n24 | 0.9984 / 1.00000 | 0.9585 / 1.00000 | 0.9704 / 1.00000 | 45 deg |
| S-ve-n12 | 0.9990 / 1.00000 | 0.9668 / 1.00000 | 0.9760 / 1.00000 | 45 deg |
| S-ve-n16 | 0.9990 / 1.00000 | 0.9670 / 1.00000 | 0.9762 / 1.00000 | 45 deg |
| S-ve-n24 | 0.9990 / 1.00000 | 0.9662 / 1.00000 | 0.9756 / 1.00000 | 45 deg |

In every run, at every record, Kxx = Kyy to all printed digits. The full-disc Kxy is at most 4e-19 1/m.

A synthetic round bowl w = K r^2/2 (1 + b r^2/75^2) on the n = 16 nodes gives a quarter-fit K2/K1 of
1.0000 / 0.957 / 0.922 / 0.868 for b = 0 / 0.05 / 0.1 / 0.2. A few percent of r^4 content is enough to
give 08's 0.96.

07's 0.999 at steps 2 and 3 comes from a full-wafer fit of a plate with a 1-um symmetry-breaking
imperfection. Its departure from 1 was not traced further. Neither model comes near the measured oval
(K2/K1 about 0.42).

## 2. Solid eigenvalues: mould dofs fixed against free

`scripts/chen_nls_diag.py eig`: a rerun of S-el-n8 (EL, n = 8, 16 713 dofs) with 08's code unchanged, which
adds the eigenvalues with the inactive dofs condensed out (free, massless) at each record. W reproduces
S-el-n8 at every record to the 6 printed digits. Predictions were written into the script before the run:

| Prediction | Outcome |
|---|---|
| (a) the fixed-dof eigenvalues reproduce S-el-n8 to 1e-6 | pass: equal to the printed digits at all five records |
| (b) condensed: step 2 unchanged to 1e-6; steps 1 and 3 fall by more than 10 times | pass: step 2 3.0890887e-4 in both; step 1 x 1/1300, step 3 x 1/700 |
| (c) the Rayleigh quotient of a uniform u_z of the active part is within 10 % of the lowest fixed-dof eigenvalue | **fail, the test was wrong**: 68.6 at step 1. It measures the kink at the centre node, whose u_z is held at zero, not the spring bed. At step 2, where nothing is fixed, it is 41.9; 68.6 x 0.794/1.294 = 42.1 |

The spring bed shows instead as a near-uniform shift. The three lowest fixed-dof eigenvalues minus the three
condensed ones are 0.266 / 0.270 / 0.269 at step 1 and 0.235 / 0.240 / 0.237 at step 3. This was found after
the run, not predicted.

Eigenvalues with the mould free (K phi = lambda M phi, unit density). The mode type is the share of u_z on
the outer face of carrier 1 that is antisymmetric under x <-> y: 1.00 means cos 2 theta, 0.00 means round.

| Record | 08 (mould fixed) | 1st | 2nd | 3rd |
|---|---|---|---|---|
| pi_hot | 0.2708 | 2.137e-4 round | 4.007e-4 cos 2 theta | 6.42e-3 round |
| step 1 | 0.2667 | 2.023e-4 round | 4.036e-4 cos 2 theta | 6.27e-3 round |
| mould_hot | 0.2667 | 2.131e-4 round | 3.926e-4 cos 2 theta | 6.35e-3 round |
| step 2 | 3.089e-4 | 3.089e-4 cos 2 theta | 5.248e-4 round | 7.51e-3 round |
| step 3 | 0.2352 | 3.357e-4 cos 2 theta | 3.953e-4 round | 6.93e-3 round |

The lowest round mode is the "umbrella" of a plate pinned at the centre. The centre node's u_z = 0, 05's way
of removing the rigid vertical translation, turns that translation into an elastic mode below the first free
bending mode.

## 3. 07's plate eigenvalues, classified

`scripts/chen_nls_diag_plate.py`: a rerun of 07's free EL plate (h = 7.5 mm, 1-um imperfection, as
`results/07/runs/nl-el-h7.5`). It reproduces 07's W and eigenvalues to 10 digits, and adds the six lowest
eigenpairs with each mode classified by the symmetry of its w.

- The lowest pair (4.7e-5 at step 1) is odd about an axis. For both vectors the even-about-x and
  even-about-y shares are 0.924 and 0.383, whose squares sum to 1: a mix of an x-odd and a y-odd mode. A
  cos 2 theta / sin 2 theta mix would have equal shares. The pair is 6.8 times below the cos 2 theta pair,
  while the genuine first free n = 1 bending mode of a disc lies about 15 times above the cos 2 theta pair.
  So it is the rigid tilt held by the clamp of w_x and w_y at one node.
- **It depends on the mesh**, as a slope held at a point must (that constraint carries no energy in the
  continuum limit). Across 07's meshes:

  | h (mm) | lowest pair, step 1 | lowest pair, step 2 | round mode, step 1 |
  |---|---|---|---|
  | 15 | 5.75e-5 | 1.41e-4 | 1.588e-4 |
  | 10 | 5.11e-5 | 1.24e-4 | 1.594e-4 |
  | 7.5 | 4.71e-5 | 1.14e-4 | 1.591e-4 |
  | 5 | 4.25e-5 | 1.03e-4 | 1.590e-4 |

  For comparison, a hand estimate of the tilt of a plate clamped at its centre point, 16 D / (R^4 ln(R/h))
  with the carrier's D = 5 472 N mm, gives 7.5 / 6.4 / 5.8 / 5.1e-5.
- 07's third eigenvalue is the round mode at pi_hot, step 1 and mould_hot, and the sin 2 theta mode at steps 2 and 3
  (the modes swap). Its "rises from 4.7e-5 to 1.1e-4" is the tilt pair. The cos 2 theta pair goes
  3.19e-4 -> 3.99e-4 -> 3.49e-4 at steps 1 / 2 / 3.

## 4. Like for like

The solid's mass is per unit volume and the plate's (07, `hu_nl_plate.py`) per unit area, so the solid's
eigenvalues are multiplied by the active thickness (0.794 mm before moulding, 1.294 mm after moulding,
1.044 mm after grinding). This ignores in-plane and rotary mass, whose share of the plate modes is below 1 %.

| Record | round: solid x t | round: plate | diff | cos 2 theta: solid x t | cos 2 theta: plate | diff |
|---|---|---|---|---|---|---|
| pi_hot | 1.697e-4 | 1.654e-4 | +2.6 % | 3.182e-4 | 3.122e-4 | +1.9 % |
| step 1 | 1.606e-4 | 1.591e-4 | +1.0 % | 3.205e-4 | 3.194e-4 | +0.3 % |
| mould_hot | 1.692e-4 | 1.674e-4 | +1.0 % | 3.118e-4 | 3.105e-4 | +0.4 % |
| step 2 | 6.791e-4 | 6.720e-4 | +1.1 % | 3.997e-4 | 3.989e-4 | +0.2 % |
| step 3 | 4.127e-4 | 4.083e-4 | +1.1 % | 3.504e-4 | 3.493e-4 | +0.3 % |

As a cross-check, the free-disc cos 2 theta of the bare carrier, D (5.36)^2 / R^4, is 3.1e-4. The solid is at
n = 8, with no mesh study of these eigenvalues; 08's n = 16 values follow the same pattern with the mould
fixed (0.263 / 3.1e-4 / 0.230).

## 5. What it changes

- **08:** the two shape statements of the first version are corrected (report sections 6 and 7). The verdict,
  the W comparisons and the stability result (no negative pivot, which is computed on the full tangent and
  never involved this masking) are unchanged.
- **07:** its section 5 sentence on the lowest eigenvalue names the wrong mode; a dated correction note is
  added there. Its stability result (no negative pivot) and "no bifurcation" stand. The genuine cos 2 theta
  eigenvalue also rises from step 1 to step 2, but by x 1.25, not x 2.4.
- **For later shape studies on either model:**
  - fit K2/K1 over the full disc (mirror a quarter first);
  - condense rather than fix unborn or removed dofs before an eigenvalue analysis;
  - identify each reported mode by its symmetry;
  - in the plate, set aside the centre-clamp tilt pair, or hold the rigid modes another way.

## 6. Not done

- Eigenvalues with the mould free at n = 16 and in VE; 08 shows the same fixed-dof pattern there.
- Odd modes in a solid (a full-wafer model).
- What in 07's imperfection gives its 0.999.
- Any change to 08's or 07's scripts: they are records. The fixes above live in the diagnosis scripts.

## Memory and time

Main session, under a memory guard (36 GB cap, `results/08/diag/memguard.log`, no kill), both logged in
`results/08/runs/queue.log`: `diag-eig-el-n8` 410 s, peak 1.40 GB; `diag-plate-el-h7.5` 220 s, peak 2.92 GB.

## Files

- `scripts/chen_nls_diag.py` (`kfit`, `eig`), `scripts/chen_nls_diag_plate.py`
- `results/08/diag/kfit.json`, `eig-el-n8.{json,log,time}`, `plate-el-h7.5.{json,log,time}`, `memguard.log`

## References

[1] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.
