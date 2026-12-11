# warp-fem: verification and validation campaigns for FEM warpage and floor-heating models

Research code and reports for a series of verification and validation (V&V) campaigns run with
[`warp.fem`](https://github.com/NVIDIA/warp) (NVIDIA Warp). Two model families are covered:

- thermo-mechanical warpage of semiconductor packages (bilayer strips, flip-chip CSP, fan-out panel and wafer),
  checked against closed forms and against published measurements;
- hydronic floor-heating circuits, checked against the IEA EBC Annex 71 Twin House data [1] and used to explore
  pipe spacings.

Each campaign from 03 on has a written protocol that was hashed (SHA-256) before the comparison runs; the comparison
then follows the protocol, and failures and unmet criteria are reported, not dropped. See `results/HASH-STATUS.md` for
the state of the hash records in this release. All runs were made on one Apple M5 Max, CPU only.

## Campaign index

Reports are in `results/`; the campaign number is the prefix. The numbering has a gap at 10: that campaign is not part of this release.

| No. | What it checks | Report |
|---|---|---|
| 00 | Can warp.fem run the needed FEM on a CPU-only Mac | `00-feasibility.md` |
| 01 | Bi-material strip under thermal mismatch against Timoshenko's closed form, with mesh and locking studies | `01-bilayer-timoshenko.md` |
| 02 | Gradients of the bilayer curvature (tape and adjoint) against exact derivatives | `02-bilayer-gradients.md` |
| 03 | Flip-chip CSP case of Cheng et al. [2]: staged 3-D model, gradients, calibration with a hold-out | `03-cheng2023-warp.md`, `03-protocol.md` |
| 04 | RDL-first fan-out panel of Hu et al. [3] against the measurements | `04-hu2026-foplp.md`, `04-protocol.md` |
| 05 | Multi-die fan-out wafer of Chen et al. [4], elastic and viscoelastic | `05-chen2022-fowlp.md`, `05-protocol.md` |
| 06 | Geometric nonlinearity, gravity and support for the Hu panel | `06-hu-nonlinear.md`, `06-protocol.md` |
| 07 | Geometric nonlinearity, gravity and support for the Chen wafer (plate model) | `07-chen-nonlinear.md`, `07-protocol.md` |
| 04-06 | Do the model trends follow the measured trends | `04-06-hu-trend.md` |
| 08 | Nonlinear 3-D solid of the Chen wafer as a check of 07's plate | `08-chen-nl-solid.md`, `08-protocol.md`, `08-amendment-A1.md`, `08-diag-shape.md` |
| 09 | Calibration twin: does a gradient-chosen experiment order need fewer experiments | `09-twin-calibration.md`, `09-protocol.md`, `09-protocol-stretch.md` |
| 11 | Hydronic ground-floor circuit against Annex 71 Twin House O5 [1] (part A); pipe spacings on a Korean standard floor (part B, exploration) | `11-annex71-floor.md`, `11-protocol.md`, `11B-korean-floor.md`, `11-protocol-B.md`, `11B-amendment-A1.md` |
| 12 | Campaign 11's robustness rule under joint variation of the assumed inputs | `12-joint-settings.md`, `12-protocol.md` |
| 13 | The 09 twin with a truth that is not the fit's own discretisation | `13-twin-independent-truth.md`, `13-protocol.md`, `13-amendment-A1.md` |
| 14 | Input and referent uncertainty for the Cheng [2] (03) and Hu [3] (04) comparisons: ranges for every input, propagation, and measured intervals | `14-uncertainty-03-04.md`, `14-protocol.md`, `14-protocol-A1.md`, `14-protocol-A2.md` |
| 15 | Input and referent uncertainty for the Chen [4] (05) and Annex 71 [1] (11) comparisons: ranges for every input, propagation, and measured intervals. Parts 15A (05) and 15C (11); part 15B (campaign 10) is not in this release | `15A-uncertainty-05.md`, `15A-protocol.md`, `15A-protocol-A1.md`, `15C-uncertainty-11.md`, `15C-protocol.md`, `15C-protocol-A1.md`, `15C-protocol-A2.md` |
| 16 | The paper's own viscoelastic mould compound added to model 03 (Cheng et al. [2]): does relaxation close the gap to the measurements | `16-cheng-ve.md`, `16-protocol.md` |
| - | Discretisation error (GCI) of the stored mesh studies | `gci-mesh-studies.md` |

`MODELLING-APPROACHES.md` is a reference for choosing a model class and method. `scripts/` holds the models and run
scripts, `viz/` the stills, clips and field data of the renders, `viz/site/` the scripts for the figures.

## Setup

The campaigns ran with Python 3.12.12 in a `uv` virtual environment:

```sh
uv venv --python 3.12
uv pip install warp-lang==1.19.0 numpy==2.5.4 scipy==1.18.1 sympy==1.14.0
```

`gmsh==4.15.2` is needed only by `scripts/kfloor_bend*.py` (GPLv2+, see `NOTICE.md`). Cross-code checks use
`scikit-fem==12.0.2` in a separate environment. Renders need Blender, figures need R. Scripts find the repository from their own location, so
run them from any directory, for example `.venv/bin/python scripts/gci_mesh.py`.

Some scripts and the Annex 71 campaigns need inputs that are not in this repository: the Annex 71 dataset [1] (download it from its DOI)
and, for a few cross-checks, a sibling `../physicsnemo` checkout. `physicsnemo` is the author's own separate repository, named after and using NVIDIA PhysicsNeMo; it is not NVIDIA's project, it is not included here, and it has no public location. References in the reports to `physicsnemo/...` files point into it. Those scripts fail without them. The clip build scripts under `viz/site/` and `results/09/site-clip/` also need a separate renderer (set `MX_RENDERER` to its directory) that is not included.

The scikit-fem cross-check scripts (`twin_skfem_ref.py`, `twin_lad_skfem_shrink.py`, `cheng_skfem_reference.py`, `hu_skfem_reference.py`, and the other cross-check scripts that import `skfem`) need the separate `physicsnemo` repository, which is not included.

## Status

Research code, unsupported. It is published as a record of the work. Issues and pull requests may not be answered.

## Licence

- Original code and documents: MIT, Copyright (c) 2026 Kay Park (`LICENSE`).
- Material adapted from the Annex 71 dataset (`results/11/`, `results/12/`, `results/11B/`, `viz/site/annex71/` and the reports 11, 11B, 12): CC BY-SA 4.0.
- Figures and text extract of Chen et al. in `results/05/paper/`: CC BY 4.0, copyright with the authors.
- Third-party dependencies are not distributed; their licences are listed in `NOTICE.md`.

## AI assistance

Most of the code and the reports in this repository were written by AI agents (Anthropic Claude models) working under the
direction and review of the author, Kay Park. The protocol of each campaign was hashed before the comparison runs. The numbers in the
reports come from the stored run files; check them against those files and the scripts, not against the prose.

## References

[1] M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation Tools - Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020, doi: 10.24406/fordatis/76.2.

[2] H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP via Subdomain Sampling and Taguchi Hyperparameter Optimization," *Micromachines*, vol. 14, no. 7, Art. no. 1325, Jun. 2023, doi: 10.3390/mi14071325.

[3] C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, "Finite element analysis of warpage and debonding behavior in RDL-first and molding-first fan-out panel-level packaging," *Sci. Rep.*, vol. 16, Art. no. 27324, Jun. 2026, doi: 10.1038/s41598-026-47275-2.

[4] C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, "Investigation of Warpage for Multi-Die Fan-Out Wafer-Level Packaging Process," *Materials*, vol. 15, no. 5, Art. no. 1683, Feb. 2022, doi: 10.3390/ma15051683.
