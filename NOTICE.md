# NOTICE: third-party material, data and dependencies

The MIT licence in `LICENSE` covers the original code and documents of this repository. The items below are
not covered by it, or carry their own terms. Every licence named here was read from the source cited next to it
(publisher or registry metadata queried on 2026-11-30, or the installed package metadata), not from memory.

## 1. IEA EBC Annex 71 Twin House data (CC BY-SA 4.0)

Source: M. Kersken and P. Strachan, "Twin House Experiment IEA EBC Annex 71 Validation of Building Energy Simulation
Tools - Specifications and dataset," Fordatis, Fraunhofer-Gesellschaft, 2020, doi: 10.24406/fordatis/76.2.
Licence: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/legalcode), read from the DataCite record of the DOI.

The raw dataset is not in this repository. The following are adaptations of it (aggregated, compared with our model, and
two model inputs of campaign 11B taken from the Annex 71 construction sheet; campaign 15C uses the measured channels aggregated
over the comparison period, the stated sensor accuracies and the off-reading scenarios as intervals) and are shared under CC BY-SA 4.0:

- `results/11/`, `results/12/`, `results/11B/`, `results/15C/`
- `results/11-*.md`, `results/11B-*.md`, `results/12-*.md`, `results/15C-*.md`
- `viz/site/annex71/`, `viz/15C-intervals.png`

Each of the folders `results/11/`, `results/12/`, `results/11B/`, `results/15C/` and `viz/site/annex71/` has a `LICENSE-DATA.md`.
Changes made: the measurements were aggregated and compared with our model; no endorsement by the authors or by IEA EBC is implied.

## 2. CC BY 4.0 papers (values used with citation)

- H.-C. Cheng, C.-L. Ma, and Y.-L. Liu, *Micromachines*, vol. 14, no. 7, Art. no. 1325, 2023, doi: 10.3390/mi14071325.
- C.-P. Hu, M.-H. Shih, C.-C. Hung, and S.-J. Hwang, *Sci. Rep.*, vol. 16, Art. no. 27324, 2026, doi: 10.1038/s41598-026-47275-2.
- C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, and L. Cao, *Materials*, vol. 15, no. 5, Art. no. 1683, 2022, doi: 10.3390/ma15051683.

Licence of all three: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/), read from the Crossref record of each DOI.
Material values are quoted with citation in the campaign reports. The figure images and a text extract of Chen et al. are in
`results/05/paper/` (see the NOTICE file there). `results/14/r2-*.json` hold values read from Fig. 6 of Cheng et al. and Fig. 5
of Hu et al. (CC BY 4.0); the figure images are not included. Changes: pixel readings converted to numbers.
`results/16/r2-fig67.json` holds values read from Figs. 6a and 7 of Cheng et al. (CC BY 4.0); the figure images are not included.
Changes: pixel and by-eye readings converted to numbers.
`results/15A-*.md` and `results/15A/` use values of Chen et al. (CC BY 4.0) as model inputs and compare with their measured
values, quoted with citation; no figure image is added.

## 3. gmsh is not distributed

`scripts/kfloor_bend_mesh.py` (and the `scripts/kfloor_bend*.py` scripts that use it) import `gmsh`. gmsh 4.15.2 (Python wheel)
declares `License: GPLv2+` in its package metadata. Running these scripts needs gmsh, which you install separately; gmsh is not
part of this repository and is not distributed with it. The scripts themselves are under the MIT licence of this repository.

## 4. Runtime dependencies (not distributed)

Installed in the environment the campaigns ran in (`uv` venv, Python 3.12.12), licence from each package's installed metadata:

| Package | Version | Licence (metadata) |
|---|---|---|
| warp-lang | 1.19.0 | Apache-2.0 (the wheel also bundles parts under their own terms, listed in its `licenses/` folder) |
| numpy | 2.5.4 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 |
| scipy | 1.18.1 | BSD licence (classifier "BSD License"; licence text starts "Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers.") |
| sympy | 1.14.0 | BSD |
| mpmath | 1.3.0 (sympy dependency) | BSD |
| gmsh | 4.15.2 | GPLv2+ (see section 3) |
| scikit-fem | 12.0.2 (separate venv, cross-code checks only) | BSD licence (classifier "BSD License") |

Also used, not distributed and not checked against metadata here: Blender (`bpy`, for the rendered stills and clips), R with
`ggplot2`, `jsonlite` and `gghanji` (figures), Node.js and `ffmpeg` (clip build).

## 5. NVIDIA Warp example code

- `scripts/bilayer_gradients.py` records the adjoint of a linear solve on the Warp tape with `tape.record_func`, a pattern adapted from
  `warp/examples/fem/example_elastic_shape_optimization.py` in warp-lang 1.19.0 (SPDX header in that file: "Copyright (c) 2025 NVIDIA
  CORPORATION & AFFILIATES. All rights reserved.", `SPDX-License-Identifier: Apache-2.0`; the package metadata and its `LICENSE.md` give
  Apache-2.0). No file of that example is copied; the idea and the call pattern are used. The Apache-2.0 licence applies to the NVIDIA code.
- `results/run-*.log` (6 files) are console outputs of NVIDIA Warp example scripts (for example `warp/examples/fem/example_diffusion.py`)
  run in the feasibility campaign. They hold timings and module-load messages, no example source code. Apache-2.0 as above, Copyright (c)
  NVIDIA CORPORATION & AFFILIATES.

## 6. Korean journal papers (not open-licensed)

Campaign 11B takes material values and one measured spread from four Korean journal papers (the entries are as cited in
`results/11B-korean-floor.md`):

- J. Cho, B. Park, Y. Lee, and W. Chong, "Experimental study on a low-temperature hot water capillary radiant floor heating system" (in Korean), *Korean J. Air-Cond. Refrig. Eng.*, vol. 30, no. 2, pp. 68-82, 2018, doi: 10.6110/KJACR.2018.30.2.068.
- H.-S. Kim, S.-H. Lee, J.-S. Sun, and J.-M. Kim, "Physical properties of lightweight foamed concrete by lightweight aggregate and foaming agent type" (in Korean), *J. Korea Concr. Inst.*, vol. 28, no. 4, pp. 435-444, 2016, doi: 10.4334/JKCI.2016.28.4.435.
- T.-G. Lee, J.-Y. Lee, M.-J. Song, and S.-W. Kim, "Comparison of thermal characteristics of new Han-ok floor heating for applying modern on-dol system" (in Korean), *J. KIEAE*, vol. 13, no. 3, pp. 61-?, 2013, doi: 10.12813/kieae.2013.13.3.061 (end page not recorded).
- D.-K. Bai, J.-B. Kim, and H.-S. Kim, "Experimental study on consumption of energy and heating efficiency in floor water heating system using ondol panel of double metal rendering" (in Korean), *J. Korea Acad.-Ind. Coop. Soc.*, vol. 13, no. 12, pp. 6167-6175, 2012, doi: 10.5762/KAIS.2012.13.12.6167.

Crossref states no licence for these four records (queried 2026-11-30). Their values and short quotations are used with citation as facts;
no figure, table or text of them is redistributed. The reference titles are as recorded by the campaign and have not been re-checked
against the journals.
