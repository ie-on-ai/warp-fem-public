# Which modelling approach for which question

A reference for choosing a model class and a method in warp-fem and in the author's separate `physicsnemo` repository (named after, and using, NVIDIA PhysicsNeMo; it is not NVIDIA's project and is not included here). Start from the question: pick the
model class whose "use when" fits it, then the methods that apply. Each row lists what has to exist before the
approach can work and how it usually fails. The last column of the methods table points to our own campaign results.

References were checked on 2026-11-28: every DOI against Crossref (authors, year, venue, pages), the arXiv entry
against arXiv, and the two standards against their publishers' listings.

## Model classes (what the model is)

| Class | Use when the question is about | Needs first | Our tools | What goes wrong | References |
|---|---|---|---|---|---|
| Field model (FEM/FVM, "white-box") | A spatial field where geometry and materials matter: warpage, stress, temperature | Geometry, material properties as numbers, boundary and process conditions | scikit-fem, Warp (`warp.fem`) | Missing inputs decide the result; mesh; nonlinearity | [1] |
| Reduced-order model (projection) | The same equations solved many times, cheaper | A field model and snapshots of it | not used yet | Accuracy outside the snapshot range | [2] |
| Surrogate / emulator (Gaussian process, neural operator) | Many evaluations of one model family: screening, optimisation loops | Hundreds of runs of a trusted model over a fixed range | NVIDIA PhysicsNeMo (FNO, GeoTransolver), used in the author's separate `physicsnemo` repository (not included); the Chebyshev emulator of campaign 09 | Inherits the model's error; unreliable outside its training range; a mean error hides the worst case | [3]; [4]; [5] |
| Hybrid physics-ML | Physics where it is known, learning where it is not | Both a trusted model and data | not used yet | It is unclear which part carries the error | [6] |

## Methods used on those models

| Method | What it does | What goes wrong | References | Our evidence |
|---|---|---|---|---|
| Gradients (adjoint, automatic differentiation) | Sensitivity of every input for about the cost of one extra solve; calibration; inverse design | Gradients of a wrong model; non-smooth responses | [7]; [8] | 02: on CPU, 6.8× faster than central finite differences for 4 parameters and 15× for 9 (`results/02-bilayer-gradients.md`); 03: 11.5× for 7 parameters, one finite-difference step (`results/03-cheng2023-warp.md`). The gain grows with the number of parameters. |
| Calibration with model discrepancy | Fits unknown inputs to measurement | The fit hides model error in the parameters | [9]; [10] | 09 stretch: a shrinkage term missing from the fitting model is absorbed into the die-attach temperature (`results/09-twin-calibration.md` §7). Against measurement: 03 pushes the EMC modulus to its +30 % bound and fails its hold-out; 04 fits a dielectric CTE of 6.66 ppm/K where the source reads 65 and fails its hold-out; 05's elastic fit leaves its ±30 % range (its viscoelastic fit passes the hold-out). |
| Experiment design and identifiability | Chooses informative experiments; finds parameters that no set of experiments can separate | Inseparable pairs reported as "calibrated" | [11]; [12]; [8] | 09: EMC CTE and cure shrinkage cannot be separated at any single temperature, even with all 9 designs; 25 and 150 °C together separate them. Under 09's hashed rule, gradient-chosen experiments need fewer than all 27 candidates but not fewer than random order. |
| Multi-fidelity ranking (screening) | A cheaper model that correlates well with the expensive one ranks designs; the leaders are checked at high fidelity | Correlation assumed, not checked; only top picks built, so a wrong ranking is never seen | [13]; [14]; [15] | Observations on data already seen, not verdicts under a hashed rule. 03 (aligned mesh, die at its real size): TV1 > TV2 > TV3 in model and measurement, largest/smallest 1.39 against 1.30, while the model is 1.7–1.9× high. 05 (viscoelastic model): grinding/moulding ratio 0.674 against 0.699, while the model is 1.6–1.7× high. 04/06 (Hu): signs of the step changes and the orderings of positions match about as often as chance (`results/04-06-hu-trend.md`). |

## Across all of them: verification, validation and intended use

Verification (the equations solved right) is not validation (the right equations, against measurement). The rigour
needed depends on the intended use. Screening needs the model to order the designs and to get the direction of each
change right, and how often it does so is judged against chance (ordinal optimisation, Ho et al. [14]).
NASA-STD-7009B [16] asks that model and real-world sensitivities be correlated (sec. 4.3.5) and similar "in magnitude and
direction" (App. E.4.5), which is what our ratio-of-changes checks test. The bands are our own choices, not taken from
a standard: each campaign's protocol sets them (campaign 11: a model/measured ratio of changes within 0.70 to 1.40 and
a Spearman correlation of at least 0.80).
Prediction needs the magnitudes.

- Oberkampf and Trucano [17]
- NASA-STD-7009B [16], approved 2024-03-05 (domain of validation, intended uses;
  sensitivities sec. 4.3.5 and App. E.4.5, wording checked against the published PDF on 2026-11-29)
- ASME V&V 40-2018 [18]
  (credibility commensurate with the risk of the decision)

## References

[1] A. Rasheed, O. San, and T. Kvamsdal, "Digital Twin: Values, Challenges and Enablers From a Modeling Perspective," *IEEE Access*, vol. 8, pp. 21980–22012, 2020, doi: 10.1109/ACCESS.2020.2970143.

[2] P. Benner, S. Gugercin, and K. Willcox, "A Survey of Projection-Based Model Reduction Methods for Parametric Dynamical Systems," *SIAM Rev.*, vol. 57, no. 4, pp. 483–531, 2015, doi: 10.1137/130932715.

[3] J. Sacks, W. J. Welch, T. J. Mitchell, and H. P. Wynn, "Design and Analysis of Computer Experiments," *Statist. Sci.*, vol. 4, no. 4, pp. 409–423, Nov. 1989, doi: 10.1214/ss/1177012413.

[4] Z. Li *et al.*, "Fourier Neural Operator for Parametric Partial Differential Equations," in *Proc. ICLR*, 2021, arXiv:2010.08895. [details not verified]

[5] M. Zhu, H. Zhang, A. Jiao, G. E. Karniadakis, and L. Lu, "Reliable extrapolation of deep neural operators informed by physics or sparse observations," *Comput. Methods Appl. Mech. Eng.*, vol. 412, Art. no. 116064, Jul. 2023, doi: 10.1016/j.cma.2023.116064.

[6] J. Willard, X. Jia, S. Xu, M. Steinbach, and V. Kumar, "Integrating Scientific Knowledge with Machine Learning for Engineering and Environmental Systems," *ACM Comput. Surv.*, vol. 55, no. 4, pp. 1–37, Apr. 2023, doi: 10.1145/3514228.

[7] M. B. Giles and N. A. Pierce, "An Introduction to the Adjoint Approach to Design," *Flow, Turbul. Combust.*, vol. 65, nos. 3–4, pp. 393–415, Dec. 2000, doi: 10.1023/A:1011430410075.

[8] O. Ghattas and K. Willcox, "Learning physics-based models from data: perspectives from inverse problems and model reduction," *Acta Numer.*, vol. 30, pp. 445–554, May 2021, doi: 10.1017/S0962492921000064.

[9] M. C. Kennedy and A. O'Hagan, "Bayesian Calibration of Computer Models," *J. R. Stat. Soc. B, Stat. Methodol.*, vol. 63, no. 3, pp. 425–464, Sep. 2001, doi: 10.1111/1467-9868.00294.

[10] J. Brynjarsdóttir and A. O'Hagan, "Learning about physical parameters: the importance of model discrepancy," *Inverse Problems*, vol. 30, no. 11, Art. no. 114007, Nov. 2014, doi: 10.1088/0266-5611/30/11/114007.

[11] A. C. Atkinson, A. N. Donev, and R. D. Tobias, *Optimum Experimental Designs, with SAS*. Oxford, U.K.: Oxford Univ. Press, 2007, doi: 10.1093/oso/9780199296590.001.0001.

[12] A. Raue *et al.*, "Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood," *Bioinformatics*, vol. 25, no. 15, pp. 1923–1929, Aug. 2009, doi: 10.1093/bioinformatics/btp358.

[13] J. Xu, S. Zhang, E. Huang, C.-H. Chen, L. H. Lee, and N. Celik, "MO2TOS: Multi-Fidelity Optimization with Ordinal Transformation and Optimal Sampling," *Asia-Pac. J. Oper. Res.*, vol. 33, no. 3, Art. no. 1650017, Jun. 2016, doi: 10.1142/S0217595916500172.

[14] Y.-C. Ho, C. G. Cassandras, C.-H. Chen, and L. Dai, "Ordinal optimisation and simulation," *J. Oper. Res. Soc.*, vol. 51, no. 4, pp. 490–500, Apr. 2000, doi: 10.1057/palgrave.jors.2600906.

[15] B. Peherstorfer, K. Willcox, and M. Gunzburger, "Survey of Multifidelity Methods in Uncertainty Propagation, Inference, and Optimization," *SIAM Rev.*, vol. 60, no. 3, pp. 550–591, 2018, doi: 10.1137/16M1082469.

[16] *Standard for Models and Simulations*, NASA-STD-7009B, NASA, Mar. 2024. [Online]. Available: https://standards.nasa.gov/standard/nasa/nasa-std-7009

[17] W. L. Oberkampf and T. G. Trucano, "Verification and validation in computational fluid dynamics," *Prog. Aerosp. Sci.*, vol. 38, no. 3, pp. 209–272, Apr. 2002, doi: 10.1016/S0376-0421(02)00005-2.

[18] *Assessing Credibility of Computational Modeling through Verification and Validation: Application to Medical Devices*, ASME V&V 40-2018, ASME, 2018.
