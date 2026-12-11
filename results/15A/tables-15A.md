| quantity | measured (mm) | nominal | model interval k = 1 | k = 0.5 | k = 2 | verdict | k* | U_m* | a run in the measured interval | runs bracket it |
|---|---|---|---|---|---|---|---|---|---|---|
| step1 | [0.1595, 0.1605] | 0.12844 | [-0.1641, 1.579] | [-0.01781, 0.4099] | [-0.3541, 1.579] | consistent | 0.0552 | 0 | no (nearest 0.1557, 15A-rv13) | yes |
| step2 | [0.8865, 0.8875] | 1.4924 | [-1.383, 7.4] | [0.05403, 3.251] | [-4.139, 7.644] | consistent | 0.21 | 0 | no (nearest 0.8926, 15A-rv15) | yes |
| step3 | [0.6195, 0.6205] | 1.0056 | [-1.04, 5.686] | [-0.01762, 2.307] | [-2.972, 5.686] | consistent | 0.188 | 0 | no (nearest 0.6595, 15A-emc_a1-lo) | yes |

**Five widest contributions per quantity (k = 1, corner contribution lo / hi, mm)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| step1 | `cu_T` +0 / +0.285 | `ox_T` -0.102 / -0 | `si_E` -0.0413 / +0.0535 | `pi_a` -0.0407 / +0.0407 | `pi_Efac` -0.0385 / +0.0385 |
| step2 | `emc_a1` -0.691 / +0.691 | `si_E` -0.328 / +0.395 | `emc_Efac` -0.307 / +0.286 | `si_a` -0.262 / +0.262 | `f_cu` -0.206 / +0.208 |
| step3 | `emc_a1` -0.346 / +0.346 | `si_E` -0.28 / +0.352 | `emc_Efac` -0.176 / +0.172 | `f_cu` -0.15 / +0.152 | `cu_T` +0 / +0.285 |

**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed run extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| step1 | [-0.1641, 0.6771] | [-0.1498, 0.6914] | [-0.08852, 1.579] (125) | 0 / 0.901 | uf_Ez, die3_sx, die3_sy, uf_Exy, pkg, uf_Gz, die1_sy, t_heat, grind_h, uf_nu |
| step2 | [-1.383, 4.952] | [-1.327, 5.007] | [-0.3531, 7.4] (125) | 0 / 2.45 | grind_h, t_heat, uf_Gz, si_E, uf_nu, cu_nu, pi_nu, sio2_nu, emc_nu, emc_Efac |
| step3 | [-1.04, 3.525] | [-0.9577, 3.608] | [-0.2647, 5.685] (125) | 0 / 2.16 | t_heat, si_E, uf_nu, cu_nu, pi_nu, sio2_nu, emc_nu, grind_h |
