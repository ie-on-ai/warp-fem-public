
**Measured reading A**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| W_TV1 | 92.756 | [-356.1, 572.7] | [-134.7, 336] | [-722, 963.6] | [41.95, 58.05] | consistent | 0.0648 | 0 |
| W_TV2 | 78.987 | [-362, 555] | [-144.5, 320.2] | [-720.2, 942.1] | [34.95, 49.05] | consistent | 0.0551 | 0 |
| W_TV3 | 66.99 | [-392.8, 571.4] | [-166.1, 322.6] | [-762.8, 979.6] | [33.95, 42.05] | consistent | 0.0411 | 0 |
| dW_EMC | 13.769 | [0.06637, 24.76] | [6.868, 19.06] | [-13.41, 34.55] | [-7.1, 23.1] | consistent | 0 | 0 |
| dW_die | 11.997 | [-20.24, 34.58] | [-4.324, 23.45] | [-45.02, 50.06] | [-7.1, 15.1] | consistent | 0 | 0 |

**Measured reading B**

| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured | verdict | k* | U_m* |
|---|---|---|---|---|---|---|---|---|
| W_TV1 | 92.756 | [-356.1, 572.7] | [-134.7, 336] | [-722, 963.6] | [49.35, 49.45] | consistent | 0.0842 | 0 |
| W_TV2 | 78.987 | [-362, 555] | [-144.5, 320.2] | [-720.2, 942.1] | [41.15, 41.25] | consistent | 0.073 | 0 |
| W_TV3 | 66.99 | [-392.8, 571.4] | [-166.1, 322.6] | [-762.8, 979.6] | [37.95, 38.05] | consistent | 0.05 | 0 |
| dW_EMC | 13.769 | [0.06637, 24.76] | [6.868, 19.06] | [-13.41, 34.55] | [8.1, 8.3] | consistent | 0.395 | 0 |
| dW_die | 11.997 | [-20.24, 34.58] | [-4.324, 23.45] | [-45.02, 50.06] | [3.1, 3.3] | consistent | 0.261 | 0 |

**Five widest contributions per quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| W_TV1 | `cte_cu` -107 / +107 | `emc_cte` -89 / +89 | `T_bond` -30 / +76.4 | `T_emc` -9.62 / +75.9 | `phi` -76.9 / +3.53 |
| W_TV2 | `cte_cu` -103 / +103 | `emc_cte` -89.6 / +89.6 | `T_bond` -30 / +76.3 | `T_emc` -7.49 / +78.6 | `phi` -76.8 / +3.51 |
| W_TV3 | `cte_cu` -106 / +106 | `emc_cte` -97 / +97 | `T_bond` -32.8 / +83.4 | `T_emc` -4.16 / +88.5 | `phi` -83.6 / +3.33 |
| dW_EMC | `cte_cu` -3.57 / +3.57 | `T_emc` -2.67 / +0 | `cte_si` -0.881 / +0.881 | `E_si` -0.783 / +0.567 | `emc_cte` -0.659 / +0.659 |
| dW_die | `emc_cte` -7.31 / +7.31 | `T_emc` -9.98 / +0 | `T_bond` -7.03 / +2.78 | `phi` -0.176 / +6.74 | `cte_cu` -2.58 / +2.58 |

**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| W_TV1 | [-287.5, 490.8] | [-354.6, 571.2] | [-188.3, 546.1] (102) | 0 / 55.3 | phi, T_sub, E_si, nu_sm, E_cu, emc_E, nu_cu, sm_E |
| W_TV2 | [-292, 469.8] | [-360.6, 553.5] | [-198.7, 527.8] (104) | 0 / 58 | phi, T_sub, E_si, nu_sm, E_cu, emc_E, nu_cu, sm_E |
| W_TV3 | [-313.4, 474.8] | [-391.3, 569.9] | [-223.9, 542.2] (102) | 0 / 67.4 | phi, T_sub, E_si, emc_E, nu_sm, E_cu, nu_cu, sm_E |
| dW_EMC | [1.226, 24.24] | [0.08193, 23.7] | [4.097, 24.74] (96) | 0 / 0.506 | emc_E, phi, E_si, T_sub, E_cu, nu_cu, nu_sm, nu_emc |
| dW_die | [-12.3, 28.69] | [-20.16, 34.5] | [-15.37, 28.37] (96) | 3.06 / 0 | T_sub, emc_E, phi, E_si, nu_emc, nu_si, sub1, nu_sm |
