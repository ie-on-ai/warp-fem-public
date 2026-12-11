| quantity | nominal | model interval k = 1 | k = 0.5 | k = 2 | measured interval k = 1 | verdict | k* | U_m* | run reaches measured |
|---|---|---|---|---|---|---|---|---|---|
| P1_total | 184.88 | [133.81, 243.99] | [156.09, 215.33] | [89.262, 285.19] | [164.51, 228.84] | consistent | 0 | 0 | True |
| Tret_mean | 23.976 | [22.64, 25.201] | [23.252, 24.658] | [21.539, 26.286] | [23.593, 23.823] | consistent | 0.00771 | 0 | True |
| flux_mean | 0.93952 | [0.23197, 1.8144] | [0.53671, 1.4025] | [-0.37436, 2.2204] | [1.1269, 2.0455] | consistent | 0 | 0 | True |
| S2_up | 1578.6 | [1151.3, 2045.1] | [1336.4, 1826.2] | [781.18, 2384.4] | [1519.4, 1967] | consistent | 0 | 0 | True |
| S2_down | -791.07 | [-1041.9, -574.96] | [-918.61, -670.48] | [-1217.2, -383.93] | [-1010.4, -788.02] | consistent | 0.0677 | 0 | True |

**The 14 daily heats** (per-day values in `results/15C/private/tables-daily.md`): verdict counts {'consistent': 14}, k* from 0 to 0, largest U_m* 0 kWh, 14 of 14 reached by an actual run.

**Five widest contributions per headline quantity (k = 1, corner contribution lo / hi)**

| quantity | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| P1_total | `Rp` -11.4 / +4.43 | `Rtop` -7.95 / +6.27 | `lam_scr` -5.27 / +4.67 | `room_ref` -4.63 / +4.85 | `L` +0 / +9.22 |
| Tret_mean | `Rp` -0.1 / +0.258 | `Rtop` -0.128 / +0.162 | `flow_gain` -0.136 / +0.132 | `lam_scr` -0.107 / +0.12 | `L` -0.214 / -0 |
| flux_mean | `cell_strat` -0.147 / +0.147 | `th_lev` -0.0298 / +0.122 | `lam_pur2` -0.0781 / +0.0719 | `Rtop` -0.0568 / +0.0721 | `lam_pur1` -0.0659 / +0.06 |
| S2_up | `Rp` -104 / +40.4 | `Rtop` -58.7 / +44.6 | `room_ref` -40.9 / +42.9 | `lam_scr` -43.8 / +38.7 | `flow_gain` -36.6 / +35.4 |
| S2_down | `Rp` -23.4 / +58.9 | `Rtop` -25 / +31.6 | `lam_scr` -22.2 / +24.8 | `L` -40.4 / -0 | `room_ref` -18.1 / +17.3 |

**Runs against the predicted linear corner**

| quantity | linear k = 1 | one-sided k = 1 | observed extremes (n runs) | exceedance lo / hi | inputs with slope asymmetry > 10 % |
|---|---|---|---|---|---|
| P1_total | [136.15, 237.85] | [134.96, 236.66] | [141.65, 242.84] (116) | 0 / 4.99 | lam_conc, rho_scr, c_scr, lam_lev, lam_scr, c_conc, rho_conc, lam_pur1 |
| Tret_mean | [22.695, 25.152] | [22.721, 25.178] | [22.663, 25.065] (116) | 0.0319 / 0 | lam_conc, lam_lev, lam_scr, rho_scr, c_scr, lam_pur1, c_conc, rho_conc |
| flux_mean | [0.2498, 1.6715] | [0.23563, 1.6573] | [0.33465, 1.8108] (116) | 0 / 0.139 | rho_pur1, c_pur1, lam_conc, rho_conc, c_conc, lam_lev, rho_scr, c_scr |
| S2_up | [1178.3, 2005.3] | [1161.2, 1988.3] | [1220.5, 2035.3] (116) | 0 / 30 | rho_scr, c_scr, rho_pur1, c_pur1, lam_conc, lam_lev, lam_scr, rho_conc |
| S2_down | [-1014.9, -583.67] | [-1011.1, -579.9] | [-1037, -607.91] (116) | 22.1 / 0 | rho_conc, c_conc, lam_conc, lam_lev, rho_scr, c_scr, rho_pur1, c_pur1 |
