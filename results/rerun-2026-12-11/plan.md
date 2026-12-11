# Plan: re-run of campaigns 00-07 (written before the first comparison)

Commit 3fcf829. Every run behind results/00..07, one line each: campaign | id | est. peak GB (stored peak x1.2, rounded) | stored wall (s) | command (relative to the workdir; `{out}` = results-rerun/NN) | stored output reproduced.
Estimates come from the stored `.time` files (`/usr/bin/time -l`); 00-02 and some 03 runs have no stored memory figure (estimated, then measured).
Scheduler: `scripts/rerun_sched.py` (new; enforces 45 % free, 24 GB summed estimates, 3 workers x 4 threads, > 8 GB alone with 6 threads, one retry, queue.log lines). It is infrastructure, not a copy.

## jobs-00-02.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 00 | run-diffusion | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_diffusion.py --headless --device cpu --resolution 50 --degree 2` |
| 00 | run-diffusion-warm | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_diffusion.py --headless --device cpu --resolution 50 --degree 2` |
| 00 | run-mixed-elast | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_mixed_elasticity.py --headless --device cpu --resolution 25 --degree 2 --quiet` |
| 00 | run-mixed-elast-warm | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_mixed_elasticity.py --headless --device cpu --resolution 25 --degree 2 --quiet` |
| 00 | run-contact-2 | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_nonconforming_contact.py --headless --device cpu --resolution 32 --num-steps 2` |
| 00 | run-contact-5 | 1 | n/a | `.venv/bin/python .venv/lib/python3.12/site-packages/warp/examples/fem/example_nonconforming_contact.py --headless --device cpu --resolution 32 --num-steps 5` |
| 00 | sketch-thermal-rhs | 1 | n/a | `.venv/bin/python scripts/sketch_thermal_rhs.py` |
| 01 | 01-main-ps-q2 | 2 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4,8,16 --nx-per-k 25 --degree 2 --model plane_stress --cg-max-k 4 --kernel-cache {out}/warp-cache-cold --out {out}/01-main-ps-q2.json` |
| 01 | 01-plane-strain-q2 | 2 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4,8,16 --degree 2 --model plane_strain --no-cg --out {out}/01-plane-strain-q2.json` |
| 01 | 01-q1-locking | 2 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4,8,16,32 --degree 1 --model plane_stress --no-cg --out {out}/01-q1-locking.json` |
| 01 | 01-q1-sweep-length | 1 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,1,1,1,1 --nx 5,10,25,50,100 --degree 1 --model plane_stress --no-cg --out {out}/01-q1-sweep-length.json` |
| 01 | 01-q1-sweep-thickness | 1 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4,8 --nx 50,50,50,50 --degree 1 --model plane_stress --no-cg --out {out}/01-q1-sweep-thickness.json` |
| 01 | 01-q2-nonaligned | 2 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 3,5,9,17,33 --nx 25,50,100,200,400 --degree 2 --model plane_stress --no-cg --uniform --out {out}/01-q2-nonaligned.json` |
| 01 | 01-q2-sweep-length | 1 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,1,1,1,1 --nx 5,10,25,50,100 --degree 2 --model plane_stress --no-cg --out {out}/01-q2-sweep-length.json` |
| 01 | 01-q2-sweep-thickness | 1 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4,8 --nx 50,50,50,50 --degree 2 --model plane_stress --no-cg --out {out}/01-q2-sweep-thickness.json` |
| 01 | 01-thin | 2 | n/a | `.venv/bin/python scripts/bilayer_timoshenko.py --levels 1,2,4 --nx 250,500,1000 --degree 2 --model plane_stress --thin 0.1 --no-cg --out {out}/01-thin.json` |
| 01 | 01-check-roundoff | 2 | n/a | `.venv/bin/python scripts/check_roundoff.py` |
| 01 | 01-profile-cg | 2 | n/a | `.venv/bin/python scripts/profile_cg.py` |
| 01 | 01-check-fp64-literals | 1 | n/a | `.venv/bin/python scripts/check_fp64_literals.py` |
| 02 | 02-main | 2 | n/a | `.venv/bin/python scripts/bilayer_gradients.py --levels 1,2,3,4,5 --fd-steps 1e-3,1e-5 --cg-level1 --newton-level 3 --out {out}/02-main.json` |
| 02 | 02-fd-step-sweep | 2 | n/a | `.venv/bin/python scripts/bilayer_gradients.py --levels 2,3 --fd-steps 1e-2,1e-3,1e-4,1e-5,1e-6,1e-7 --out {out}/02-fd-step-sweep.json` |
| 02 | 02-cold-compile | 2 | n/a | `.venv/bin/python scripts/bilayer_gradients.py --levels 1 --kernel-cache {out}/warp-cache-cold2 --out {out}/02-cold-compile.json` |
| 02 | 02-cg-adjoint-timing | 2 | n/a | `.venv/bin/python scripts/time_cg_adjoint.py` |
| 02 | 02-check-log-quiet-none | 1 | n/a | `.venv/bin/python scripts/check_log_quiet.py none` |
| 02 | 02-check-log-quiet-quiet | 1 | n/a | `.venv/bin/python scripts/check_log_quiet.py quiet` |
| 02 | 02-check-log-quiet-log | 1 | n/a | `.venv/bin/python scripts/check_log_quiet.py log` |

## jobs-03a.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 03 | timing-n12-TV1 | 3 | n/a | `.venv/bin/python scripts/cheng_timing.py {out}/timing-n12-TV1.json aligned:12:1 TV1` |
| 03 | skfem-ref-n12 | 3 | n/a | `../physicsnemo/.venv/bin/python scripts/cheng_skfem_reference.py 12 0.15 {out}/skfem-ref-n12.npz` |
| 03 | crosscheck-n12 | 3 | n/a | `.venv/bin/python scripts/cheng_crosscheck.py 12 {out}/skfem-ref-n12.npz {out}/crosscheck-n12.json` |
| 03 | solver-roundoff-n12 | 3 | n/a | `.venv/bin/python scripts/cheng_solver_roundoff.py 12` |
| 03 | staged-check | 2 | n/a | `.venv/bin/python scripts/cheng_staged_check.py {out}/staged-check.json` |
| 03 | poisson-edge | 2 | n/a | `.venv/bin/python scripts/cheng_poisson_edge.py` |
| 03 | check-field-grad | 1 | n/a | `.venv/bin/python scripts/check_field_grad.py` |
| 03 | gradients-n12-TV1 | 3 | n/a | `.venv/bin/python scripts/cheng_gradients.py {out}/gradients-n12-TV1.json aligned:12:1 TV1` |
| 03 | gradients-n12-TV2 | 3 | n/a | `.venv/bin/python scripts/cheng_gradients.py {out}/gradients-n12-TV2.json aligned:12:1 TV2` |
| 03 | gradients-n12-TV3 | 3 | n/a | `.venv/bin/python scripts/cheng_gradients.py {out}/gradients-n12-TV3.json aligned:12:1 TV3` |
| 03 | struct-pitfall | 3 | n/a | `.venv/bin/python scripts/cheng_struct_pitfall.py` |
| 03 | calib-A | 3 | n/a | `.venv/bin/python scripts/cheng_calibrate.py {out}/calib-A.json A emc_cte,emc_E 0.7 1.3` |
| 03 | calib-B | 3 | n/a | `.venv/bin/python scripts/cheng_calibrate.py {out}/calib-B.json B emc_cte,emc_E 0.7 1.3` |
| 03 | valley-posthoc | 2 | n/a | `.venv/bin/python scripts/rerun_cheng_valley_posthoc.py {out}/valley-posthoc.json` |

## jobs-04.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 04 | staged-check | 3 | n/a | `.venv/bin/python scripts/hu_staged_check.py {out}/staged-check.json` |
| 04 | P-h50 | 1.5 | n/a | `.venv/bin/python scripts/hu_run.py forward P 50 results-rerun/04/runs/P-h50.json nzg=1 degree=2 thin_et=1` |
| 04 | P-h35.355 | 2 | n/a | `.venv/bin/python scripts/hu_run.py forward P 35.355 results-rerun/04/runs/P-h35.355.json nzg=1 degree=2 thin_et=1` |
| 04 | P-h25 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P 25 results-rerun/04/runs/P-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | P-cu230-h25 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P-cu230 25 results-rerun/04/runs/P-cu230-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | P-whole-h25 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P-whole 25 results-rerun/04/runs/P-whole-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | paper-actual-h25 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward paper-actual 25 results-rerun/04/runs/paper-actual-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | paper-actual-whole-h25 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward paper-actual-whole 25 results-rerun/04/runs/paper-actual-whole-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | P-h25-thinet0.1 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P 25 results-rerun/04/runs/P-h25-thinet0.1.json nzg=1 degree=2 thin_et=0.1` |
| 04 | P-h25-thinet10 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P 25 results-rerun/04/runs/P-h25-thinet10.json nzg=1 degree=2 thin_et=10` |
| 04 | P-h25-nzg2 | 3 | n/a | `.venv/bin/python scripts/hu_run.py forward P 25 results-rerun/04/runs/P-h25-nzg2.json nzg=2 degree=2 thin_et=1` |
| 04 | paper-actual-Q1-h10 | 4 | n/a | `.venv/bin/python scripts/hu_run.py forward paper-actual 10 results-rerun/04/runs/paper-actual-Q1-h10.json nzg=4 degree=1 thin_et=1` |
| 04 | paper-actual-Q1-h9 | 4 | n/a | `.venv/bin/python scripts/hu_run.py forward paper-actual 9 results-rerun/04/runs/paper-actual-Q1-h9.json nzg=4 degree=1 thin_et=1` |
| 04 | paper-actual-Q1-h8 | 4 | n/a | `.venv/bin/python scripts/hu_run.py forward paper-actual 8 results-rerun/04/runs/paper-actual-Q1-h8.json nzg=4 degree=1 thin_et=1` |
| 04 | mem-P-h25 | 3 | 43.04 | `.venv/bin/python scripts/hu_run.py forward P 25 results-rerun/04/runs/mem-P-h25.json nzg=1 degree=2 thin_et=1` |
| 04 | P-h17.678 | 7 | n/a | `.venv/bin/python scripts/hu_run.py forward P 17.678 results-rerun/04/runs/P-h17.678.json nzg=1 degree=2 thin_et=1` |
| 04 | mem-P-h17.678 | 7 | 142.50 | `.venv/bin/python scripts/hu_run.py forward P 17.678 results-rerun/04/runs/mem-P-h17.678.json nzg=1 degree=2 thin_et=1` |
| 04 | crosscheck-export-h50 | 3 | n/a | `.venv/bin/python scripts/hu_crosscheck_export.py {out}/crosscheck-P-h50.npz 50` |
| 04 | skfem-ref-P-h50 | 3 | n/a | `../physicsnemo/.venv/bin/python scripts/hu_skfem_reference.py {out}/crosscheck-P-h50.npz {out}/skfem-ref-P-h50.json` |
| 04 | solver-diag | 8.5 | 151.14 | `.venv/bin/python scripts/hu_solver_diag.py {out}/solver-diag.json` |
| 04 | gradients-P-h25 | 10 | 813.85 | `.venv/bin/python scripts/hu_gradients.py {out}/gradients-P-h25.json 25` |

## jobs-05.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 05 | ve-verify | 1 | 1.28 | `.venv/bin/python scripts/chen_ve_verify.py {out}/ve-verify.json` |
| 05 | smoke-check-n4 | 1 | 12.92 | `.venv/bin/python scripts/chen_staged_check.py {out}/smoke-check-n4.json 4` |
| 05 | check-n8 | 1.5 | 27.12 | `.venv/bin/python scripts/chen_staged_check.py {out}/check-n8.json 8` |
| 05 | check-n12 | 2 | 69.93 | `.venv/bin/python scripts/chen_staged_check.py {out}/check-n12.json 12` |
| 05 | timing-n12 | 3 | 108.77 | `.venv/bin/python scripts/chen_timing.py {out}/timing-n12.json 12 60` |
| 05 | patch-h3 | 3.5 | 98.05 | `.venv/bin/python scripts/chen_patch_check.py {out}/patch-h3.json 3` |
| 05 | patch-h2 | 3.5 | 92.50 | `.venv/bin/python scripts/chen_patch_check.py {out}/patch-h2.json 2` |
| 05 | patch-h1.5 | 6.0 | 185.07 | `.venv/bin/python scripts/chen_patch_check.py {out}/patch-h1.5.json 1.5` |
| 05 | P-el-n16 | 2.5 | 29.42 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n16 mode=el n=16 keep=1` |
| 05 | P-ve-n16 | 5.0 | 316.24 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n16 mode=ve n=16 ncool=120 keep=1` |
| 05 | P-el-n16-a0 | 2.5 | 29.97 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n16-a0 mode=el n=16 a_emc1=0` |
| 05 | P-ve-n16-a0 | 6.0 | 318.08 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n16-a0 mode=ve n=16 ncool=120 a_emc1=0` |
| 05 | R-pi-r16-el | 2.0 | 7.57 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r16-el mode=el n=16 hist=paper-pi stack=r16` |
| 05 | R-pi-r16ox-el | 2.0 | 7.59 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r16ox-el mode=el n=16 hist=paper-pi stack=r16ox` |
| 05 | R-pi-r12ox-el | 2.0 | 7.57 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r12ox-el mode=el n=16 hist=paper-pi stack=r12ox` |
| 05 | R-mould-r16-el | 2.5 | 14.64 | `.venv/bin/python scripts/rerun_chen_run.py R-mould-r16-el mode=el n=16 hist=paper-mould stack=r16` |
| 05 | R-pi-r16-ve | 4.5 | 80.96 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r16-ve mode=ve n=16 ncool=120 hist=paper-pi stack=r16` |
| 05 | R-pi-r16ox-ve | 5.0 | 85.40 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r16ox-ve mode=ve n=16 ncool=120 hist=paper-pi stack=r16ox` |
| 05 | R-pi-r12ox-ve | 5.0 | 83.68 | `.venv/bin/python scripts/rerun_chen_run.py R-pi-r12ox-ve mode=ve n=16 ncool=120 hist=paper-pi stack=r12ox` |
| 05 | R-mould-r16-ve | 5.0 | 121.48 | `.venv/bin/python scripts/rerun_chen_run.py R-mould-r16-ve mode=ve n=16 ncool=120 hist=paper-mould stack=r16` |
| 05 | P-ve-n16-full | 5.5 | 495.61 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n16-full mode=ve n=16 ncool=120 hist=full` |
| 05 | P-el-n8 | 1.0 | 6.81 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n8 mode=el n=8` |
| 05 | P-el-n12 | 1.5 | 17.17 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n12 mode=el n=12` |
| 05 | P-el-n24 | 5.5 | 87.04 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n24 mode=el n=24` |
| 05 | P-ve-n8 | 1.5 | 68.92 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n8 mode=ve n=8 ncool=120` |
| 05 | P-ve-n12 | 3.0 | 176.24 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12 mode=ve n=12 ncool=120` |
| 05 | P-el-n12-z2 | 3.0 | 47.13 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n12-z2 mode=el n=12 nel_c1=2 nel_mould=2` |
| 05 | P-el-n12-g3 | 1.5 | 28.48 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n12-g3 mode=el n=12 nz_gauss=3` |
| 05 | P-ve-n12-z2 | 6.0 | 367.90 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12-z2 mode=ve n=12 ncool=120 nel_c1=2 nel_mould=2` |
| 05 | P-ve-n12-g3 | 3.5 | 246.95 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12-g3 mode=ve n=12 ncool=120 nz_gauss=3` |
| 05 | P-ve-n12-c30 | 3.0 | 95.27 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12-c30 mode=ve n=12 ncool=30` |
| 05 | P-ve-n12-c60 | 3.0 | 128.60 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12-c60 mode=ve n=12 ncool=60` |
| 05 | P-ve-n12-c240 | 3.0 | 301.01 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n12-c240 mode=ve n=12 ncool=240` |
| 05 | B-el-embedded | 1.5 | 19.26 | `.venv/bin/python scripts/rerun_chen_run.py B-el-embedded mode=el n=12 films=embedded` |
| 05 | B-el-fcu0 | 1.5 | 18.95 | `.venv/bin/python scripts/rerun_chen_run.py B-el-fcu0 mode=el n=12 f_cu=0` |
| 05 | B-el-fcu0.6 | 1.5 | 19.03 | `.venv/bin/python scripts/rerun_chen_run.py B-el-fcu0.6 mode=el n=12 f_cu=0.6` |
| 05 | B-el-ox300 | 1.5 | 23.18 | `.venv/bin/python scripts/rerun_chen_run.py B-el-ox300 mode=el n=12 ox_T=300` |
| 05 | B-el-cu120 | 1.5 | 23.26 | `.venv/bin/python scripts/rerun_chen_run.py B-el-cu120 mode=el n=12 cu_T=120` |
| 05 | B-el-grind375 | 1.5 | 27.49 | `.venv/bin/python scripts/rerun_chen_run.py B-el-grind375 mode=el n=12 grind_h=0.375` |
| 05 | B-ve-embedded | 3.5 | 187.39 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-embedded mode=ve n=12 ncool=120 films=embedded` |
| 05 | B-ve-fcu0 | 3.0 | 187.29 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-fcu0 mode=ve n=12 ncool=120 f_cu=0` |
| 05 | B-ve-fcu0.6 | 2.5 | 189.60 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-fcu0.6 mode=ve n=12 ncool=120 f_cu=0.6` |
| 05 | B-ve-ox300 | 3.5 | 222.68 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-ox300 mode=ve n=12 ncool=120 ox_T=300` |
| 05 | B-ve-cu120 | 3.5 | 214.74 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-cu120 mode=ve n=12 ncool=120 cu_T=120` |
| 05 | B-ve-grind375 | 3.0 | 201.17 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-grind375 mode=ve n=12 ncool=120 grind_h=0.375` |
| 05 | B-ve-cool10min | 3.0 | 183.60 | `.venv/bin/python scripts/rerun_chen_run.py B-ve-cool10min mode=ve n=12 ncool=120 cool_emc=600` |
| 05 | V-emc2 | 3.0 | 183.03 | `.venv/bin/python scripts/rerun_chen_run.py V-emc2 mode=ve n=12 ncool=120 a_emc1=8e-6 a_emc2=30e-6` |
| 05 | V-emc3 | 3.0 | 181.42 | `.venv/bin/python scripts/rerun_chen_run.py V-emc3 mode=ve n=12 ncool=120 a_emc1=10e-6 a_emc2=40e-6` |
| 05 | V-mould400 | 3.0 | 184.32 | `.venv/bin/python scripts/rerun_chen_run.py V-mould400 mode=ve n=12 ncool=120 mould_h=0.400` |
| 05 | V-mould450 | 3.0 | 187.37 | `.venv/bin/python scripts/rerun_chen_run.py V-mould450 mode=ve n=12 ncool=120 mould_h=0.450` |
| 05 | V-mould550 | 3.0 | 188.96 | `.venv/bin/python scripts/rerun_chen_run.py V-mould550 mode=ve n=12 ncool=120 mould_h=0.550` |
| 05 | V-mould700 | 3.0 | 185.12 | `.venv/bin/python scripts/rerun_chen_run.py V-mould700 mode=ve n=12 ncool=120 mould_h=0.700` |
| 05 | D-si700 | 1.5 | 23.61 | `.venv/bin/python scripts/rerun_chen_run.py D-si700 mode=el n=12 hist=debond carrier2=si t_c2=0.7` |
| 05 | D-si800 | 1.5 | 23.32 | `.venv/bin/python scripts/rerun_chen_run.py D-si800 mode=el n=12 hist=debond carrier2=si t_c2=0.8` |
| 05 | D-si900 | 1.5 | 23.19 | `.venv/bin/python scripts/rerun_chen_run.py D-si900 mode=el n=12 hist=debond carrier2=si t_c2=0.9` |
| 05 | D-si1000 | 1.5 | 23.16 | `.venv/bin/python scripts/rerun_chen_run.py D-si1000 mode=el n=12 hist=debond carrier2=si t_c2=1.0` |
| 05 | D-gl700 | 1.5 | 23.00 | `.venv/bin/python scripts/rerun_chen_run.py D-gl700 mode=el n=12 hist=debond carrier2=glass t_c2=0.7` |
| 05 | D-gl800 | 1.5 | 23.54 | `.venv/bin/python scripts/rerun_chen_run.py D-gl800 mode=el n=12 hist=debond carrier2=glass t_c2=0.8` |
| 05 | D-gl900 | 1.5 | 22.87 | `.venv/bin/python scripts/rerun_chen_run.py D-gl900 mode=el n=12 hist=debond carrier2=glass t_c2=0.9` |
| 05 | D-gl1000 | 1.5 | 22.94 | `.venv/bin/python scripts/rerun_chen_run.py D-gl1000 mode=el n=12 hist=debond carrier2=glass t_c2=1.0` |
| 05 | S-shift+ | 3.0 | 187.09 | `.venv/bin/python scripts/rerun_chen_run.py S-shift+ mode=ve n=12 ncool=120 emc_shift=0.25` |
| 05 | S-shift- | 3.0 | 191.30 | `.venv/bin/python scripts/rerun_chen_run.py S-shift- mode=ve n=12 ncool=120 emc_shift=-0.25` |
| 05 | S-shift+h | 3.0 | 188.13 | `.venv/bin/python scripts/rerun_chen_run.py S-shift+h mode=ve n=12 ncool=120 emc_shift=0.125` |
| 05 | S-shift-h | 3.0 | 190.77 | `.venv/bin/python scripts/rerun_chen_run.py S-shift-h mode=ve n=12 ncool=120 emc_shift=-0.125` |
| 05 | S-slope+ | 3.0 | 185.66 | `.venv/bin/python scripts/rerun_chen_run.py S-slope+ mode=ve n=12 ncool=120 emc_slope=1.05` |
| 05 | S-slope- | 3.0 | 189.89 | `.venv/bin/python scripts/rerun_chen_run.py S-slope- mode=ve n=12 ncool=120 emc_slope=0.95` |
| 05 | S-Escale+ | 2.5 | 184.43 | `.venv/bin/python scripts/rerun_chen_run.py S-Escale+ mode=ve n=12 ncool=120 emc_Escale=1.05` |
| 05 | S-Escale- | 3.0 | 186.05 | `.venv/bin/python scripts/rerun_chen_run.py S-Escale- mode=ve n=12 ncool=120 emc_Escale=0.95` |
| 05 | S-a1+ | 3.0 | 185.34 | `.venv/bin/python scripts/rerun_chen_run.py S-a1+ mode=ve n=12 ncool=120 a_emc1=7.35e-6` |
| 05 | S-a1- | 3.0 | 184.79 | `.venv/bin/python scripts/rerun_chen_run.py S-a1- mode=ve n=12 ncool=120 a_emc1=6.65e-6` |
| 05 | S-diet+ | 3.0 | 185.69 | `.venv/bin/python scripts/rerun_chen_run.py S-diet+ mode=ve n=12 ncool=120 die_t_scale=1.01` |
| 05 | S-diet- | 3.0 | 182.10 | `.venv/bin/python scripts/rerun_chen_run.py S-diet- mode=ve n=12 ncool=120 die_t_scale=0.99` |
| 05 | S-diet+h | 3.0 | 187.59 | `.venv/bin/python scripts/rerun_chen_run.py S-diet+h mode=ve n=12 ncool=120 die_t_scale=1.005` |
| 05 | S-diet-h | 3.0 | 186.99 | `.venv/bin/python scripts/rerun_chen_run.py S-diet-h mode=ve n=12 ncool=120 die_t_scale=0.995` |
| 05 | S-pishift+ | 3.0 | 185.50 | `.venv/bin/python scripts/rerun_chen_run.py S-pishift+ mode=ve n=12 ncool=120 pi_shift=0.25` |
| 05 | S-pishift- | 3.0 | 187.50 | `.venv/bin/python scripts/rerun_chen_run.py S-pishift- mode=ve n=12 ncool=120 pi_shift=-0.25` |
| 05 | P-ve-n24 | 11.5 | 1002.74 | `.venv/bin/python scripts/rerun_chen_run.py P-ve-n24 mode=ve n=24 ncool=120` |
| 05 | P-el-n32 | 8.5 | 170.65 | `.venv/bin/python scripts/rerun_chen_run.py P-el-n32 mode=el n=32` |
| 05 | patch-h1.0 | 8.6 | 341.29 | `.venv/bin/python scripts/chen_patch_check.py {out}/patch-h1.0.json 1.0` |
| 05 | patch-ve-h3 | 10.0 | 1170.75 | `.venv/bin/python scripts/chen_patch_check.py {out}/patch-ve-h3.json 3.0 ve` |

## jobs-06.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 06 | nl-q-h5 | 6.5 | 4126.47 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h5.json h=5 supports=1 supsteps=5 eig=0` |
| 06 | nl-q-h10 | 2 | 1293.24 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h10.json h=10 supports=1 save=results-rerun/06/nl-q-h10.npz` |
| 06 | nl-full-h20-eig | 2.5 | 706.20 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-full-h20-eig.json h=20 full=1 eigstep=1` |
| 06 | nl-q-h10-kc10-all | 2 | 1459.70 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h10-kc10-all.json h=10 supports=1 kc=10 eig=0` |
| 06 | nl-q-h10-kc10 | 2 | 800.54 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h10-kc10.json h=10 supports=1 kc=10 supsteps=5 eig=0` |
| 06 | nl-full-h20-imp | 2.5 | 334.13 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-full-h20-imp.json h=20 full=1 imp=0.001 save=results-rerun/06/nl-full-h20-imp.npz` |
| 06 | nl-full-h20-sup | 2.5 | 824.97 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-full-h20-sup.json h=20 full=1 supports=1 supsteps=45 eig=0` |
| 06 | nl-full-h20 | 2.5 | 328.70 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-full-h20.json h=20 full=1 save=results-rerun/06/nl-full-h20.npz` |
| 06 | nl-q-h20 | 1 | 241.24 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h20.json h=20 supports=1` |
| 06 | nl-q-h40 | 1 | 43.06 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-q-h40.json h=40 supports=1 save=results-rerun/06/nl-q-h40.npz` |
| 06 | nl-P-q-h25-alpha1e-3 | 1 | n/a | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-P-q-h25-alpha1e-3.json h=25 alpha=1e-3 eig=0` |
| 06 | nl-P-q-h25-alpha1e-4 | 1 | 5.72 | `.venv/bin/python scripts/hu_nl_run.py path {out}/nl-P-q-h25-alpha1e-4.json h=25 alpha=1e-4 eig=0` |
| 06 | lin-P-q-h25 | 1 | n/a | `.venv/bin/python scripts/hu_nl_run.py path {out}/lin-P-q-h25.json h=25 linear=1 eig=0` |
| 06 | lin-Pwhole-nu03-q-h25 | 1 | 4.06 | `.venv/bin/python scripts/hu_nl_run.py path {out}/lin-Pwhole-nu03-q-h25.json h=25 linear=1 whole=1 nu=0.3 eig=0` |
| 06 | laminate | 1 | n/a | `.venv/bin/python scripts/hu_nl_laminate_table.py {out}/laminate.json` |
| 06 | selftest | 1 | n/a | `.venv/bin/python scripts/hu_nl_selftest.py {out}/selftest.json` |
| 06 | verify-square | 3 | n/a | `.venv/bin/python scripts/hu_nl_verify.py {out}/verify-square.json` |
| 06 | nl-branches-h10 | 2 | 601.63 | `.venv/bin/python scripts/rerun_hu_nl_branches.py {out}/nl-branches-h10.json h=10` |
| 06 | nl-export-render | 2.5 | 617.02 | `.venv/bin/python scripts/hu_nl_export_render.py results-rerun/06/viz/hu-nl-render.npz h=10` |

## jobs-07.txt

| NN | id | est GB | stored wall s | command |
|---|---|---|---|---|
| 07 | small-el-h10 | 2.0 | 55.17 | `.venv/bin/python scripts/rerun_chen_nl_run.py small-el-h10 mode=el h=10 alpha=1e-3 imp=0` |
| 07 | small-ve-h10 | 2.5 | 79.40 | `.venv/bin/python scripts/rerun_chen_nl_run.py small-ve-h10 mode=ve h=10 alpha=1e-3 imp=0` |
| 07 | lin-el-h7.5 | 3.5 | 85.27 | `.venv/bin/python scripts/rerun_chen_nl_run.py lin-el-h7.5 mode=el h=7.5 linear=1 imp=0` |
| 07 | lin-ve-h7.5 | 4.0 | 114.31 | `.venv/bin/python scripts/rerun_chen_nl_run.py lin-ve-h7.5 mode=ve h=7.5 linear=1 imp=0` |
| 07 | nl-el-h7.5 | 4.0 | 433.11 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-el-h7.5 mode=el h=7.5 supports=1 save=1` |
| 07 | nl-ve-h7.5 | 5.0 | 443.16 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-ve-h7.5 mode=ve h=7.5 supports=1 save=1` |
| 07 | nl-el-h15 | 1.0 | 45.24 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-el-h15 mode=el h=15` |
| 07 | nl-el-h10 | 2.5 | 207.63 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-el-h10 mode=el h=10 supports=1` |
| 07 | nl-el-h10-k10 | 2.5 | 211.33 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-el-h10-k10 mode=el h=10 supports=1 kc=100 kpin=1e6` |
| 07 | nl-ve-h15 | 1.0 | 46.11 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-ve-h15 mode=ve h=15` |
| 07 | nl-ve-h10 | 2.0 | 111.18 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-ve-h10 mode=ve h=10` |
| 07 | nl-ve-h10-c120 | 2.5 | 198.93 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-ve-h10-c120 mode=ve h=10 ncool=120` |
| 07 | lin-el-h10 | 1.5 | 40.55 | `.venv/bin/python scripts/rerun_chen_nl_run.py lin-el-h10 mode=el h=10 linear=1 imp=0` |
| 07 | lin-ve-h10 | 2.5 | 54.69 | `.venv/bin/python scripts/rerun_chen_nl_run.py lin-ve-h10 mode=ve h=10 linear=1 imp=0` |
| 07 | verify-disc-h15 | 1.0 | 8.14 | `.venv/bin/python scripts/chen_nl_verify.py {out}/verify-disc-h15.json 15` |
| 07 | verify-disc-h10 | 1.0 | 19.32 | `.venv/bin/python scripts/chen_nl_verify.py {out}/verify-disc-h10.json 10` |
| 07 | verify-disc-h7.5 | 2.5 | 41.01 | `.venv/bin/python scripts/chen_nl_verify.py {out}/verify-disc-h7.5.json 7.5` |
| 07 | verify-disc-h5 | 7.0 | 113.56 | `.venv/bin/python scripts/chen_nl_verify.py {out}/verify-disc-h5.json 5` |
| 07 | fig-shape | 2 | n/a | `.venv/bin/python scripts/chen_nl_fig10.py {out}/fig-shape.json` |
| 07 | nl-el-h5 | 8.5 | 617.13 | `.venv/bin/python scripts/rerun_chen_nl_run.py nl-el-h5 mode=el h=5` |

## Planned but not started (decided before any run; reasons)
- 04 (RELEASED 2026-12-11): `P-h12.5`, `paper-actual-h12.5`, `paper-eqref-h12.5`, `paper-avgref-h12.5`, `P-h12.5-dielcte0` were first not planned (stored peak 14.96 GB, above the 12 GB budget). The author decided on 2026-12-11 (relayed by the main session) that they may run alone at an estimated peak up to 30 GB (estimate 18 GB = 14.96 x 1.2, 6 threads, 45 % free, after all other solves and before Blender). They are queued in `jobs-h125.txt` together with their consequences: `hu_compare` (04 reporting-mesh table and trend), `hu_nl_compare` (06, which reads P-h12.5 as the linear reference; its earlier 06 summary, made from the stored P-h12.5.json, is kept as `06/summary.pre-h125.*`), and the 04 Blender still and clip. protocol.md does not name these runs; it is unchanged. A guard kill or a measured peak above 30 GB counts as failed, no retry at the same size.
- 04: `staged-check-scaledLU` and `staged-check-solid-films`: `scripts/hu_staged_check.py` has no flag or variant for them (they were run with code that is not in the commit); not run.
- 00: the default 50-step contact example (killed after more than 10 min, no result) is not re-run.
- 07: `lin-el-h15`, `small-el-h10-imp1um`, `small-ve-h10-killed`, `test-sup-el-h15` (set aside in the report, not part of any table): not run.

## Script copies (`results-rerun/make_copies.py`; each differs from its original only in the output path or the own-campaign input path)
`scripts/rerun_cheng_valley_posthoc.py`, `rerun_cheng_export_render.py`, `rerun_chen_run.py`, `rerun_chen_summary.py`, `rerun_chen_export_render.py`, `rerun_chen_nl_run.py`, `rerun_chen_nl_summary.py`, `rerun_chen_nl_export_render.py`, `rerun_hu_compare.py`, `rerun_hu_nl_compare.py`, `rerun_hu_nl_branches.py`. Blender scripts: copies are added when the renders start (they read a fixed `viz/*.npz`).


## Added 2026-12-11 (script copies): `rerun_hu_export_render.py`, `rerun_render_blender_hu.py`; `rerun_hu_nl_compare.py` regenerated to read results-rerun/04/runs/P-h12.5.json.
