# Production tilt-scale check: tilt_scale=0.5 (2026-09-21)

D=v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy, context=A, same D/control/seed as production_ipf_ablation_check.py.

## Mean preservation (FAIL)

max abs CPM diff (t1.0 vs t0.5): 5.153832
mean abs CPM diff: 0.323854
per-target cosine sim: min=0.99998998 median=0.99999319

## n_pred

tilt_scale=1.0 (unchanged IPF): median=6136.5
tilt_scale=0.5: median=6125.0, mean=6147.0, min=5298, max=7335
