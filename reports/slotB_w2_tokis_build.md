# Slot B (w=(n/med)^2, clip [0.33,3], energy-normalised) on とき315号 base

## Inputs

- A: m=1.54, CPM D `v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_nb50.npy` sha256 8a15e73e2b433430..., pb D `v11_D_pb_A_nb50.npy`
- B: m=1.595, CPM D `v11_D_final_B_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy` sha256 c0d640e574e1618b..., pb D `v11_D_pb_B_nb50.npy`
- C: m=1.6607, CPM D `v11_D_final_C_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy` sha256 2fd6a74e188f8280..., pb D `v11_D_pb_C_nb50.npy`

## w distribution (per context)

- A: median_norm 24.13, w_p10 0.7491, w_p50 0.8676, w_p90 1.23, w_min 0.5389, w_max 1.648, p90_p10 1.643, clip_lo 0, clip_hi 0, energy_scale 0.8676, norm_max_over_median_before 1.378, norm_max_over_median_after 2.618, energy_check 1
- B: median_norm 24.76, w_p10 0.732, w_p50 0.8607, w_p90 1.188, w_min 0.5253, w_max 1.66, p90_p10 1.623, clip_lo 0, clip_hi 0, energy_scale 0.8607, norm_max_over_median_before 1.389, norm_max_over_median_after 2.678, energy_check 1
- C: median_norm 24.55, w_p10 0.7323, w_p50 0.8557, w_p90 1.208, w_min 0.5211, w_max 1.672, p90_p10 1.649, clip_lo 0, clip_hi 0, energy_scale 0.8557, norm_max_over_median_before 1.398, norm_max_over_median_after 2.731, energy_check 1

## context A
- B 0.212446, claim 0.233762, B/claim 0.9088
- diff-space cos median 1.0000, p10 1.0000, min 0.9990, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999987, min 0.999984 (report only)
- collapse pb max diff 0, max lib rel change 0.0477
- n_pred {'median': 6091.0, 'p90': 6447.4, 'max': 7286.0, 'n_over_2000': 300}
- elapsed 1284s
- GATE: PASS


## context B
- B 0.209083, claim 0.237551, B/claim 0.8802
- diff-space cos median 1.0000, p10 0.9999, min 0.9980, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999957, min 0.999929 (report only)
- collapse pb max diff 0, max lib rel change 0.2897
- n_pred {'median': 5145.0, 'p90': 5579.2, 'max': 6322.0, 'n_over_2000': 300}
- elapsed 1137s
- GATE: PASS


## context C
- B 0.235192, claim 0.263920, B/claim 0.8911
- diff-space cos median 1.0000, p10 1.0000, min 0.9995, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999990, min 0.999987 (report only)
- collapse pb max diff 0, max lib rel change 0.0520
- n_pred {'median': 5661.0, 'p90': 5981.200000000001, 'max': 6761.0, 'n_over_2000': 300}
- elapsed 1219s
- GATE: PASS


## Output
- data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_tokis315-slotB-w2/prediction_v11_topline.h5ad (19.2GB)
- total elapsed 64.9 min
