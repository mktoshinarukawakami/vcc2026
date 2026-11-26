# Target-expression gain (alpha 0.5, geo reference) on the とき315号 base

## Inputs
- A: m=1.54, CPM D `v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_nb50.npy` sha256 8a15e73e2b433430..., pb D `v11_D_pb_A_nb50.npy`, parent B 0.222632
- B: m=1.595, CPM D `v11_D_final_B_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy` sha256 c0d640e574e1618b..., pb D `v11_D_pb_B_nb50.npy`, parent B 0.225805
- C: m=1.6607, CPM D `v11_D_final_C_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy` sha256 2fd6a74e188f8280..., pb D `v11_D_pb_C_nb50.npy`, parent B 0.250743

## Weights
- A: w p1/p10/p50/p90/p99 0.62 / 0.80 / 1.11 / 1.62 / 2.30; at lower clip 1, at upper clip 1
- B: w p1/p10/p50/p90/p99 0.45 / 0.70 / 0.94 / 1.28 / 1.86; at lower clip 2, at upper clip 1
- C: w p1/p10/p50/p90/p99 0.56 / 0.69 / 0.95 / 1.37 / 2.10; at lower clip 1, at upper clip 1

## context A
- render 1: pb amp 0.5133 (= PB_RATIO x 1.5400), B 0.334756 (+50.36% vs parent), claim 0.233762; render 2: pb amp 0.4186 (= PB_RATIO x 1.2559), B 0.222965 (+0.15% vs parent), claim 0.233762
- final B/claim 0.9538 (parent: A 0.9524 / B 0.9506 / C 0.9501)
- diff-space cos median 1.0000, p10 0.9999, min 0.9982, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999987, min 0.999984
- collapse pb max diff 0
- n_pred {'median': 6097.0, 'p90': 6432.3, 'max': 7255.0, 'n_over_2000': 300}
- elapsed 1693s
- GATE: PASS


## context B
- render 1: pb amp 0.5317 (= PB_RATIO x 1.5950), B 0.229861 (+1.80% vs parent), claim 0.237551; render 2: pb amp 0.5270 (= PB_RATIO x 1.5809), B 0.225823 (+0.01% vs parent), claim 0.237551
- final B/claim 0.9506 (parent: A 0.9524 / B 0.9506 / C 0.9501)
- diff-space cos median 1.0000, p10 0.9999, min 0.9991, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999958, min 0.999938
- collapse pb max diff 0
- n_pred {'median': 5137.0, 'p90': 5564.7, 'max': 6229.0, 'n_over_2000': 300}
- elapsed 1480s
- GATE: PASS


## context C
- render 1: pb amp 0.5536 (= PB_RATIO x 1.6607), B 0.272566 (+8.70% vs parent), claim 0.263920; render 2: pb amp 0.5309 (= PB_RATIO x 1.5928), B 0.250810 (+0.03% vs parent), claim 0.263920
- final B/claim 0.9503 (parent: A 0.9524 / B 0.9506 / C 0.9501)
- diff-space cos median 1.0000, p10 1.0000, min 0.9996, <0.9: 0
- mean-of-CPM cos vs とき315号: median 0.999990, min 0.999988
- collapse pb max diff 0
- n_pred {'median': 5660.5, 'p90': 6002.3, 'max': 6598.0, 'n_over_2000': 300}
- elapsed 1541s
- GATE: PASS


## Output
- data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_tokis315-exprgain-a05/prediction_v11_topline.h5ad (19.2GB), sha256 e02ffd68f033769557a81a9c00e47e51cac5d4725e0f3edbdeaf6133005fed26
- total elapsed 82.4 min
