# Pair-swap full build + breakdown (2026-10-01)

Base: fire oneday black (voteagree_punchnorm). K values: [500, 250].


## Context A

n_pred BEFORE: {'median': 6109.5, 'p90': 6453.8, 'max': 7287.0, 'n_over_2000': 300}


### K=500, context A

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 757.5, 'p90': 1257.4, 'max': 2044.0, 'n_over_2000': 1}

breakdown (AFTER-significant calls): top-K-untouched=92421, touched=153159, sign_match=138269/153159 (0.9028), tertiles={'low': 5592, 'mid': 19251, 'high': 128316}


### K=250, context A

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 639.5, 'p90': 1145.6000000000001, 'max': 2035.0, 'n_over_2000': 1}

breakdown (AFTER-significant calls): top-K-untouched=45974, touched=167849, sign_match=153910/167849 (0.9170), tertiles={'low': 5986, 'mid': 27750, 'high': 134113}


## Context B

n_pred BEFORE: {'median': 5130.0, 'p90': 5583.2, 'max': 6176.0, 'n_over_2000': 300}


### K=500, context B

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 559.5, 'p90': 908.0000000000005, 'max': 1413.0, 'n_over_2000': 0}

breakdown (AFTER-significant calls): top-K-untouched=90699, touched=91446, sign_match=80777/91446 (0.8833), tertiles={'low': 3356, 'mid': 8515, 'high': 79575}


### K=250, context B

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 486.5, 'p90': 822.8000000000002, 'max': 1350.0, 'n_over_2000': 0}

breakdown (AFTER-significant calls): top-K-untouched=46694, touched=109953, sign_match=100091/109953 (0.9103), tertiles={'low': 3527, 'mid': 15136, 'high': 91290}


## Context C

n_pred BEFORE: {'median': 5663.0, 'p90': 5991.4, 'max': 6581.0, 'n_over_2000': 300}


### K=500, context C

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 850.5, 'p90': 1312.2, 'max': 1882.0, 'n_over_2000': 0}

breakdown (AFTER-significant calls): top-K-untouched=95877, touched=169541, sign_match=150227/169541 (0.8861), tertiles={'low': 4618, 'mid': 14814, 'high': 150109}


### K=250, context C

max_pb_diff=0.000000e+00, mean-of-CPM cosine min=1.00000000 median=1.00000000

n_pred AFTER: {'median': 717.5, 'p90': 1176.6000000000001, 'max': 1791.0, 'n_over_2000': 0}

breakdown (AFTER-significant calls): top-K-untouched=48428, touched=184240, sign_match=166187/184240 (0.9020), tertiles={'low': 5187, 'mid': 21935, 'high': 157118}


Build (K=500) written: `data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK500/prediction_v11_topline.h5ad`


Build (K=250) written: `data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK250/prediction_v11_topline.h5ad`
