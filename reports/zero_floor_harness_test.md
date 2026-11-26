# Zero-floor + sharpening renderer: Jurkat harness test

kappa in {0.05, 0.15}, lambda=1.0, sharpening=sign(d)*|d|^1.5, Layer3 OFF (zero-floor applies uniformly to all apply_mask genes).

## kappa005: coverage (nonzero genes/pert)

count     184.000000
mean     8124.978261
std         0.146228
min      8124.000000
25%      8125.000000
50%      8125.000000
75%      8125.000000
max      8125.000000

## kappa015: coverage (nonzero genes/pert)

count     184.000000
mean     8124.961957
std         0.191823
min      8124.000000
25%      8125.000000
50%      8125.000000
75%      8125.000000
max      8125.000000

## Scored (from_baseline / from_replicate)

| metric | kappa005 fb | kappa015 fb | kappa005 fr | kappa015 fr |
|---|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.4075118205434191 | -0.4765313337060157 | -0.916823992879896 | -1.0721047539630368 |
| expr_mse_unbiased_capped_norm | 0.0 | 0.0 | 0.0 | 0.0 |
| de_wilcoxon_direction_fidelity_yield_raw | 0.394839140859635 | 0.3956256992374791 | 0.5367424820776779 | 0.537811725859092 |
| de_wilcoxon_direction_reach_raw | -0.1167443588863041 | -0.1175142456681458 | -0.1234538988293965 | -0.1242680325981051 |
| de_wilcoxon_sig_jaccard | 0.0092323163356265 | 0.0094388097766121 | 0.0270406545680839 | 0.0276454559641017 |
| pds_cosine | 0.0653757225433525 | 0.0842196531791909 | 0.0723997541865109 | 0.0932682951810316 |
| avg_score | nan | nan | -0.0673491668128366 | -0.0896078849261527 |
