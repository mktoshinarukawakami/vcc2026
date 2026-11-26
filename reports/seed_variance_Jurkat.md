# Seed variance: Jurkat, locked config (kappa=0.01, lo=1, hi=2, ALPHA_HIGH=0.7)

5 rendering seeds: [11, 22, 33, 44, 55]. Same real.h5ad/bundle throughout -- only the renderer's own RNG (bootstrap draw + self-KD jitter + stochastic rounding) varies.

 seed  de_wilcoxon_lfc_nmae  expr_mse_unbiased_capped_norm  de_wilcoxon_direction_fidelity_yield_raw  de_wilcoxon_direction_reach_raw  de_wilcoxon_sig_jaccard  pds_cosine  avg_score
   11             -0.251615                            0.0                                  0.441517                        -0.119864                 0.057140    0.100246   0.037904
   22             -0.244628                            0.0                                  0.438822                        -0.108356                 0.056852    0.166052   0.051457
   33             -0.249944                            0.0                                  0.441749                        -0.130852                 0.056212    0.135005   0.042028
   44             -0.256459                            0.0                                  0.440713                        -0.116077                 0.056148    0.126556   0.041813
   55             -0.245632                            0.0                                  0.440756                        -0.107763                 0.058000    0.114905   0.043378

| metric | mean | std | 2*std |
|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.2497 | 0.0048 | 0.0096 |
| expr_mse_unbiased_capped_norm | 0.0000 | 0.0000 | 0.0000 |
| de_wilcoxon_direction_fidelity_yield_raw | 0.4407 | 0.0012 | 0.0023 |
| de_wilcoxon_direction_reach_raw | -0.1166 | 0.0095 | 0.0190 |
| de_wilcoxon_sig_jaccard | 0.0569 | 0.0008 | 0.0015 |
| pds_cosine | 0.1286 | 0.0247 | 0.0494 |
| avg_score | 0.0433 | 0.0050 | 0.0100 |
