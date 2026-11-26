# Seed variance: RPE1, locked config (kappa=0.01, lo=1, hi=2, ALPHA_HIGH=0.7)

5 rendering seeds: [11, 22, 33, 44, 55]. Same real.h5ad/bundle throughout -- only the renderer's own RNG (bootstrap draw + self-KD jitter + stochastic rounding) varies.

 seed  de_wilcoxon_lfc_nmae  expr_mse_unbiased_capped_norm  de_wilcoxon_direction_fidelity_yield_raw  de_wilcoxon_direction_reach_raw  de_wilcoxon_sig_jaccard    pds_cosine  avg_score
   11             -0.274188                            0.0                                  0.197247                        -0.222146                 0.070109  2.766698e-16  -0.038163
   22             -0.254139                            0.0                                  0.198350                        -0.211082                 0.070265  2.386600e-02  -0.028790
   33             -0.255666                            0.0                                  0.200397                        -0.211438                 0.070722  2.328033e-02  -0.028784
   44             -0.247064                            0.0                                  0.199603                        -0.237605                 0.070345  2.159653e-02  -0.032187
   55             -0.256491                            0.0                                  0.202081                        -0.216695                 0.070842 -4.180210e-02  -0.040344

| metric | mean | std | 2*std |
|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.2575 | 0.0100 | 0.0201 |
| expr_mse_unbiased_capped_norm | 0.0000 | 0.0000 | 0.0000 |
| de_wilcoxon_direction_fidelity_yield_raw | 0.1995 | 0.0019 | 0.0037 |
| de_wilcoxon_direction_reach_raw | -0.2198 | 0.0109 | 0.0219 |
| de_wilcoxon_sig_jaccard | 0.0705 | 0.0003 | 0.0006 |
| pds_cosine | 0.0054 | 0.0282 | 0.0564 |
| avg_score | -0.0337 | 0.0054 | 0.0107 |
