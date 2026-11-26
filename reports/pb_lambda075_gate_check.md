# Pre-submission gate checks: pseudobulk-only anti_share lambda=0.75 (Jurkat, 2026-09-26)

anti_share norm_drift_median=0.000008 norm_drift_p99=0.000392

1. realized mean-of-CPM cosine (lam=0 vs lam=0.75, same seed, n=184): min=0.999986 median=0.999992 mean=0.999992
   worst 8: ENSG00000108963=0.999986, ENSG00000169564=0.999987, ENSG00000099956=0.999987, ENSG00000167522=0.999987, ENSG00000100813=0.999987, ENSG00000213218=0.999988, ENSG00000275023=0.999988, ENSG00000067225=0.999988
2. diff-space pseudobulk cosine (lam=0.75 vs its own deflected target): min=0.983928 median=0.999550
