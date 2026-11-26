# Pre-submission gate checks: Tikhonov whitening (pseudobulk, lambda=0.01) on top of anti_share lambda=0.75 (Jurkat, 2026-09-27)

tikhonov_whiten diag: mean_s2=87.982965, row_norm_ratio median=1.000000 p99=1.000000
|D_pb_base| p99=0.4625  |D_pb_new| p99=0.4157

1. realized mean-of-CPM cosine (baseline vs new, same seed, n=184): min=0.999981 median=0.999988 mean=0.999988
   worst 8: ENSG00000198952=0.999981, ENSG00000125846=0.999982, ENSG00000163930=0.999983, ENSG00000204152=0.999983, ENSG00000075856=0.999984, ENSG00000105732=0.999984, ENSG00000090273=0.999984, ENSG00000169564=0.999984
2. diff-space pseudobulk cosine (new candidate vs its own target): min=0.983821 median=0.999577
