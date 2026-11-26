# Cross-perturbation correlation structure: predicted vs real

Off-diagonal pairwise cosine similarity among perturbation delta/log2fc vectors, restricted to the shared control-CPM>5 tested gene population. Predicted uses kappa*raw_delta (unshrunk, kappa=0.01), same convention as the locked z-branch renderer's downstream signal.

## Jurkat (184 targets, 8125 genes)

- REAL: n_pairs=16836, mean=0.0883, std=0.0830, p5=-0.0092, p25=0.0436, median=0.0751, p75=0.1100, p95=0.2409
- PREDICTED (unwhitened): n_pairs=16836, mean=0.6196, std=0.3383, p5=0.0000, p25=0.6251, median=0.8014, p75=0.8305, p95=0.8542
- **PREDICTED (Gram-whitened)**: mean=0.0001, std=0.0006, p5=-0.0010, p25=-0.0002, median=0.0000, p75=0.0003, p95=0.0012
- **mean(predicted) - mean(real) = +0.5313** (predicted MORE inter-correlated (PDS-suppressing))
- **Gram whitening OVERSHOOTS**: it drives predicted pairwise similarity to ~0 (near-perfect forced orthogonality, by construction -- D_white @ D_white.T ~= I), not to the real target of ~0.09. Real biology has modest-but-nonzero shared structure (redundant pathways, co-regulated genes); forcing exact orthogonality is a different (over-corrected) target, not a match to real structure.

## RPE1 (185 targets, 8116 genes)

- REAL: n_pairs=17020, mean=0.0917, std=0.1163, p5=-0.0520, p25=0.0322, median=0.0741, p75=0.1226, p95=0.3116
- PREDICTED (unwhitened): n_pairs=17020, mean=0.5255, std=0.3388, p5=0.0000, p25=0.0000, median=0.7276, p75=0.7660, p95=0.7981
- **PREDICTED (Gram-whitened)**: mean=0.0000, std=0.0004, p5=-0.0007, p25=-0.0001, median=0.0000, p75=0.0002, p95=0.0008
- **mean(predicted) - mean(real) = +0.4338** (predicted MORE inter-correlated (PDS-suppressing))
- Same overshoot pattern as Jurkat.
