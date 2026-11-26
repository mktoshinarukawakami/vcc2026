# Stage 2 follow-up: kappa=0.05 + hard-cut low-z variant

Threshold (lo=1.0,hi=2.0), ALPHA_HIGH=0.7. 'soft' = low-z band kept unshrunk (as in renderer_z_branching.md); 'hardcut' = low-z band (|z|<lo) forced to delta=0 entirely.

## Jurkat

| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|
| k001_soft (kappa=0.01) | 0.0467 | -0.2521 | 0.4429 | -0.1274 | 0.0559 | 0.1607 |
| k005_soft (kappa=0.05) | 0.0169 | -0.3934 | 0.4493 | -0.1124 | 0.0655 | 0.0924 |
| k001_hardcut (kappa=0.01) | 0.0374 | -0.2529 | 0.4420 | -0.1376 | 0.0571 | 0.1160 |
| k005_hardcut (kappa=0.05) | 0.0242 | -0.3919 | 0.4495 | -0.1036 | 0.0636 | 0.1277 |

## RPE1

| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|
| k001_soft (kappa=0.01) | -0.0234 | -0.2444 | 0.1985 | -0.2150 | 0.0692 | 0.0513 |
| k005_soft (kappa=0.05) | -0.0421 | -0.3159 | 0.2138 | -0.2231 | 0.0793 | -0.0069 |
| k001_hardcut (kappa=0.01) | -0.0235 | -0.2599 | 0.1958 | -0.2072 | 0.0690 | 0.0611 |
| k005_hardcut (kappa=0.05) | -0.0392 | -0.3083 | 0.2115 | -0.2162 | 0.0787 | -0.0006 |
