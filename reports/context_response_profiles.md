# Context response profiles (merged into Task 3's 300-perturbation real DE)

Per user instruction: reuses the SAME 300-perturbation stratified real Wilcoxon DE built for the Jurkat/RPE-1 evaluation bundles (one DE pass, not two). 300 stratified perturbations is treated as sufficient for the SHAPE of responsiveness/amplitude/n_real distributions, not as exhaustive coverage of the full ~2,393-perturbation panels.

## Depth/cell-count reality check

| line | n_targets | median cells/target | median UMI/cell |
|---|---|---|---|
| Jurkat | 299 | 85 | 7092 |
| RPE1 | 300 | 74 | 8335 |

## 1. Gene-wise responsiveness (median |lfc|, top 15 most-responsive genes)

**Jurkat**:
feature
ENSG00000177606    0.953129
ENSG00000102245    0.847546
ENSG00000198963    0.846691
ENSG00000175197    0.782511
ENSG00000167768    0.781435
ENSG00000110848    0.746375
ENSG00000205683    0.723618
ENSG00000145649    0.711638
ENSG00000115738    0.683012
ENSG00000100097    0.682859
ENSG00000151012    0.648573
ENSG00000118503    0.646968
ENSG00000186827    0.645671
ENSG00000105374    0.639464
ENSG00000180730    0.631838

**RPE1**:
feature
ENSG00000164938    1.489209
ENSG00000169429    1.377683
ENSG00000144354    1.350214
ENSG00000124762    1.338844
ENSG00000115461    1.305272
ENSG00000175197    1.293687
ENSG00000108691    1.263813
ENSG00000105327    1.263805
ENSG00000107796    1.209615
ENSG00000085840    1.188012
ENSG00000164463    1.178712
ENSG00000055163    1.174615
ENSG00000172667    1.171273
ENSG00000065328    1.127185
ENSG00000132274    1.101783

## 2. Response amplitude ||delta|| per perturbation

| line | p0 | p25 | median | p75 | p95 | p100 |
|---|---|---|---|---|---|---|
| Jurkat | 15.76 | 29.02 | 40.58 | 80.37 | 360.96 | 1587.94 |
| RPE1 | 14.12 | 32.41 | 67.82 | 179.47 | 536.15 | 1469.67 |

## 3. n_real distribution (p_adj<0.05 gene count per perturbation)

| line | p0 | p25 | median | p75 | p95 | p100 |
|---|---|---|---|---|---|---|
| Jurkat | 0 | 5 | 71 | 370 | 1135 | 3051 |
| RPE1 | 0 | 40 | 425 | 1138 | 2525 | 4126 |

## 4. p53 target module response upon RPL*/RPS* knockdown (median log2fc)

Expectation: strong positive induction in RPE-1 (p53 WT) only; flat/absent in Jurkat, K562, HEK293T (all p53-non-functional/mutant). HEK293T uses a pseudobulk-ratio proxy (no significance test, directional only) since orion has no reusable single-cell subsample path.

| line | RPL/RPS perturbations used |
|---|---|
| Jurkat | 79 |
| RPE1 | 80 |
| K562 | 80 |
| HEK293T(orion, proxy) | 98 |

| gene | Jurkat | RPE1 | K562 | HEK293T(orion, proxy) |
|---|---|---|---|---|
| CDKN1A | n/a | 3.291 | n/a | 0.904 |
| MDM2 | -0.049 | 2.556 | -0.084 | 0.264 |
| GADD45A | 0.187 | 1.139 | 0.013 | 0.613 |
| SESN1 | n/a | 1.576 | 0.069 | 0.137 |
| SESN2 | n/a | 1.431 | -0.254 | 0.062 |
| ZMAT3 | 0.343 | 2.167 | 0.223 | 0.358 |
| BTG2 | n/a | n/a | 0.229 | 0.202 |
| PHLDA3 | n/a | 1.478 | n/a | 0.618 |
| TP53I3 | 0.108 | 1.042 | 0.154 | 0.155 |
| RRM2B | 0.033 | 2.182 | 0.148 | 0.337 |
| AEN | 0.173 | 1.169 | -0.008 | 0.324 |
| TNFRSF10B | n/a | 1.431 | -0.259 | 0.190 |
