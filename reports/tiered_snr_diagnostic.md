# Tiered-kappa diagnostics: gene counts, SNR overall/by-band, |z|>3-tier SNR

TOP_KAPPA=0.30, group_alloc_round, tiers=[(3.0, inf, 0.3), (2.0, 3.0, 0.15), (1.0, 2.0, 0.05), (0.0, 1.0, None)]

## Jurkat

### Gene counts per |z| tier (mean per perturbation)

| tier | mean n_genes | of 18,533 |
|---|---|---|
| >3 (kappa=0.30) | 558.1 | 6.87% |
| 2-3 (kappa=0.15) | 784.1 | 9.65% |
| 1-2 (kappa=0.05) | 2105.6 | 25.92% |
| <1 (copy) | 4677.2 | 57.57% |

### Overall SNR (all genes, post-tiering)

- SNR mean=2.7453, median=2.9009
- recovered-vs-injected cosine mean=0.9494

### SNR by control-CPM band (post-tiering)

| CPM band | n_genes | SNR mean | SNR median | cosine mean |
|---|---|---|---|---|
| <10 | 3 | 0.7415 | 0.0517 | 0.1055 |
| 10-50 | 3999 | 2.4226 | 2.5461 | 0.9357 |
| 50-200 | 3087 | 3.3066 | 3.5595 | 0.9647 |
| 200-1000 | 957 | 5.7580 | 6.3485 | 0.9879 |
| >1000 | 79 | 7.0226 | 7.6333 | 0.9877 |

### CRITICAL: |z|>3 tier alone SNR

- SNR mean=11.2967, median=11.0472 (n_perturbations_with_this_tier=162)
- recovered-vs-injected cosine mean=0.9955
- **EXCEEDS SNR=1.0**

## RPE1

### Gene counts per |z| tier (mean per perturbation)

| tier | mean n_genes | of 18,533 |
|---|---|---|
| >3 (kappa=0.30) | 472.0 | 5.82% |
| 2-3 (kappa=0.15) | 735.0 | 9.06% |
| 1-2 (kappa=0.05) | 2028.3 | 24.99% |
| <1 (copy) | 4880.7 | 60.14% |

### Overall SNR (all genes, post-tiering)

- SNR mean=2.2733, median=2.6161
- recovered-vs-injected cosine mean=0.9272

### SNR by control-CPM band (post-tiering)

| CPM band | n_genes | SNR mean | SNR median | cosine mean |
|---|---|---|---|---|
| <10 | 42 | 1.8739 | 2.1125 | 0.8949 |
| 10-50 | 4222 | 2.0537 | 2.2579 | 0.9199 |
| 50-200 | 2915 | 2.9798 | 3.3553 | 0.9601 |
| 200-1000 | 852 | 5.4087 | 6.1629 | 0.9872 |
| >1000 | 85 | 8.6868 | 9.8061 | 0.9927 |

### CRITICAL: |z|>3 tier alone SNR

- SNR mean=9.8660, median=10.1803 (n_perturbations_with_this_tier=156)
- recovered-vs-injected cosine mean=0.9814
- **EXCEEDS SNR=1.0**
