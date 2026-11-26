# SNR by control-CPM expression band

Full-render (locked config, kappa=0.01), recovered-vs-injected per control-CPM band, ALL genes (no CPM>5 gate this time -- the low bands are exactly what's being tested).

## Jurkat

| CPM band | n_genes | SNR mean | SNR median | cosine mean | cosine median |
|---|---|---|---|---|---|
| <10 | 3 | 0.0289 | 0.0055 | 0.0722 | 0.0757 |
| 10-50 | 3999 | 0.1461 | 0.1535 | 0.2084 | 0.1992 |
| 50-200 | 3087 | 0.2282 | 0.2435 | 0.2836 | 0.2793 |
| 200-1000 | 957 | 0.4216 | 0.4488 | 0.4702 | 0.4655 |
| >1000 | 79 | 0.6543 | 0.7062 | 0.6057 | 0.6263 |

## RPE1

| CPM band | n_genes | SNR mean | SNR median | cosine mean | cosine median |
|---|---|---|---|---|---|
| <10 | 42 | 0.1096 | 0.1169 | 0.2730 | 0.2970 |
| 10-50 | 4222 | 0.1116 | 0.1199 | 0.1644 | 0.1592 |
| 50-200 | 2915 | 0.1594 | 0.1713 | 0.2104 | 0.2066 |
| 200-1000 | 852 | 0.3267 | 0.3609 | 0.3839 | 0.3880 |
| >1000 | 85 | 0.5365 | 0.5960 | 0.5466 | 0.5644 |
