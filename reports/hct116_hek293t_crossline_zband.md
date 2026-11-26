# Orion HCT116 -> HEK293T cross-line sign agreement, by |z_HCT116| band

Pseudobulk-only (no DE). Compares the official 300-target panel (TF/chromatin factors) against nadig's essential-gene target list, using the SAME cross-line-consistency proxy for both (no real ground truth needed -- both orion cell lines are independent real measurements).

## Official 300-panel (300/300 targets covered, 0 missing)

| |z_HCT116| band | n_pairs | agreement |
|---|---|---|
| <1 | 1917839 | 0.5233 |
| 1-2 | 1368852 | 0.5442 |
| 2-3 | 669969 | 0.5889 |
| >3 | 1273336 | 0.6575 |

### Cumulative high-|z| thresholds (>=threshold, not disjoint bins)

| |z_HCT116| threshold | n_pairs | agreement |
|---|---|---|
| >3 | 1273336 | 0.6575 |
| >5 | 790410 | 0.6577 |
| >7 | 598074 | 0.6384 |
| >10 | 423932 | 0.6170 |

## Nadig essential-gene panel (2077/2397 targets covered, 320 missing)

| |z_HCT116| band | n_pairs | agreement |
|---|---|---|
| <1 | 12655992 | 0.5327 |
| 1-2 | 9307440 | 0.5585 |
| 2-3 | 4791211 | 0.6049 |
| >3 | 9454262 | 0.6600 |

### Cumulative high-|z| thresholds (>=threshold, not disjoint bins)

| |z_HCT116| threshold | n_pairs | agreement |
|---|---|---|
| >3 | 9454262 | 0.6600 |
| >5 | 5702583 | 0.6564 |
| >7 | 4199218 | 0.6361 |
| >10 | 2930966 | 0.6122 |
