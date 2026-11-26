# 80%-ceiling search: orion pooled vs real, and multi-source consensus, by |z| band

## (1) Orion pooled vs real Jurkat

| |z| threshold | n_pairs | accuracy |
|---|---|---|
| >3 | 16009 | 0.7793 |
| >5 | 6815 | 0.7335 |
| >7 | 3948 | 0.6783 |
| >10 | 2193 | 0.6224 |

## (1) Orion pooled vs real RPE1

| |z| threshold | n_pairs | accuracy |
|---|---|---|
| >3 | 14611 | 0.6995 |
| >5 | 5724 | 0.6651 |
| >7 | 3138 | 0.6230 |
| >10 | 1765 | 0.5751 |

## (1) Orion pooled vs real, COMBINED Jurkat+RPE1

| |z| threshold | n_pairs | accuracy |
|---|---|---|
| >3 | 30620 | 0.7412 |
| >5 | 12539 | 0.7023 |
| >7 | 7086 | 0.6538 |
| >10 | 3958 | 0.6013 |

## (2) Orion HCT116<->HEK293T cross-line (reused, not rerun)

See reports/hct116_hek293t_crossline_zband.md -- plateaus ~0.658-0.660 at >3/>5, DECLINES to 0.638/0.617 at >7/>10 (both official-300-panel and nadig-essential-panel).

## (3) Multi-source consensus accuracy, by orion's own |z| band (combined)

| |z| threshold | n_pairs | accuracy |
|---|---|---|
| >3 | 25586 | 0.7655 |
| >5 | 10913 | 0.7179 |
| >7 | 6241 | 0.6666 |
| >10 | 3492 | 0.6154 |

**Best accuracy found across all three measurements: 0.7655** (does NOT reach the 80% ceiling.)
