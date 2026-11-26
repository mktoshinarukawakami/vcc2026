# Transfer hit-rate: orion RAW delta vs real Jurkat/RPE-1 DE

For each real perturbation, orion's RAW (unshrunk, unscaled) transferred delta is ranked by |value|; precision@k = fraction of the top-k transferred genes that are ALSO real-significant (p_adj<0.05) in that SAME perturbation's own measured DE. direction_match@k is restricted to those real-significant hits: does the transferred sign agree with the real sign?

## Jurkat (n=162 perturbations)

| k | mean precision@k | mean direction_match@k | n perturbations with >=1 real-sig hit in top-k |
|---|---|---|---|
| 10 | 0.0685 | 0.3333 | 6/162 |
| 30 | 0.0760 | 0.5714 | 14/162 |
| 100 | 0.0988 | 0.4228 | 41/162 |
| 300 | 0.1010 | 0.4733 | 73/162 |
| 1000 | 0.1183 | 0.4697 | 106/162 |

## RPE1 (n=156 perturbations)

| k | mean precision@k | mean direction_match@k | n perturbations with >=1 real-sig hit in top-k |
|---|---|---|---|
| 10 | 0.1178 | 0.4444 | 9/156 |
| 30 | 0.1667 | 0.3542 | 24/156 |
| 100 | 0.1424 | 0.4801 | 41/156 |
| 300 | 0.1259 | 0.4136 | 58/156 |
| 1000 | 0.1292 | 0.3956 | 82/156 |
