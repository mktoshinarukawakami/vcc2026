# |r| threshold table: accuracy vs coverage (genes/perturbation)

Goal: find a threshold with combo accuracy >=80% AND >=500 genes/perturbation (coverage over ALL genes, production-relevant, not just the real-significant eval subset).

## Jurkat

| \|r\| threshold | coexpr acc | coexpr genes/pert | combo acc | combo genes/pert |
|---|---|---|---|---|
| >0.03 | 0.7043 | 5745.4 | 0.7972 | 3015.9 |
| >0.05 | 0.7293 | 3209.7 | 0.8199 | 1702.4 <-- >=80% & >=500 |
| >0.075 | 0.7583 | 946.9 | 0.8399 | 515.4 <-- >=80% & >=500 |
| >0.1 | 0.7608 | 192.8 | 0.8307 | 109.1 |
| >0.15 | 0.7063 | 9.7 | 0.7944 | 5.8 |
| >0.2 | 0.6304 | 1.6 | 0.7576 | 0.8 |

## RPE1

| \|r\| threshold | coexpr acc | coexpr genes/pert | combo acc | combo genes/pert |
|---|---|---|---|---|
| >0.03 | 0.6002 | 3883.8 | 0.6956 | 1947.5 |
| >0.05 | 0.6681 | 1599.9 | 0.7574 | 803.8 |
| >0.075 | 0.7876 | 404.8 | 0.8591 | 207.0 |
| >0.1 | 0.8910 | 122.0 | 0.9355 | 66.9 |
| >0.15 | 0.9558 | 26.5 | 0.9778 | 16.6 |
| >0.2 | 0.9774 | 11.1 | 0.9881 | 7.2 |
