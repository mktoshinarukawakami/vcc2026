# |z| band vs REAL responsiveness (Jurkat/RPE-1 full DE table)

Full real DE table (all tested pairs, not just significant), banded by orion's own |z|. Tests whether orion's z predicts RECIPIENT responsiveness, not just orion's own measurement confidence.

## Jurkat (1315792/1494863 pairs with orion coverage)

| |z| band | n_pairs | frac real-significant | real \|lfc\| median | real \|lfc\| p90 | n real-significant (NMAE-gate contribution) | sign accuracy (of real-sig subset) |
|---|---|---|---|---|---|---|
| <1 | 681395 | 0.0640 | 0.1268 | 0.3839 | 43598 | 0.5434 |
| 1-2 | 387438 | 0.0723 | 0.1270 | 0.3886 | 28001 | 0.6413 |
| 2-3 | 144270 | 0.0929 | 0.1286 | 0.4017 | 13404 | 0.7360 |
| >3 | 102689 | 0.1559 | 0.1446 | 0.4786 | 16009 | 0.7793 |

## RPE1 (1265816/1501329 pairs with orion coverage)

| |z| band | n_pairs | frac real-significant | real \|lfc\| median | real \|lfc\| p90 | n real-significant (NMAE-gate contribution) | sign accuracy (of real-sig subset) |
|---|---|---|---|---|---|---|
| <1 | 667286 | 0.0708 | 0.1278 | 0.4030 | 47218 | 0.5367 |
| 1-2 | 375238 | 0.0813 | 0.1274 | 0.4113 | 30505 | 0.6115 |
| 2-3 | 135973 | 0.1035 | 0.1286 | 0.4329 | 14075 | 0.6677 |
| >3 | 87319 | 0.1673 | 0.1481 | 0.5542 | 14611 | 0.6995 |

## Combined interpretation

- **<1**: 90816/1348681 (6.7%) real-significant across both lines combined
- **1-2**: 58506/762676 (7.7%) real-significant across both lines combined
- **2-3**: 27479/280243 (9.8%) real-significant across both lines combined
- **>3**: 30620/190008 (16.1%) real-significant across both lines combined
