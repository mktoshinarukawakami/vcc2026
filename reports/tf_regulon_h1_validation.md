# TF regulon (DoRothEA) sign-match on VCC2025 H1 real data

361 TFs (confidence A-C). Real Wilcoxon DE computed directly (not the precomputed 126-target de_table, which only covers 8/21 overlapping TFs) at up to 400 cells/target. train stays Ensembl-native, test stays symbol-native (adata_Test.h5ad has no gene_id column).

**Overall sign-match: 29/47 = 0.6170** (compare to orion transfer's 33-57% on Jurkat/RPE-1, and orion HCT116->HEK293T's 36-63% best-case)

    tf split  n_matched  n_correct  fraction_correct
  ATF4  test         16         16          1.000000
  SOX2 train         11          5          0.454545
  ETV4 train          7          3          0.428571
  RBPJ  test          3          0          0.000000
PRDM14 train          2          1          0.500000
 DNMT1 train          2          0          0.000000
  RFX5  test          2          2          1.000000
 STAT6 train          2          0          0.000000
 SALL4 train          1          1          1.000000
  SOX4  test          1          1          1.000000