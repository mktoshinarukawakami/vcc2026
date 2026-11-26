# TF regulon (DoRothEA) sign-match vs orion transfer

361 TFs, confidence levels A-C (D excluded as least reliable). Restricted to real-significant genes (apples-to-apples with transfer_hit_rate.py).

## Jurkat

- 6/184 targets are DoRothEA TFs
- 1/6 of those had >=1 regulon gene among their real-significant hits
- **overall sign-match: 0/1 = 0.0000** (compare to orion transfer's 0.33-0.57)

target  n_matched  n_correct  fraction_correct
 CLOCK          1          0               0.0

## RPE1

- 5/185 targets are DoRothEA TFs
- 1/5 of those had >=1 regulon gene among their real-significant hits
- **overall sign-match: 2/3 = 0.6667** (compare to orion transfer's 0.33-0.57)

target  n_matched  n_correct  fraction_correct
 CLOCK          3          2          0.666667
