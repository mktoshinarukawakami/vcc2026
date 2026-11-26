# p53 gating experiment: RPE-1, orion HCT116-only vs pooled downstream delta

kappa=0.3, lambda=1.0. gate ON replaces the 12 p53-target genes' downstream delta with orion's HCT116-only (p53 WT) value for RPL*/RPS* perturbations, appropriate for RPE-1 (p53 WT recipient) -- RPE-1's own real p53 response is never used to build either prediction.

## Sanity check: orion's own internal p53-dependence contrast (HCT116 vs HEK293T)

Median log2fc across RPL*/RPS* perturbations, per p53-target gene:

| gene | HCT116 (p53 WT) | HEK293T (p53 attenuated) |
|---|---|---|
| CDKN1A | nan (n=0) | nan (n=0) |
| MDM2 | nan (n=0) | nan (n=0) |
| GADD45A | nan (n=0) | nan (n=0) |
| SESN1 | nan (n=0) | nan (n=0) |
| SESN2 | nan (n=0) | nan (n=0) |
| ZMAT3 | nan (n=0) | nan (n=0) |
| BTG2 | nan (n=0) | nan (n=0) |
| PHLDA3 | nan (n=0) | nan (n=0) |
| TP53I3 | nan (n=0) | nan (n=0) |
| RRM2B | nan (n=0) | nan (n=0) |
| AEN | nan (n=0) | nan (n=0) |
| TNFRSF10B | nan (n=0) | nan (n=0) |

## Scored: gate OFF vs gate ON (from_baseline / from_replicate)

| metric | OFF from_baseline | ON from_baseline | OFF from_replicate | ON from_replicate |
|---|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.4084608690569757 | -0.4084608690569757 | -3.1494438147167605 | -3.1494438147167605 |
| expr_mse_unbiased_capped_norm | 0.0 | 0.0 | 0.0 | 0.0 |
| de_wilcoxon_direction_fidelity_yield_raw | -0.0862911399673475 | -0.0862911399673475 | -0.1379076748650369 | -0.1379076748650369 |
| de_wilcoxon_direction_reach_raw | -0.6711112195667552 | -0.6711112195667552 | -0.769233528750795 | -0.769233528750795 |
| de_wilcoxon_sig_jaccard | -0.032832881266842 | -0.032832881266842 | -0.1270702825464297 | -0.1270702825464297 |
| pds_cosine | 0.0143918707193697 | 0.0143918707193697 | 0.0207573360880654 | 0.0207573360880654 |
| avg_score | nan | nan | -0.6938163274651594 | -0.6938163274651594 |
