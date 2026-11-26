# Orion HCT116/HEK293T pooling: does averaging cancel opposite-direction genes?

Confirmed by code inspection: current production (`transfer_hit_rate.compute_signals_ensembl`, reused by `build_vcc_submission_v4/v5`) filters orion pseudobulk only on `target_gene` + `kd_quality in {pass,fail}` -- NOT on `cell_line` -- so every target's delta is the mean of whichever of HCT116/HEK293T rows exist. This IS averaged today.

HCT116 target coverage: 17373. HEK293T target coverage: 17391. Pooled (either/both): 17399.

## Jurkat (n_sig_pairs=122571)

| condition | n_pairs scored | n_pairs dropped (discordant) | sign accuracy |
|---|---|---|---|
| pooled (current production) | 101012 | - | 0.6335 |
| concordant only (HCT116==HEK293T sign, pred=shared sign) | 57214 | 43572 | 0.6827 |
| HCT116 alone | 100786 | - | 0.5997 |
| HEK293T alone | 101012 | - | 0.6078 |

## RPE1 (n_sig_pairs=132497)

| condition | n_pairs scored | n_pairs dropped (discordant) | sign accuracy |
|---|---|---|---|
| pooled (current production) | 106409 | - | 0.5978 |
| concordant only (HCT116==HEK293T sign, pred=shared sign) | 58328 | 48081 | 0.6379 |
| HCT116 alone | 106409 | - | 0.5868 |
| HEK293T alone | 106409 | - | 0.5644 |

## Combined (n_sig_pairs=255068)

| condition | n_pairs scored | n_pairs dropped (discordant) | sign accuracy |
|---|---|---|---|
| pooled (current production) | 207421 | - | 0.6152 |
| concordant only (HCT116==HEK293T sign, pred=shared sign) | 115542 | 91653 | 0.6601 |
| HCT116 alone | 207195 | - | 0.5931 |
| HEK293T alone | 207421 | - | 0.5855 |

## Interpretation

If `concordant only` accuracy is clearly above `pooled` and both single-line accuracies, that confirms the discordant genes are being pooled into noise today (a fixable renderer change: gate on HCT116/HEK293T agreement rather than always averaging). If concordant ≈ pooled ≈ single-line, discordance is not the binding issue and the `sign_multisource_agreement.md` z-confidence gate matters more.
