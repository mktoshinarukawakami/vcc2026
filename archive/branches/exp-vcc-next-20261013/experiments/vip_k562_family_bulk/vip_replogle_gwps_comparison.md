# VIP vs Replogle K562 GWPS — pre-registered comparison (definitions: vip_evaluation_definitions.yaml)

verdict: **FAIL**

| gate | threshold | observed | pass |
|---|---|---|---|
| shared targets (VIP n>=20, in GWPS) | >= 80 | 108 | True |
| centered cosine median | >= 0.10 | 0.0158 | False |
| strong-quartile centered cosine median (n=27) | >= 0.25 | 0.0168 | False |
| top-100 sign agreement median | >= 0.55 | 0.5300 | False |
| retrieval score (1 - mean norm. rank) | > null q99 0.5693 | 0.7047 (perm p 0.0010) | True |
| VIP split-half median (n=76) | >= 0.20 | 0.0109 | False |
| VIP split-half positive fraction | >= 0.70 | 0.7895 | True |
| NaN / Inf | = 0 | 0 | True |

- genes: GWPS measured 7541, VIP measured 18097, common 7537, retrieval axis 7307 (VCC genes dropped 300)
- raw cosine median 0.0237; retrieval top-1/5/10 0.120/0.269/0.352; null median 0.5011, max 0.5871
- split-half per-seed medians {2026101401: 0.007784153294991524, 2026101402: 0.01274535351240748, 2026101403: 0.007489033352139154, 2026101404: 0.011657948387944792, 2026101405: 0.010360610676168825} (n {2026101401: 77, 2026101402: 79, 2026101403: 79, 2026101404: 78, 2026101405: 79})
- secondary: {"spearman_centered_cos_vs_vip_n_cells": -0.06838352562853804, "spearman_norm_vip_vs_gwps": 0.16912934541332036}

Per-target table: `vip_target_metrics.csv`.

## Final decision (user, 2026-10-14) — results above unchanged
Status **closed_rejected_reproducibility**: rejection by hard vetoes on directional reproducibility, not a count of
failed gates.
- top-100 sign agreement 0.530: pre-registered FAIL, interpreted as borderline_insufficient (not a rejection reason
  on its own).
- VIP split-half centered cosine 0.011: hard FAIL, far below 0.20. Decisive veto on source reliability.
- VIP–GWPS centered cosine 0.016: hard FAIL. Veto on whole-transcriptome transferability.
- strong-quartile centered cosine 0.017: hard FAIL. Most important veto: it does not reproduce even among
  strong-response targets.
- same-target retrieval: PASS. Shows sparse target-specific signal, but is not grounds for integrating
  whole-transcriptome deltas.
No VIP blend, gap-fill, top-gene-only, strong-target-only use or weight sweep. Next: toki315 production-safe
model and the D/E/F preflight.
