# VCC2026 submission v10 slot A: bare backbone, 3-source, shrinkage=0.5

File: `/home/azureuser/vcc/data/interim/vcc_submission_v10_slotA_shrink0.5/prediction_v10_slotA_shrink0.5.h5ad`

Config: identical to v9 except shrinkage=0.5 (v9 was 1.0). template_weight=0.0, conserved_alpha=1.3 (cons_def=abs_sum_n, n_sources=3), no z-branch, no Gram whitening, no |r| tiering, K562=GWPS-bulk.

Shape: (360000, 18533)

0/300 targets fell back to panel-mean

**NOT YET SUBMITTED** -- built and validated only, per user's own timing ("明日の2枠").

## All hard validation checks PASSED


## Expected/informational notes (not failures)

- [EXPECTED, not fixable] context A: 18197/18400 (98.9%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18227/18400 (99.1%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18222/18400 (99.0%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('B', 'IL10RB') has 5 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5
- [CHECK PASSED] all 300 delta rows are pairwise distinct (no duplicates)
- [CHECK] mean per-gene variance ACROSS the 300 perturbations' delta rows = 0.41854 (nonzero, real cross-perturbation signal)