# VCC2026 submission v9: bare backbone, 3-source (HCT116+HEK293T+K562-GWPS-bulk)

File: `/home/azureuser/vcc/data/interim/vcc_submission_v9_3src_gwps/prediction_v9_3src_gwps_bare_backbone.h5ad`

Config: no-Poisson renderer, decomposition (template_weight=0.0), conserved_alpha=1.3 (cons_def=abs_sum_n, n_sources=3), shrinkage=1.0. NO z-branch, NO Gram whitening, NO |r| tiering. K562 source = GWPS-bulk reconstruction (271/300 official coverage), NOT the full 65.8GB singlecell file (on hold per user instruction).

Shape: (360000, 18533)

0/300 targets fell back to panel-mean (no source among the 3 speaks)

## All hard validation checks PASSED


## Expected/informational notes (not failures)

- [EXPECTED, not fixable] context A: 18214/18400 (99.0%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18193/18400 (98.9%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18234/18400 (99.1%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('B', 'BRD1') has 4 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5
- [CHECK PASSED] all 300 delta rows are pairwise distinct (no duplicates)
- [CHECK] mean per-gene variance ACROSS the 300 perturbations' delta rows = 0.746071 (nonzero, real cross-perturbation signal)