# VCC2026 submission v8: bare backbone, 2-source (HCT116+HEK293T) baseline

File: `/home/azureuser/vcc/data/interim/vcc_submission_v8_2src/prediction_v8_2src_bare_backbone.h5ad`

Config: no-Poisson renderer, decomposition (template_weight=0.0), conserved_alpha=1.3 (cons_def=abs_sum_n, n_sources=2), shrinkage=1.0. NO z-branch, NO Gram whitening, NO |r| tiering.

Shape: (360000, 18533)

0/300 targets fell back to panel-mean (no source among HCT116/HEK293T speaks)

## All hard validation checks PASSED


## Expected/informational notes (not failures)

- [EXPECTED, not fixable] context A: 18206/18400 (98.9%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18227/18400 (99.1%) control cells reused across >1 perturbation (max reuse=17x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18214/18400 (99.0%) control cells reused across >1 perturbation (max reuse=20x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('A', 'UROS') has 6 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5