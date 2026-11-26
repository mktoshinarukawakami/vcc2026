# VCC2026 submission v11: PDS-topline backbone (official panel)

File: `/home/azureuser/vcc/data/interim/vcc_submission_v11_topline_equal_nostruct_shrink0.4/prediction_v11_topline.h5ad`

Shape: (360000, 18533)

Config: 3 delta-suppliers (HCT116+HEK293T+K562-GWPS) + donor-SVD-4 + official-panel weighted sign vote ({'HCT116': 0.333, 'HEK293T': 0.333, 'K562': 0.333}, mode=equal) + NO essential-source structure deflation (removed -- negligible, |dD|/|D| ~3%) + per-context control-covariance removal k=20 + analytic bulk-match render. shrinkage=0.4, NO Gram deflate, NO norm restore.

## All hard validation checks PASSED


## Informational

- [EXPECTED, not fixable] context A: 18205/18400 (98.9%) control cells reused across >1 perturbation (max reuse=17x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18204/18400 (98.9%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18213/18400 (99.0%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('A', 'C5orf22') has 1 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5