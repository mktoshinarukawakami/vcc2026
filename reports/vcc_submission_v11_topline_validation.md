# VCC2026 submission v11: PDS-topline backbone (official panel)

File: `/home/azureuser/vcc/data/interim/vcc_submission_v11_topline_equal/prediction_v11_topline.h5ad`

Shape: (360000, 18533)

Config: 3 delta-suppliers (HCT116+HEK293T+K562-GWPS) + donor-SVD-4 + official-panel LOO-CV weighted sign vote ({'HCT116': 0.333, 'HEK293T': 0.333, 'K562': 0.333}, used_learned=True) + structure deflation from RPE1/Jurkat/HepG2 (top-4 gene-space dirs each) + per-context control-covariance removal k=20 + analytic bulk-match render. shrinkage=1.0, NO Gram deflate, NO norm restore.

## All hard validation checks PASSED


## Informational

- [EXPECTED, not fixable] context A: 18205/18400 (98.9%) control cells reused across >1 perturbation (max reuse=17x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18204/18400 (98.9%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18213/18400 (99.0%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('C', 'IL10RB') has 3 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5