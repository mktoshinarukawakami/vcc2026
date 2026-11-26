# VCC2026 submission v7 slot A candidate: validation report

File: `/home/azureuser/vcc/data/interim/vcc_submission_v7_slotA/prediction_v7_slotA_whiten.h5ad`

Config: no-Poisson renderer, z-branch alpha-compression (|z|>=2, alpha=0.7), Gram-whitened kappa=0.01 uniform delta (c1 design)

Shape: (360000, 18533)

## All hard validation checks PASSED


## Expected/informational notes (not failures)

- [EXPECTED, not fixable] context A: 18205/18400 (98.9%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18202/18400 (98.9%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18186/18400 (98.8%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK] worst (context,pert)=('B', 'SPATA20') has 1 genes (ctrl_cpm>5 gated) with |mean pred lfc| > 5