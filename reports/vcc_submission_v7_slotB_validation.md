# VCC2026 submission v7 slot B candidate: validation report

File: `/home/azureuser/vcc/data/interim/vcc_submission_v7_slotB/prediction_v7_slotB_whiten_k02.h5ad`

Config: no-Poisson renderer, z-branch alpha-compression (|z|>=2, alpha=0.7), Gram-whitened kappa=0.02 uniform delta (harness-confirmed best: clears the 2-sigma bar vs non-whitened baseline on avg_score AND pds_cosine, both lines)

Shape: (360000, 18533)

## All hard validation checks PASSED


## Expected/informational notes (not failures)

- [EXPECTED, not fixable] context A: 18221/18400 (99.0%) control cells reused across >1 perturbation (max reuse=18x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context B: 18195/18400 (98.9%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [EXPECTED, not fixable] context C: 18226/18400 (99.1%) control cells reused across >1 perturbation (max reuse=19x) -- only 18400 real cells exist for 120000 draws needed; within-perturbation reuse is zero (sampled without replacement).
- [CHECK PASSED] |mean pred lfc| > 5: 0 genes across all (context,pert) pairs, gated to ctrl_cpm>5