# Layer 3 slots A/B: mechanism validation on Jurkat

kappa=0.3, lambda=1.0, sigma=0.1. S_p ranked by orion's RAW |delta| (unshrunk, unscaled); mean shift still uses shrink*kappa-damped delta.

## slotA_top30: n_called across 184 perturbations: mean=30.0, median=30

## slotB_top5: n_called across 184 perturbations: mean=5.0, median=5

## Scored (from_baseline / from_replicate)

| metric | OFF fb | A(30) fb | B(5) fb | OFF fr | A(30) fr | B(5) fr |
|---|---|---|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.4883334823209779 | -0.6096619729609583 | -0.1428907293003327 | -1.0986573408384368 | -1.3716233399358444 | -0.3214769299402278 |
| expr_mse_unbiased_capped_norm | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| de_wilcoxon_direction_fidelity_yield_raw | 0.457908992494014 | 0.1714570163768497 | 0.0866346160081869 | 0.6224793435165036 | 0.233077866442981 | 0.1177706919553137 |
| de_wilcoxon_direction_reach_raw | -0.0610640573385164 | -0.0876736756741265 | -0.093580953853174 | -0.0645735351043678 | -0.0927124632824098 | -0.0989592449653129 |
| de_wilcoxon_sig_jaccard | 0.0304771240342724 | -0.0314752041679349 | -0.0361550867557363 | 0.0892648554576936 | -0.0921881456856819 | -0.1058951162741568 |
| pds_cosine | 0.1054335260115607 | 0.0439306358381503 | 0.0311560693641619 | 0.1167614072822246 | 0.0486505863675936 | 0.0345035079633328 |
| avg_score | nan | nan | nan | -0.0557875449477304 | -0.2124659160155602 | -0.0623428485435084 |

## PDS_cosine cross-check

S_p only changes WITHIN-group variance (group means follow the same delta*kappa shift in both slots), so pds_cosine (rank-based on group means) should read nearly IDENTICAL between A and B. A meaningful divergence here would mean the implementation is leaking a mean-level effect through S_p size, and needs to be found before submitting.
