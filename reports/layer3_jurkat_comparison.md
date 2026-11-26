# Layer 3 (saturating n_pred + S_p variance compression) on Jurkat

kappa=0.3, lambda=1.0, sigma=0.1. n_pred Hill fit: nmax=4565.0, k=36.3, h=4.47 (R^2=0.776 on real Jurkat+RPE-1 data).

## layer3_ON: n_pred distribution across 184 perturbations

count    184.0
mean       0.0
std        0.0
min        0.0
25%        0.0
50%        0.0
75%        0.0
max        0.0

## Scored: Layer 3 OFF vs ON (from_baseline / from_replicate)

| metric | OFF from_baseline | ON from_baseline | OFF from_replicate | ON from_replicate |
|---|---|---|---|---|
| de_wilcoxon_lfc_nmae | -0.0961963836100736 | -0.0875123830027424 | -0.2164235442407169 | -0.196886196586929 |
| expr_mse_unbiased_capped_norm | 0.0 | 0.0 | 0.0 | 0.0 |
| de_wilcoxon_direction_fidelity_yield_raw | 0.4542482054892808 | -0.0742070099161983 | 0.6175028867776902 | -0.1008766623371382 |
| de_wilcoxon_direction_reach_raw | -0.0587435360969545 | -0.0985758229590995 | -0.0621196487040301 | -0.104241179537154 |
| de_wilcoxon_sig_jaccard | 0.0299469896478146 | 0.0478851849496335 | 0.0877121377758319 | 0.1402515574726538 |
| pds_cosine | 0.0169364161849711 | 0.0076878612716764 | 0.018756081323296 | 0.008513852614329 |
| avg_score | nan | nan | 0.0742379854886785 | -0.042206438062373 |
