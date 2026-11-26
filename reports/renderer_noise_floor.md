# Renderer noise floor: raw MSE with zero delta applied (Condition A)

'MSE raw' = `expr_mse_unbiased_capped_norm` mean from cell-eval2's `run` step (agg_results.csv, pre score/--scale) -- the same column already read as 'nmae_raw' for the NMAE metric by nmae_kappa_pds_reach_sweep.py, applied here to the MSE column. Real leaderboard reference (user-supplied): V5 submission MSE raw=1.959, 1st place=0.959, a 'predict no change' baseline ~=1.0.

## Jurkat

| condition | expr_mse_unbiased_capped_norm ("MSE raw") | expr_mse_unbiased | de_wilcoxon_lfc_nmae |
|---|---|---|---|
| A | 1.6142 | 0.006546 | 1.0136 |
| A2 | 1.6122 | 0.006528 | 1.0158 |
| kappa0.01 (current V5 config) | 1.6474 | 0.006726 | 1.0189 |

## RPE1

| condition | expr_mse_unbiased_capped_norm ("MSE raw") | expr_mse_unbiased | de_wilcoxon_lfc_nmae |
|---|---|---|---|
| A | 1.3707 | 0.010747 | 1.0073 |
| A2 | 1.3827 | 0.010868 | 1.0084 |
| kappa0.01 (current V5 config) | 1.3852 | 0.010911 | 1.0099 |

## Interpretation

Condition A isolates the renderer's OWN resampling noise (Poisson resample of a bootstrapped NTC baseline; the exact same resample step used at every kappa) with zero perturbation signal of any kind -- if Condition A's MSE raw is already well above ~1.0, that gap is pure rendering-noise cost, unrelated to delta sign/magnitude accuracy, and no amount of fixing the transfer signal (verifications 1/2) can close it. Condition A2 isolates how much of that gap is specifically the always-applied self-target knockdown's per-cell jitter (`SELF_PER_CELL_SD`) vs the bare resample. The gap from A/A2 up to kappa=0.01 is the added cost of the (currently ~60% sign-accurate) downstream transfer signal itself.
