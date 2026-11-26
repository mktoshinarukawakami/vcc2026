# Stage 1: remove double-Poisson-resampling from the renderer

bootstrap -> apply 2**delta -> restore library size -> stochastic round (no Poisson). Gate: zero-delta MSE raw <= 1.1 (was 1.61/1.37 with Poisson, reports/renderer_noise_floor.md).

## Jurkat

| condition | MSE raw (expr_mse_unbiased_capped_norm) | expr_mse_unbiased | de_wilcoxon_lfc_nmae |
|---|---|---|---|
| zero-delta (GATE) | 1.0789 | 0.006537 | 1.0044 |
| kappa=0.01 (context) | 1.1164 | 0.006758 | 1.0100 |

Prior (Poisson) zero-delta MSE raw was 1.6142. New (no-Poisson) zero-delta MSE raw is 1.0789 (PASS the <=1.1 gate).

## RPE1

| condition | MSE raw (expr_mse_unbiased_capped_norm) | expr_mse_unbiased | de_wilcoxon_lfc_nmae |
|---|---|---|---|
| zero-delta (GATE) | 1.0325 | 0.010779 | 1.0033 |
| kappa=0.01 (context) | 1.0564 | 0.011027 | 1.0066 |

Prior (Poisson) zero-delta MSE raw was 1.3707. New (no-Poisson) zero-delta MSE raw is 1.0325 (PASS the <=1.1 gate).

## Verdict: PASS

Both lines cleared the <=1.1 gate. Proceed to stage 2 (z-confidence branching) on top of this renderer.
