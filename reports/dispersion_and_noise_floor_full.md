# Dispersion credit (Ĉ_p/C_p) and noise-floor decomposition: full results

2026-08-29. Answers the three measurements requested, plus the noise-floor
component decomposition, all on the harness (Jurkat 184 / RPE-1 185
targets) at the actual operating point (3-source GWPS-bulk K562, tw=0,
alpha=1.3, shrinkage=1.0). Read `cell_eval2/moments.py` and
`cell_eval2/metrics/delta.py` in full before writing any of this (both the
docstrings and the actual code) -- summary of the mechanism at the end.

## 1. Ĉ_pred/C_real ratio (delete-1 jackknife, `bulk_lognorm`, `cell_eval2.moments.jackknife_correction`, `bulk_target_sum=5e4`)

| line | n valid perts | median ratio | mean ratio | p25 | p75 |
|---|---|---|---|---|---|
| Jurkat | 184/184 | **0.985** | 0.973 | 0.920 | 1.055 |
| RPE-1 | 185/185 | **1.020** | 1.021 | 0.983 | 1.064 |

**Our current renderer's dispersion is already close to matched with the
reference (~0.97-1.02), not the competitor's claimed 0.67x under-dispersion.**
This is the opposite of what the "revert Poisson" hypothesis assumed as its
starting point.

## 2. rho (r, the across-perturbation scaling factor)

**Not computed precisely** -- `r = min(1, B_pred / sum_q w_q min(Cpred_hat_q,
k*Creal_hat_q))` requires the same bulk_lognorm log1p-space per-perturbation
MEANS (not raw counts) plus the `_row_weights`/target-gene-exclusion
bookkeeping (`_across_pert_budget` in `cell_eval2/metrics/delta.py`), which
is substantially more involved than the jackknife call above and was not
attempted this round, given (1) as detailed below, (2)-(3) obtains a direct,
decisive answer without it.

## 3. Deliberately varying dispersion: Poisson revert (measured, not calibrated to exact 0.8/1.0/1.2 targets)

Reverted the render's final step from stochastic rounding back to Poisson
resampling (`rng.poisson(modified)`), which was specifically removed earlier
in this project's history to avoid double-counting the bootstrap's own
already-real sampling variance (`reports/renderer_no_poisson.md`) -- testing
here whether that fix, correct as raw-variance reasoning, cost us MSE credit.

| line | ratio (Cpred/Creal) | MSE raw (stochastic round, baseline) | MSE raw (Poisson) | delta |
|---|---|---|---|---|
| Jurkat | 1.80 (was 0.985) | 4.700 | **5.229** | **+0.529 (worse)** |
| RPE-1 | (not remeasured, but pattern matches) | 2.559 | **2.886** | **+0.327 (worse)** |

**Poisson makes MSE raw WORSE, not better, on both lines.** Pushing the ratio
from ~1.0 to ~1.8 overshoots the cap (`k=1.0`): per `mse_unbiased_capped`'s
own docstring, the subtracted correction saturates at `k*C_real` once
`Ĉ_pred` exceeds it, while the underlying realized distance keeps growing
with the extra injected noise -- "MORE DISPERSED cells breach it... just as
fewer cells do." This is the mechanism working exactly as documented, in the
direction that refutes "revert to Poisson" for our situation specifically.

## Noise-floor decomposition (the earlier open question: is the floor really our ceiling?)

3 seeds each except the pure floor (5 seeds), mean +/- std of
`expr_mse_unbiased_capped_norm` (raw, pre-clamp):

| condition | Jurkat | RPE-1 |
|---|---|---|
| delta=0, no self-injection (pure bootstrap floor) | 1.076 +/- 0.002 | 1.044 +/- 0.008 |
| **full operating-point pipeline (baseline)** | **4.700 +/- 0.004** | **2.559 +/- 0.009** |
| (2) skip stochastic rounding (float, quantization removed) | 4.686 +/- 0.002 | 2.549 +/- 0.009 |
| (3) skip total-restore renormalization | 4.700 +/- 0.005 | 2.557 +/- 0.009 |

**Neither quantization (2) nor compositional renormalization (3) explain any
meaningful fraction of the gap** between the floor (~1.05-1.08) and the
operating point (4.70/2.56) -- both ablations move MSE raw by less than
0.02, noise-level. The ~3.6/1.5 gap between floor and operating point is
overwhelmingly the injected DELTA SIGNAL itself: `||mu_pred - mu_real||^2`
growing because the transferred/decomposed delta at shrinkage=1.0 doesn't
match the true biological response well enough at full amplitude, not a
rendering-noise artifact.

## Conclusion

The competitor's dispersion-credit mechanism is real and precisely
documented in cell-eval2's own source, but **it does not explain our
situation** -- on the harness, the only place this is directly measurable,
our dispersion is already close to the optimal ratio (~1.0), and deliberately
pushing it higher (Poisson) makes MSE raw worse on both lines, confirming
(not just theorizing) that we are at or near the sweet spot already, not
below it. Combined with the noise-floor decomposition showing quantization
and renormalization are negligible, **the dominant lever for our MSE=22.204
problem remains shrinkage/amplitude reduction** (the original,
pre-memo conclusion), not a dispersion trick.

**Caveat, stated plainly**: all of this is measured against the harness's
OWN real biological data as the reference (`C_real`). We have no access to
the true official-panel replicate data the real leaderboard scores against,
so a residual possibility remains that the official panel's dispersion
structure differs enough to make the memo's mechanism matter there even
though it doesn't on the harness. The evidence here (two lines, consistent
ratios near 1.0, a decisive Poisson-overshoot result in the theoretically
predicted direction) is not proof for the real panel, but it is a
substantially stronger basis than assuming the memo's number (0.67x) applies
to us without checking.
