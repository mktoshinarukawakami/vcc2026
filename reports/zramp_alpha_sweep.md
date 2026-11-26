# z-ramp selection-ranking exponent sweep (2026-09-18/19)

Tests whether ranking z-ramp candidates by `score = |delta|^alpha / need^(1-alpha)`
(descending), instead of production's "cheapest-first" (need ascending,
`alpha=0` in this parameterization), changes anything -- budget (n_hat) and
candidate-pool cutoffs held identical to `cheapest`, isolating ONLY the
ranking-among-candidates step. Jurkat + RPE1, 1 seed, current-production D
(v5 K562:HCT:HEK=3:1:1 sign-vote + dual-moment IPF).

## Result: flat. No alpha meaningfully beats `cheapest` on either line.

| line | metric | delta range across alpha in {0.3,0.5,0.7,1.0} |
|---|---|---|
| Jurkat | avg_score / pds / fid / jac | within +/-0.002 (noise floor) |
| Jurkat | reach | -0.0012 to -0.0098 (small, consistently negative) |
| RPE1 | avg_score / pds / fid / jac | within +/-0.002 (noise floor) |
| RPE1 | nmae | -0.0002 to -0.0021 (small, consistently positive) |
| RPE1 | reach | +0.0011 to +0.0038 (small, consistently positive) |

No single alpha stands out; the small consistent Jurkat-reach-down /
RPE1-reach-up split mirrors the session's recurring cross-line asymmetry
pattern but is too small in magnitude (<0.01) to be actionable on its own.

## Interpretation

Consistent with `reports/npred_jac_inversion.md`'s finding that our
production n_pred (~5,100-6,150/target, exact re-scored count) is ~25-100x
the memo-implied real reference range (~50-240/target): with the call
budget already this oversized, the marginal genes filling out a
fixed-size list are effectively noise regardless of whether that noise is
ranked by need or by effect size -- reordering which noise genes get
boosted first doesn't address having far too many total calls. **The
ranking exponent is not the lever; budget size is.**

## Verdict: NOT adopted (no config clears any bar), and not worth revisiting
at this budget scale. Re-test only after a budget-size reduction is tried
first (the directly implicated, likely larger-impact lever from the n_pred
finding) -- the ranking question may become relevant again at a much
smaller n_hat, where which genes get the (now scarce) slots matters more.
