# n_pred: harness vs. production discrepancy (2026-09-21)

## The two numbers, confirmed

- **Production (exact, direct measurement, not inversion)**: median n_pred
  5,100-6,150/target across contexts A/B/C, from the ACTUAL submitted
  "nikujaga" prediction (real-LB 0.1310) re-scored against the real
  official context controls (`scripts/production_npred_check.py`).
  Re-verified here by reading `de_pred_A.parquet` directly: 300/300
  targets, min 5,293, median 6,137.5, max 7,337 significant genes -- every
  single target is in the thousands. No bug.
- **Harness (Jurkat, vote_b1/nocap, current production D-construction
  recipe)**: n_pred ~590-622/target (3 seeds), measured the same way
  (own-gene-excluded p_adj<0.05 count from re-scored `de_pred.parquet`).

## Ruling out the obvious explanations

- **Testable-gene-universe size is similar, not 10x different**: production
  context A has 9,923 genes at control CPM>=5 (of 18,533 total); Jurkat
  harness has 8,125 (its panel was pre-filtered to already-detected genes,
  so ALL of it passes the gate). ~1.2x, not 10x.
- **Control-pool-size statistical power is NOT the explanation**: production
  scores against 18,400 real official control cells vs. the harness's
  3,000-cell NTC pool. Wilcoxon SE scales as sqrt(1/400 + 1/n_ctrl) --
  computed ratio is only **1.053x** (3000 vs 18400), nowhere near enough to
  explain the gap.

## The real gap is in CALLING RATE, not just raw count

| | testable genes | n_pred/target | **calling rate** |
|---|---|---|---|
| Production (context A) | 9,923 | 6,137.5 | **61.9%** |
| Jurkat harness (vote_b1) | 8,125 | ~590-622 | **~7.3-7.7%** |

Production calls **~62% of every single target's entire testable gene
panel significant.** The harness calls ~7-8%. This is an ~8x difference in
calling RATE (not just absolute count), and it survives controlling for
both panel size and control-pool statistical power. Something about the
ACTUAL submitted D-matrix / render (built on the full 300-target, 18,533
-gene competition axis from the real vote sources) produces far more
widespread significant deltas than the Jurkat-harness rebuild of the same
recipe on Jurkat's own 184-target, 8,125-gene panel. Root cause not yet
isolated (candidates: different vote-source coverage/magnitude on the
production gene axis vs. Jurkat's own panel intersection; template
diversity from the render's control-cell pool; the two builds are
genuinely different data, not just different scale).

## Implication (important, not yet acted on)

**Harness-based validation of budget/call-count fixes may not transfer to
production.** The Jurkat/RPE1 harness's own n_pred is already close to the
top team's post-cut level (~600) even under "current production" settings
-- hard-cap experiments run there are testing a problem (massive
overcalling) that doesn't manifest at harness scale nearly as severely as
it does in the real submission. A harness config that "looks fine" (no
overcalling to fix) tells us little about whether it fixes production's
actual ~62%-calling-rate problem. Confirming a budget-cut fix credibly
likely requires testing directly on the production-scale D matrix
(`v11_D_final_{A,B,C}_...npy`) against the real official context controls,
not the Jurkat/RPE1 harness -- a heavier, different validation loop than
what's been used this session. Not yet built; flagging before spending more
effort on harness-only budget experiments.
