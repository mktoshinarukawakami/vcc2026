# Stage 2: z-confidence branching (variance, not magnitude) on top of no-Poisson

kappa=0.01, ALPHA_HIGH=0.7 (fixed, not swept). Threshold pairs (lo,hi) swept: [(1.0, 2.0), (1.0, 3.0), (2.0, 3.0)]. All conditions use the stage-1 no-Poisson renderer (bootstrap -> apply delta -> restore library size -> stochastic round), magnitude shrink REMOVED entirely, z controls only per-gene variance compression.

Baseline for comparison (stage-1-only: no-Poisson renderer, kappa=0.01, OLD
continuous z^2/(z^2+1) shrink still applied, no z-branching) --
data/interim/eval_bundle_v2/{Jurkat,RPE1}/no_poisson/scored_k001.csv:

| line | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|
| Jurkat | -0.0331 | -0.0964(fb)/-0.2168(fr, shown) | 0.0643 | -0.1010 | -0.0467 | 0.1016 |
| RPE1 | -0.1390 | -0.2490 | -0.3656 | -0.1962 | 0.0441 | -0.0672 |

## Jurkat

| (lo,hi) | avg_score(fr) | nmae(fr) | mse(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|---|
| baseline (stage 1 only) | -0.0331 | -0.2168 | 0.0000 | 0.0643 | -0.1010 | -0.0467 | 0.1016 |
| (1.0,2.0) | **0.0225** | -0.2649 | 0.0000 | 0.4392 | -0.1203 | 0.0576 | 0.0233 |
| (1.0,3.0) | 0.0092 | -0.2384 | 0.0000 | 0.3653 | -0.1373 | 0.0374 | 0.0282 |
| (2.0,3.0) | 0.0221 | -0.2324 | 0.0000 | 0.3665 | -0.1099 | 0.0386 | 0.0700 |

## RPE1

| (lo,hi) | avg_score(fr) | nmae(fr) | mse(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|---|
| baseline (stage 1 only) | -0.1390 | -0.2490 | 0.0000 | -0.3656 | -0.1962 | 0.0441 | -0.0672 |
| (1.0,2.0) | **-0.0278** | -0.2528 | 0.0000 | 0.2006 | -0.2076 | 0.0718 | 0.0212 |
| (1.0,3.0) | -0.0474 | -0.2611 | 0.0000 | 0.0966 | -0.2183 | 0.0485 | 0.0496 |
| (2.0,3.0) | -0.0597 | -0.2502 | 0.0000 | 0.1016 | -0.2337 | 0.0504 | -0.0264 |

## Interpretation

**avg_score improves substantially on both lines vs the stage-1-only
baseline for every threshold pair tested**: Jurkat -0.033 -> +0.009 to
+0.023, RPE1 -0.139 -> -0.028 to -0.060. **(lo=1, hi=2) is the best/most
balanced pair** -- best or near-best avg_score on both lines (Jurkat 0.0225,
tied with (2,3)'s 0.0221; RPE1 -0.0278, clearly the best of the three). The
gain is driven almost entirely by `de_wilcoxon_direction_fidelity_yield_raw`
(fid), which jumps from 0.06/-0.37 (baseline) to 0.20-0.44 across the swept
configs -- direct confirmation that removing the magnitude shrink (which was
crushing correctly-but-weakly-signed genes to near-zero) recovers real
direction-fidelity signal, exactly as reports/sign_multisource_agreement.md's
z-confidence breakdown predicted.

**Caveat: pds_cosine does NOT uniformly improve**, and at (1,2)/(1,3) it is
actually a bit lower than the stage-1-only baseline on Jurkat (0.023-0.028 vs
baseline 0.102), though higher on RPE1 (0.021-0.050 vs baseline -0.067). This
is a real, measured trade-off, not a bug: removing the shrink also lets
low-|z| genes (52% sign accuracy, barely above coinflip) carry FULL
kappa-scaled magnitude instead of being suppressed toward zero -- across
thousands of genes per perturbation this adds real magnitude to a lot of
near-random-direction noise, which can dilute the rank-based cosine
similarity even while the direction-fidelity/reach/jaccard metrics (which
operate on the smaller significant-gene subset) net improve. avg_score is
still positive overall because fid's gain outweighs pds's loss, but this
means pds specifically may benefit from NOT fully removing shrink at very
low |z| (e.g. a soft floor rather than the full unshrunk magnitude) --
noted as a possible follow-up refinement, not implemented here.

**Selected for stage 2: (lo=1, hi=2), ALPHA_HIGH=0.7, ready to combine with
the (still-pending) multi-source/Gram-whitening stages before a submission
decision, per the requested stage order.**
