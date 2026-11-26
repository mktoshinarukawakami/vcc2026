# Task 2 summary: co-expression accuracy x coverage, and distance from the transcription source

Session 2026-09-08. Backing detail: `coexpr_accuracy_coverage_curve.md`
(+ `.csv`), `transcription_source_distance.md` (+ `.csv`). Scripts:
`scripts/coexpr_accuracy_coverage_curve.py`,
`scripts/transcription_source_distance.py`.

Hold-outs: Jurkat (169 sig targets, 122,571 real-sig pairs) and RPE1
(172 targets, 132,497 pairs). Ground truth = each line's own Wilcoxon DE
(p_adj<0.05, target != feature), real_sign = sign(log2fc). Accuracy is over
that real-significant subset; coverage over all 18,102 axis genes.

Decision metric (user's): **yield = (2*acc - 1) * coverage**, coverage as a
fraction of the real-significant pairs. Reported both `yield_realsig` and
`yield_allgenes` (genes/pert / axis size).

---

## 1. No narrow |r| tier is worth wiring in -- confirmed again

For every signal, yield is **maximised at |r| >= 0 (no threshold, full
coverage)** and falls monotonically as the threshold tightens. The high-|r|
tiers reproduce the earlier dead end exactly:

| line | signal | |r|>=0.10 acc | cov %realsig | yield | vs |r|>=0 yield |
|---|---|---|---|---|---|
| Jurkat | coexpr | 0.761 | 2.9% | 0.015 | vs 0.281 |
| RPE1 | coexpr | 0.891 | 3.4% | 0.027 | vs 0.087 |
| RPE1 | integ:agree | 0.945 | 1.1% | 0.010 | vs 0.106 |

RPE1's 89-94% accuracy at |r|>0.10 is real but pays ~0.02-0.03 because it
covers ~3% of pairs. **Coverage dominates; a mediocre broad call beats an
excellent narrow one**, as the user's 93.6%x1% vs 75%x20% example predicted.
There is no usable operating point on the |r| axis.

## 2. What DOES move: add K562-GWPS to the transfer vote, keep co-expression as a fallback

`transfer:orion+K562` = 2-source sign vote (orion HCT116+HEK293T pooled,
K562-GWPS-bulk), abstain on a 1-1 split. vs orion alone, at |r|>=0:

| line | transfer:orion acc | orion+K562 acc | orion+K562 cov | 
|---|---|---|---|
| Jurkat | 0.634 | **0.700** (+0.066) | 65% |
| RPE1 | 0.598 | **0.666** (+0.068) | 64% |

K562 lifts sign accuracy ~6.7 pts on **both** lines (it also cuts coverage
~82%->64% via abstentions). Filling those abstentions with the co-expression
sign -- the weighted vote at w=0.1, i.e. "transfer sign where it has one,
else -sign(r)" -- is the best operating point found:

| line | best config | acc | coverage | yield_realsig | (transfer:orion baseline yield) |
|---|---|---|---|---|---|
| Jurkat | w=0.1, no |r| gate | 0.697 | 94.0% | **0.371** | (0.220) |
| RPE1 | w=0.1, no |r| gate | 0.641 | 90.1% | **0.254** | (0.157) |

So a measured +0.15 (Jurkat) / +0.10 (RPE1) in yield_realsig over the
current orion-only transfer sign. **Caveat**: the weighted vote with pure
+-1 signs only has three regimes -- transfer-priority (w<0.5), abstain-on-
disagree (w=0.5), coexpr-priority (w>0.5) -- so "w=0.1" means "transfer
first, co-expression fills the gaps", not a tuned scalar. Also this 2-source
vote is not identical to production's 3-way `combine_vote` (HCT116/HEK293T
kept separate, LOO-CV weights); treat the absolute numbers as indicative.

`integ:agree` (only predict where transfer and coexpr agree) gives higher
accuracy (Jurkat 0.82 / RPE1 0.71 at |r|>=0) but coverage collapses to
~30% / ~26% and yield is lower (0.19 / 0.11). Not preferred.

## 3. Distance from the transcription source -- only the variable-gene distance predicts the regime

Regime signal = `coexpr_acc - transfer_acc` (positive => lean co-expression;
the hold-out is "far" from Orion): **Jurkat +0.040, RPE1 -0.041** -- exactly
the user's observation (Jurkat coexpr 0.673 > transfer 0.634; RPE1 transfer
0.598 > coexpr 0.557; reproduced to 3 dp).

Control-only distances between the hold-out's own NTC log-CPM profile and
Orion's pooled NTC, shared axis. A metric "works" if Jurkat > RPE1:

| metric | Jurkat | RPE1 | predicts regime? |
|---|---|---|---|
| 1 - pearson r, all shared genes | 0.313 | 0.339 | NO (wrong order) |
| 1 - spearman r, all | 0.295 | 0.332 | NO |
| 1 - pearson r, **top-2000 most-variable genes** | **0.878** | **0.608** | **YES** |
| 1 - pearson r, TF/chromatin genes only | 0.392 | 0.423 | NO |
| mean \|log2(holdout/orion CPM)\| | 0.863 | 0.933 | NO |

Whole-transcriptome similarity is dominated by housekeeping genes, where
suspension Jurkat and epithelial RPE1 both sit ~tied against epithelial
Orion. Restricting to the genes that actually vary across Orion's own
controls exposes the real gap: Jurkat diverges hard (0.878), RPE1 much less
(0.608). "Most-variable" = top 2000 by CV across Orion's NTC pseudobulks
(only 2 pseudobulks available -> CV is HCT116-vs-HEK293T spread; a coarse
proxy, flagged).

**Two-point map** (all we have): with `d = 1 - pearson_r_var2k`,

    coexpr_advantage (= coexpr_acc - transfer_acc)  ~=  0.30 * (d - 0.743)

i.e. d > ~0.74 -> co-expression is the better standalone signal for that
context; d < ~0.74 -> transfer is. For D/E/F: compute this d against Orion
once the context's control cells are in hand. Two anchors only -- a first
guess, not a fitted law; re-fit when a third hold-out exists.

**Practical translation** (combining sections 2 and 3): the *optimal blend*
is transfer-primary + co-expression-fallback (w~=0.1) for **both** lines --
the regime difference does not move the argmax, it moves how fast yield
decays if you over-weight co-expression. High-d contexts (Jurkat-like) keep
useful yield even at w=0.5 (0.348); low-d contexts (RPE1-like) fall off
fast (w=0.5 -> 0.194, w>=0.6 -> <=0.13). So: **always transfer-first +
coexpr-fallback; only lean harder on co-expression when d_var2k is high.**
