# Multi-source sign agreement vs orion-alone (Jurkat/RPE-1 ground truth)

Anchor: orion-alone sign accuracy on real-significant genes was measured at **48.7%** (Jurkat, post-render) in reports/nmae_focus_sign_diagnosis.md. This check uses RAW (pre shrink/kappa/render) transfer delta sign directly -- shrink and kappa are both >=0 and never flip sign, so this is equivalent but cheaper, matching the methodology already used in reports/transfer_hit_rate.md.

Sources (9, target-coverage in parentheses): orion_pooled(17399), replogle_K562(1806), vcc2025_H1(149), jiang_A549(214), jiang_MCF7(214), jiang_HT29(214), jiang_HAP1(214), jiang_BxPC3(214), jiang_K562(214)

## Jurkat (n_pairs=122571)

| method | n_pairs (coverage) | sign accuracy |
|---|---|---|
| A. orion_pooled alone (baseline) | 101012 | 0.6335 |
| B. >=2 sources speak, majority agrees (hard filter) | 47309 | 0.7634 |
| C. all sources, majority vote (n_speaking>=1), unweighted | 74991 | 0.6973 |
| C. same pairs, weighted by sqrt(n_speaking) | 74991 | 0.7126 |

Accuracy by corroboration level (method C's universe, unweighted per bucket):

| n_sources_speaking | n_pairs | accuracy |
|---|---|---|
| 1 | 27682 | 0.5844 |
| 2 | 45092 | 0.7636 |
| 3 | 499 | 0.6954 |
| 4 | 4 | 1.0000 |
| >=5 | 1714 | 0.7765 |

## RPE1 (n_pairs=132497)

| method | n_pairs (coverage) | sign accuracy |
|---|---|---|
| A. orion_pooled alone (baseline) | 106409 | 0.5978 |
| B. >=2 sources speak, majority agrees (hard filter) | 45964 | 0.7251 |
| C. all sources, majority vote (n_speaking>=1), unweighted | 87252 | 0.6560 |
| C. same pairs, weighted by sqrt(n_speaking) | 87252 | 0.6675 |

Accuracy by corroboration level (method C's universe, unweighted per bucket):

| n_sources_speaking | n_pairs | accuracy |
|---|---|---|
| 1 | 41288 | 0.5790 |
| 2 | 41215 | 0.7279 |
| 3 | 3731 | 0.7529 |
| >=5 | 1018 | 0.5118 |

## Combined Jurkat+RPE1 (n_pairs=255068)

| method | n_pairs (coverage) | sign accuracy |
|---|---|---|
| A. orion_pooled alone (baseline) | 207421 | 0.6152 |
| B. >=2 sources speak, majority agrees (hard filter) | 93273 | 0.7445 |
| C. all sources, majority vote (n_speaking>=1), unweighted | 162243 | 0.6751 |
| C. same pairs, weighted by sqrt(n_speaking) | 162243 | 0.6888 |

Accuracy by corroboration level (combined):

| n_sources_speaking | n_pairs | accuracy |
|---|---|---|
| 1 | 68970 | 0.5811 |
| 2 | 86307 | 0.7465 |
| 3 | 4230 | 0.7461 |
| 4 | 4 | 1.0000 |
| >=5 | 2732 | 0.6779 |

## Bonus finding: orion's own |z| as a confidence gate (independent of multi-source)

**Method A here (63.4%/59.8% raw, pre-render) is well above the 48.7% figure in nmae_focus_sign_diagnosis.md** -- that 48.7% was measured POST-render (after z-shrinkage `shrink=z^2/(z^2+lambda)`, kappa scaling, Poisson resampling, and DE re-calling), not on the raw transfer delta directly. shrink/kappa never flip sign (both >=0), so the two numbers should track unless the render step is destroying signal for a subset of genes. The breakdown below confirms it does: orion's own within-dataset |z| (SE-based, from compute_signals_ensembl) predicts raw sign accuracy directly -- weak-z genes (about half the real-significant population, |z|<1) sit at 52-56% (~coinflip, exactly where continuous shrink-to-zero would crush them into Poisson noise in the render), while |z|>3 genes reach 70-77%. **This means z-gating the renderer (hard-threshold or steeper shrink curve, instead of the current continuous z^2/(z^2+1) shrink) is a lower-cost, immediately actionable lever, additive to and independent of the multi-source approach below.**

| |z| bin | n_pairs | sign accuracy |
|---|---|---|
| (0.0, 0.5] | 48128 | 0.5191 |
| (0.5, 1.0] | 42688 | 0.5634 |
| (1.0, 1.5] | 33834 | 0.6100 |
| (1.5, 2.0] | 24672 | 0.6473 |
| (2.0, 3.0] | 27479 | 0.7010 |
| (3.0, 5.0] | 18081 | 0.7682 |
| (5.0, inf] | 12539 | 0.7023 |

**Best sign accuracy found (multi-source methods): 0.7445** (CROSSES the 60% priority threshold). Note the correct baseline to beat is 63.4%/59.8% raw-orion-alone (measured here), not the 48.7% post-render figure -- see bonus finding above.
