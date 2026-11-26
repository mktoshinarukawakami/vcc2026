# Sparsity release: called-set definition comparison (all candidates tested)

2026-08-29. Jurkat, shrinkage=1.0, seed=11, all measured against the exact
same baseline render. All numbers from `reports/sparsity_release_test_Jurkat_shrink1.0.csv`
and `reports/sparsity_release_threshold_sweep_Jurkat_shrink1.0.csv`.

| condition | called set | PDS | MSE raw | MSE Δ | FID | FID Δ | REACH | REACH Δ | avg_score |
|---|---|---|---|---|---|---|---|---|---|
| baseline (no release) | -- | 0.6127 | 4.7053 | -- | 0.4343 | -- | **+0.0273** | -- | 0.1150 |
| `eq_1` (3/3 unanimous) | 20.7% (mean 1684 genes/pert) | 0.6127 | 4.7090 | +0.0037 | 0.5368 | +0.1025 | **-0.0310** | -0.0583 | 0.1140 |
| `ge_2_3` (>=2/3 agree) | 28.7% (mean 2333 genes/pert) | 0.6127 | 4.7166 | +0.0113 | 0.5518 | +0.1175 | **-0.0434** | -0.0707 | 0.1220 |
| `gt_0` (any agreement) | 89.7% (mean ~7300 genes/pert) | 0.6127 | 4.7616 | +0.0563 | 0.5601 | +0.1258 | **-0.0499** | -0.0771 | 0.1296 |

## Reading it honestly

**PDS is bit-for-bit identical across all four conditions** (0.6127 exactly)
-- the invariance claim holds regardless of called-set breadth, confirmed
again.

**None of the three called-set definitions satisfy your selection criterion**
(REACH stays positive while FID rises). REACH is negative in ALL THREE, and
the relationship is monotonic and clean: narrower called set -> smaller FID
gain but also smaller REACH damage; broader called set -> bigger FID gain
but worse REACH damage. `eq_1` (the narrowest possible under our 3-source
design) comes closest to breaking even but still lands at -0.031, not
positive.

`eq_1`'s called-set size (20.7%) is reasonably close to the memo's cited
~31% scale, and `ge_2_3`'s (28.7%) is closer still -- so the SIZE isn't the
problem; REACH degrades smoothly with size regardless of which specific
definition produces that size. This suggests the issue isn't which
threshold on `conserved_score` is used, but something about the
redistribution MECHANISM itself (uniform multinomial across all cells) or
how REACH is computed on our harness that differs from whatever produced
the source memo's numbers. Candidates for what to try next, none attempted
yet: (a) a narrower called set than 3/3-source-agreement is possible if
some other confidence signal is layered on top (e.g. requiring |delta| above
some magnitude too, though that reopens the "double criterion" concern you
flagged for the first attempt); (b) a less aggressive redistribution than
uniform (e.g. weighted toward the current column's existing nonzero cells,
spreading only partially rather than as evenly as possible); (c) checking
whether REACH's negative reading here is itself a harness-specific artifact,
given how many other metrics have diverged from the real leaderboard this
session.

**Recommendation given your own criterion**: none of these three pass yet.
Worth flagging clearly rather than picking the "least bad" one and calling
it settled.
