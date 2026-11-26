# PDS structural investigation summary (2026-08-28)

Following the V6 real-leaderboard regression (Overall 0.0065 -> -0.0301,
pds_cosine still at coinflip 0.500), user's hypothesis: PDS is stuck not
because of kappa/delta scale (cosine is scale-invariant) but because the 300
predicted profiles are too similar to EACH OTHER, giving no ranking signal.

## 1. Confirmed decisively: predicted profiles are far more inter-correlated than real

reports/pert_correlation_structure.md -- off-diagonal pairwise cosine
similarity among perturbation delta vectors, real vs predicted (unshrunk
kappa*raw_delta, the locked config's downstream signal):

| line | real mean | predicted mean | ratio |
|---|---|---|---|
| Jurkat | 0.088 | **0.620** | ~7x |
| RPE1 | 0.092 | **0.526** | ~6x |

Real biology: different gene knockdowns are nearly orthogonal (median
cosine ~0.075). Our predicted deltas: median cosine 0.73-0.80 -- almost
every perturbation looks like almost every other one. This is the direct,
confirmed mechanism behind PDS's coinflip behavior, independent of kappa.

## 2. Three remedies tested (multi-seed where warranted)

All on top of the locked config (no-Poisson, z-branch lo=1/hi=2/alpha=0.7,
kappa=0.01). reports/renderer_combo_{line}_{cond}.md for full detail.

| condition | Jurkat avg_score | Jurkat pds | RPE1 avg_score | RPE1 pds |
|---|---|---|---|---|
| baseline (5 seeds) | 0.0433±0.0050 | 0.1286±0.0247 | -0.0337±0.0054 | 0.0054±0.0282 |
| **whiten (3 seeds)** | 0.0518±0.0074 | **0.1669±0.0301** | -0.0249±0.0057 | **0.0429±0.0146** |
| sharpen (1 seed) | 0.0096 | 0.0689 | -0.0441 | -0.0201 |
| shared_base (1 seed) | 0.0431 | 0.1441 | -0.0221 | 0.0237 |
| combo (1 seed) | 0.0322 | 0.1250 | -0.0211 | 0.0345 |

**Gram whitening**: consistently the best of the three on both lines and
both metrics (all 3 seeds beat the baseline mean on both avg_score and pds
for both lines), but the gain is modest (~0.03-0.04 on pds) and does not
clearly clear the naive "2*std of baseline" noise bar established earlier --
this is a real, small, positive, consistent effect, not the dramatic
+0.19 swing the single-seed measurement suggested earlier (that was
partly noise).

**Sharpening (sign(d)*|d|^1.5, pre-kappa)**: clearly WORSE on both lines,
both metrics (1 seed each, but the direction is unambiguous and large).
**Reject.**

**Shared bootstrap base**: roughly neutral to mildly positive, no clear win
over baseline. Not worth the added complexity/realism cost on its own.

**Combo (whiten+sharpen+shared_base)**: worse than whiten alone -- sharpen's
harm partially cancels whiten's gain. Confirms sharpen should be dropped.

## 3. Why whitening's real-world gain is smaller than hoped: it overshoots

Direct check (no harness needed): Gram-whitening the SAME predicted delta
matrix used above collapses its own pairwise cosine similarity to
**~0.0000 (both lines)** -- not to the real target of ~0.09. Gram whitening
forces exact orthogonality (`D_white @ D_white.T ~= I`) by construction; real
biology is NOT exactly orthogonal (redundant pathways, co-regulated gene
sets), so full whitening overshoots past the actual target structure. This
likely caps how much PDS can improve from whitening alone -- it fixes the
"too similar" problem but replaces it with a different, also-wrong
structure (too orthogonal) rather than the real one.

## Recommendation (not yet implemented)

1. **Adopt Gram whitening** -- it is the only one of the three tested
   remedies with a consistent, positive, multi-seed-confirmed (if modest)
   effect on both lines and both key metrics. Sharpening should be dropped;
   shared_base is optional/low-priority.
2. **Calibrate the whitening strength** rather than using full
   decorrelation: e.g. `K_reg^(-gamma/2)` for `gamma < 1` (a tunable
   interpolation between raw and fully-whitened), or shrink the target Gram
   matrix toward the REAL data's own ~0.09 mean off-diagonal structure
   instead of toward identity. Not implemented or tested here -- proposed
   next step, needs its own harness sweep before submitting.
3. Given the magnitude of the correlation-structure gap (6-7x) and the
   modest size of whitening's measured gain, this alone is unlikely to fully
   close PDS to real-leaderboard-competitive levels (top scores implied
   pds~0.82 per the user's own framing) -- worth setting expectations
   accordingly before another submission round.

No submission slot used for this round of testing.
