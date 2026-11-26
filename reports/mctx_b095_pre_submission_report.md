# Per-context pb amplitude for B/claim = 0.95 (k=100, lambda=1): pre-submission report (2026-10-07)

Base: otafuku sauce. Single change: per-context pb amplitude m, set so the estimated (render-approximation) B/claim is about 0.95 in every context. Relative per-target allocation is unchanged (lambda=1, no K562-missing scaling). k=100 collapse, CPM side, SVD-4, vote, pseudocount, neighbour cap and random seeds are unchanged from otafuku.

## 1. Starting m and what it means
- Starting m computed from otafuku's own measured B(m=1) and claim (estimated via the local jackknife proxy, not the true reference-side correction): A 1.3857, B 1.5210, C 1.5148.
- This is NOT a claim that the estimated claim equals the true scoring-side correction. "Estimated claim" here means the same local proxy (C_ctrl from real control cells) used throughout this session, not the real competition reference.
- These are starting values; the render below is the actual object, and its own B/claim is what is checked.

## 2. Gates (rendered)
| context | m applied | B | claim (local proxy) | B/claim |
|---|---|---|---|---|
| A | 1.3857 | 0.180346 | 0.189837 | 0.9500 |
| B | 1.5210 | 0.205402 | 0.215935 | 0.9512 |
| C | 1.5148 | 0.208710 | 0.219380 | 0.9514 |

All three satisfy B/claim <= 1. Production-matched diff-space cosine (self-gene term included, reports/mctx_b095_diffcos_diagnostic.md): median 1.0000 in every context, 0 targets below 0.9.

## 3. Pseudobulk direction, base (otafuku) vs candidate (all 300 panel genes excluded, PDS-style)
| context | n | cosine median | p10 | min |
|---|---|---|---|---|
| A | 300 | 0.999999 | 0.999999 | 0.999998 |
| B | 300 | 0.999964 | 0.999952 | 0.998878 |
| C | 300 | 0.999961 | 0.999954 | 0.999878 |

Context A's amplitude barely moved from otafuku (1.3857 vs 1.3863), so its direction is essentially unchanged. B and C raised amplitude by about 10% and show a correspondingly larger (but still small) direction shift. PDS is per-target scale-invariant (cosine), so this amplitude change by itself should not move PDS; any PDS change reflects the render's own sampling, consistent with the direction numbers above.

## 4. DE comparison vs otafuku (tested genes, control CPM >= 5)
| context | LFC |diff| p50/p90/p99 | n_pred median (base -> candidate) | sign flips (all calls) |
|---|---|---|---|
| A | 0.0019 / 0.0159 / 0.0705 | 6093.5 -> 6090.5 | 78,953 / 2,975,400 |
| B | 0.0275 / 0.117 / 0.3396 | 5145.0 -> 5147.5 | 576,864 / 2,878,800 |
| C | 0.0157 / 0.0817 / 0.2094 | 5661.0 -> 5670.0 | 419,880 / 3,033,000 |

Stratified flips (both base and candidate |LFC| >= threshold; diagnostic only, no render-noise baseline):
| context | thr | flips | denominator | rate |
|---|---|---|---|---|
| A | 0.1 | 88 | 773,534 | 0.01% |
| A | 0.2 | 0 | 318,810 | 0.00% |
| B | 0.1 | 34,093 | 679,791 | 5.02% |
| B | 0.2 | 5,314 | 282,409 | 1.88% |
| C | 0.1 | 6,318 | 640,717 | 0.99% |
| C | 0.2 | 137 | 269,643 | 0.05% |

n_pred barely moves in any context despite B's 10% amplitude increase. Context B has the largest LFC shift and flip rate of the three, consistent with it having the largest amplitude change. DE invariance is NOT guaranteed by this change and was not observed to hold exactly, though the practical effect on n_pred is small.

## 5. Decision rules (provisional, set before submission)
- Same provisional MSE thresholds as the lambda experiment: < 0.930 promising, > 0.936 reject, between hold.
- Adoption requires PDS, DE metrics and Overall together; an MSE-only gain with worse Overall is not auto-promoted.
- No numeric MSE prediction: there is no evidence base in this session to quantify the effect of this reallocation beyond the measured B/claim/direction/DE numbers above.

## 6. Plan
- This test uses k=100 (otafuku's own setting). After this result, the same B/claim=0.95 rule will be tried with k=200 (slot A's setting) for comparison, with slot A's existing artefacts retained.
- Submission, if made, uses the user-specified model name and the current VCC_TOKEN.

## 7. Artefacts
- Build: scripts/mctx_b095_build.py (K_COLLAPSE=100, MCTX as in section 1/2).
- Output dir: ...pbvoteagree-punchnorm1.15_mctx-b095-k100-lambda1
- DE: scripts/de_compare_lambda.py (TAG=mctx; per-gene tables reports/mctx_de_pergene_{A,B,C}.parquet)
- Direction: scripts/pb_direction_compare.py (TAG=mctx; reports/mctx_pb_direction_compare.csv)

## 8. Prep result
- pred_mctx_b095.vcc sha256: e6eb52928e4e7e79b9d7baf95a6e5c78a5fbf1fc22631166fb23b3e10f87545e
- Not submitted yet; awaiting the user-specified model name.
