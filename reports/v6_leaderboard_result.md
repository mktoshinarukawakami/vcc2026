# V6 real leaderboard result: REGRESSION vs V5, despite local harness gains

Entry `6Gqj9nFmKVOniV8cwX1o`, model `orion-v6-nopoisson-zbranch-k001`,
submitted 2026-08-28T04:05:52Z, status `published` (`is_final: false` --
possibly not the settled/final score).

## Headline: Overall regressed

| | V5 (kappa=0.01, old shrink+Poisson) | V6 (no-Poisson + z-branch, kappa=0.01) |
|---|---|---|
| Overall | **0.0065** | **-0.0301** |
| Rank | (not recorded) | 224 |
| pds_cosine (raw) | 0.510 (coinflip) | 0.500 (still coinflip) |
| expr_mse (raw) | 1.959 | **1.429 (improved, as predicted)** |
| de_wilcoxon_lfc_nmae (raw) | (not recorded) | 1.023 |
| direction_fidelity (raw) | (not recorded) | 0.481 |
| direction_reach (raw) | (not recorded) | 0.055 |
| sig_jaccard (raw) | (not recorded) | 0.027 |

Component scores (each already scaled/anchored, sum/6 = Overall):
score_pds=+0.0013, score_mse=0, score_nmae=-0.0372, **score_fid=-0.1083**,
score_reach=-0.0271, score_jac=-0.0095.

## The MSE fix worked as predicted; everything else did not carry over

`expr_mse` raw dropped 1.959 -> 1.429, consistent in direction with the local
stage-1 finding (Poisson removal cut the noise floor substantially). But:

- **pds_cosine is unchanged at coinflip (0.500)**, despite local Jurkat/RPE-1
  harness readings in the 0.10-0.17 range (from_replicate, a different
  normalization than this raw value, but the qualitative direction --
  "clearly better than coinflip" -- did not transfer).
- **score_fid is strongly NEGATIVE (-0.108)** on the real leaderboard, while
  the local harness measured fid clearly POSITIVE on both Jurkat
  (0.44 from_replicate) and RPE-1 (0.20 from_replicate) for this exact
  config. This is the single largest driver of the Overall regression and
  the biggest unexplained discrepancy.
- reach and jaccard are also net-negative contributors, though smaller.

## Leading suspect: Context C

The local harness only ever validated against Jurkat (context A analogue)
and RPE-1 (context B analogue) ground truth -- there is no local proxy for
**Context C**, which earlier investigation identified as an *unmatched*
cell line (git: "Identify VCC2026 A/B/C cell lines: A=Jurkat, B=RPE-1,
C=unmatched"). The z-branch thresholds (lo=1, hi=2) and even the base orion
transfer signal's reliability were never checked against anything
resembling Context C. If Context C performs badly -- plausible, given it's
literally uncalibrated -- it is 1/3 of the real leaderboard average and could
swing the aggregate from local-positive to real-negative on its own,
especially for fid/reach where the local Jurkat+RPE-1 readings were clearly
positive.

Not yet confirmed -- this is the leading hypothesis, not a verified root
cause. The real leaderboard does not expose a per-context breakdown via
`vcc status`, so confirming this would require either a per-context local
proxy (none currently exists for context C) or inference from what's
already known about the 3-context anchor composition
(`vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4`).

## Not yet done

No rollback or further change has been made. This regression has not been
root-caused. Recommend investigating Context C's identity/behavior before
any further submission, rather than iterating blind on Jurkat/RPE-1 alone
again -- the same trap that produced this gap between local and real
results once already.
