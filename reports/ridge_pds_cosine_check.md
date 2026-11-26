# Ridge-transfer blend -- PDS proxy (mean pairwise cosine of the 300 target deltas)

pc=100000, rank=128, k_proj=512. Reference: pc_collapse_cosine.py gave pc=0 -> 0.243, pc=1e5 -> 0.143 (post-vote, this same panel).

| w | cos(post-vote) | cos(ctrl-cov+clip, ctx A) | cos(ctx B) | cos(ctx C) |
|---|---|---|---|---|
| 0.0 | 0.0450 | 0.0561 | 0.0563 | 0.0562 |
| 0.25 | 0.0453 | 0.0488 | 0.0489 | 0.0488 |
| 0.5 | 0.0445 | 0.0448 | 0.0449 | 0.0449 |
| 0.75 | 0.0375 | 0.0375 | 0.0376 | 0.0375 |

w=0 post-vote cosine = 0.0450 (the reference).

## Verdict: CLEAR DROP -> proceed to full harness

The **post-ctrl-cov-deflate** cosine (closest to what feeds the render) falls
**monotonically**: 0.0561 -> 0.0488 -> 0.0448 -> 0.0375, i.e. ~20% at w=0.5,
~33% at w=0.75, identical across all 3 contexts. The 300 target profiles
become measurably less mutually similar after the blend -- exactly the
noise-cancellation signature (independent line-specific noise averages down
regardless of the map's modest R^2).

Post-vote cosine is flat to w=0.5 then drops at w=0.75 -- the blend's effect
only becomes visible AFTER ctrl-cov-deflate strips the shared control-
covariance structure, leaving the target-specific part where the line noise
lived.

Caveat: a cosine drop alone doesn't prove PDS *improves* -- it could also be
the blend shrinking |delta| toward the mean (||blend||/||raw|| ~ 0.92 at
w=0.5, ~0.90 at w=0.75). w=0.75's accelerated drop + larger magnitude loss
looks like over-blending; **w=0.5 is the cleaner operating point** (20% cosine
reduction, 8% magnitude loss).

This flips the earlier sign-accuracy verdict: sign was flat (noise), but the
discrimination proxy moves clearly. Per the pre-set rule -> **run the full
harness** (avg_score / PDS / FID) to see if the cosine drop translates to a
real PDS gain. Doing that needs pdex-fast scoring (scanpy is 20min/run), so
the eval bundles get rebuilt with pdex first.
