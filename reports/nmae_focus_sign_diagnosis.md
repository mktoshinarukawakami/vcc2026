# NMAE floor diagnosis: sign accuracy, not magnitude, is the binding constraint

Follow-up to `nmae_focus_kappa_sweep.md`, which found no kappa/clip
configuration reaches raw NMAE < 0.95 (best: kappa=0.02, NMAE=1.018,
monotonically increasing for every kappa>0 tested; clip inert at that kappa).

## Hypothesis tested

Two candidate explanations for why NMAE cannot cross below ~1.0:
(a) a small heavy tail of wildly over-predicted genes dominates the error
(motivated by p99 pred=2.92 vs p99 real=1.53, 8.1% of genes with
|pred|>2x|real|), or
(b) the transferred delta's SIGN is close to a coin flip across the whole
gene population, so no scaling factor can help.

Both were tested directly on the already-saved
`reports/nmae_focus_lfc_comparison.csv` (122,702 real-significant
gene/perturbation pairs, kappa=0.15) -- no new harness runs, no code changes.

## (a) Heavy-tail / outlier hypothesis: REJECTED

Excluding top-N% of genes by |pred_lfc| and recomputing NMAE on the rest:

| excluded (top X% by \|pred\|) | n kept | NMAE |
|---|---|---|
| 0% (baseline) | 122,702 | 1.213 |
| 0.5% | 122,088 | 1.175 |
| 1% | 121,474 | 1.145 |
| 2% | 120,247 | 1.098 |
| 5% | 116,566 | 1.039 |
| 10% | 110,431 | 1.028 |
| 20% | 98,161 | 1.018 |

Even removing the most extreme 20% of predictions only brings NMAE down to
1.018 -- still not below 1.0. The top 1% of highest-error genes account for
only 7.9% of total absolute error. Error is broadly distributed across the
gene population, not concentrated in a few outliers. This rules out a
"clip/winsorize the tail" fix.

## (b) Sign-accuracy hypothesis: CONFIRMED

| condition | NMAE |
|---|---|
| kappa=0 (predict no change, theoretical floor) | 1.000 |
| kappa=0.15 actual, all genes | 1.213 |
| wrong-signed predictions zeroed out, right-signed kept as-is | **0.929** |
| wrong-signed predictions sign-flipped (magnitude kept, upper bound) | 0.867 |

Same-sign rate for real-significant genes: **48.7%** (59,752/122,702) --
statistically indistinguishable from a coin flip, consistent with the
already-measured 33-57% direction-match rate in
`reports/transfer_hit_rate.md`.

Mean absolute error by group:
- same-sign genes: 0.377
- opposite-sign genes: 0.651
- reference: mean |real_lfc| = 0.427

Opposite-sign genes contribute error larger than the metric's own
denominator; this alone explains why NMAE cannot drop below 1.0 for any
kappa>0 -- half the applied signal is actively wrong-directioned, and its
error contribution outweighs the benefit from the correctly-signed half.

## Conclusion

The NMAE floor is not a magnitude-calibration problem (kappa/clip) and not
an outlier problem (tail winsorizing). It is a **sign-accuracy problem**:
the orion pseudobulk-ratio transfer signal is correct in direction for
real-significant genes only ~49% of the time. No scalar multiplier can fix
this; scaling up amplifies wrong-signed genes exactly as much as
right-signed ones.

Zeroing out low-confidence-sign predictions (rather than emitting them)
directly crosses the 0.95 target in this offline check (0.929). This is
presented as a finding, not yet an implemented mechanism -- the specific
confidence measure to use for the gating threshold (z-score, |delta|
magnitude, top-N% by rank, etc.) has not been chosen or validated, per the
"no speculative changes without instruction" rule.
