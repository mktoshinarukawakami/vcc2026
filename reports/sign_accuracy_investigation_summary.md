# Sign-accuracy investigation summary (2026-08-28)

Context: V5 submission (kappa=0.01) scored Overall=0.0065 (self-best) but raw
PDS collapsed to 0.510 (coinflip level). 1st place: Overall=0.1899, NMAE
raw=0.892, FID scaled=+0.003. Their NMAE<1.0 implies correctly-directed
predictions, unlike our measured sign accuracy. Three verifications were run,
harness-only, no submission slots used. Full detail in the three linked
reports; this is the cross-cutting synthesis and priority ranking.

## 1. Multi-source agreement (reports/sign_multisource_agreement.md)

**A prerequisite correction surfaced first**: the previously-reported 48.7%
sign accuracy (reports/nmae_focus_sign_diagnosis.md) was measured POST-render
(after z-shrinkage, kappa scaling, Poisson resampling, DE re-calling), not on
the raw transfer delta. Measuring raw orion delta sign directly against
Jurkat/RPE-1 real-significant genes gives **63.4% / 59.8%** -- meaningfully
above coinflip. The gap traces to orion's own within-dataset |z| confidence:
sign accuracy rises monotonically from 52% at |z|<0.5 (about half the
real-significant population) to 77% at |z|>3. The render pipeline's
continuous shrink toward zero for low-|z| genes, followed by Poisson noise,
is destroying real (if weak) directional signal for roughly half the gene
population.

Multi-source combination (orion pooled + replogle K562 + jiang x6 lines +
vcc2025 H1, nadig-Jurkat/replogle-RPE1 excluded as circular with the ground
truth) does help further, at a coverage cost:

| method | Jurkat | RPE1 | combined coverage |
|---|---|---|---|
| orion alone (raw, corrected baseline) | 63.4% | 59.8% | 100% (~82% of sig pairs have orion) |
| >=2 sources agree (hard filter) | 76.3% | 72.5% | ~43% of sig pairs |
| all sources, sqrt(n)-weighted vote | 71.3% | 66.8% | ~74% of sig pairs |

**Both the >=60% threshold and the corrected 63.4%/59.8% baseline are beaten
by multi-source agreement**, with a clear accuracy/coverage trade-off
(consensus-filtering trades recall for precision, same shape as any
inverse-variance-weighting scheme).

## 2. Orion HCT116/HEK293T pooling (reports/sign_orion_line_pooling.md)

Confirmed by code inspection: current production pools (means) both lines
today (filters only on `target_gene`+`kd_quality`, not `cell_line`). This
turned out to **help, not hurt** -- pooled (63.5%/59.8%) beats either single
line alone (HCT116 60.0%/58.7%, HEK293T 60.8%/56.4%). Restricting to the
subset where both lines agree in sign lifts it further to 68.3%/63.8% at ~57%
coverage -- this is the same phenomenon as the multi-source consensus filter
above (orion's two lines behave as 2 independent low-corroboration sources),
not evidence that pooling itself is broken. **No change needed to the
pooling behavior itself**; if a concordance gate is implemented per finding
1, orion's two lines should be treated as 2 of the voting sources rather than
pre-pooled into 1.

## 3. Renderer noise floor (reports/renderer_noise_floor.md)

**This is the most consequential finding for the MSE-raw gap specifically.**
"MSE raw" (`expr_mse_unbiased_capped_norm`, `run`-step mean, matching the
leaderboard's raw/unscaled convention) with the delta signal fully OFF
(zero downstream delta AND zero self-target knockdown -- pure Poisson
resample of the bootstrapped NTC baseline, no biological signal of any kind):

| line | Condition A (no signal) | Condition A2 (self-KD only, kappa=0) | kappa=0.01 (current V5) |
|---|---|---|---|
| Jurkat | 1.6142 | 1.6122 | 1.6474 |
| RPE1 | 1.3707 | 1.3827 | 1.3852 |

**The noise floor alone (Condition A) is already 1.37-1.61, most of the way
to our measured real-submission MSE raw of 1.959** -- moving from zero
signal to the current kappa=0.01 downstream delta only adds +0.02 to +0.03.
The self-target knockdown's per-cell jitter (A -> A2) is negligible too. This
means: **fixing sign accuracy (findings 1-2) will do very little for MSE
raw** -- it primarily helps NMAE/PDS/FID/REACH (which are sign-sensitive),
not MSE. The dominant MSE cost is the renderer's own resampling noise,
independent of whether the injected signal is right or wrong.

Leading suspect (not yet directly tested here, flagged previously in
[[vcc2026-submission-design]] point 5 as an open question): predictions
resample real control cells with replacement via Poisson on top of an
already-real bootstrap draw -- effectively double sampling noise relative to
what a real biological replicate would show. Confirming/fixing this is a
distinct, higher-priority-for-MSE investigation from the sign-accuracy work
here.

## Priority ranking for implementation

1. **z-confidence gating in the renderer** (finding 1's bonus result): stop
   continuously shrinking low-|z| orion genes toward zero-then-noise; either
   hard-gate (zero out genes below a |z| threshold instead of soft-shrinking)
   or use a steeper shrink curve. Cheapest lever, no new data ingestion,
   directly explains why the deployed pipeline underperforms its own raw
   signal.
2. **Multi-source consensus gating** (finding 1 main result): for genes with
   >=2 corroborating sources in agreement, use the consensus sign; this
   raises accuracy to 72-76% at a real coverage cost that needs an explicit
   policy (what to predict for the ~50-57% of pairs without 2-source
   agreement -- likely fall back to the single-source or zero-floor
   behavior, not decided here).
3. **Renderer noise-floor investigation** (finding 3): separate from sign
   accuracy, but likely the larger lever for the MSE/Overall gap specifically
   given the 1st place's MSE raw=0.959 vs our floor-alone 1.37-1.61. Needs
   its own harness check (e.g. does removing the double-Poisson-resample, or
   reusing bootstrap draws without re-sampling, bring Condition A's MSE raw
   toward 1.0?) before any renderer change is proposed.

No implementation changes were made in this investigation -- per instruction,
this was harness verification only, no submission slots used.
