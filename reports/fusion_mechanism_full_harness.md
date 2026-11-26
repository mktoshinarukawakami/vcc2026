# Fusion mechanism (coverage-weighted average): full-harness result (2026-09-21)

Per your instruction ("adopt only after full-harness confirmation on
Jurkat/RPE1"), pulled from `budget_fusion_joint_sweep.csv`'s `vote_b1`
(sign-vote, current production) vs `wmean_b1` (coverage-weighted average,
same weights) rows -- 3 seeds, current production budget, both lines. No
new compute needed; this data already existed from the earlier joint
sweep.

## wmean - vote (mean over 3 seeds)

| line | avg_score | pds_cosine | nmae | fid_raw | reach_raw | jac_raw |
|---|---|---|---|---|---|---|
| Jurkat | -0.0031 | **+0.0134** | **-0.0112** | -0.0043 | -0.0062 | -0.0022 |
| RPE1 | -0.0038 | **-0.0230** | -0.0037 | -0.0013 | +0.0078 | -0.0016 |

## Verdict: does NOT confirm the render-free result. REJECT.

The render-free sign-accuracy check (`reports/fusion_mechanism_check.md`)
showed a clean 3/3-line win. The full harness shows the opposite pattern:

- **NMAE gets worse on BOTH lines** (more negative) -- fails the standing
  decision rule outright regardless of anything else.
- **PDS splits**: up on Jurkat (+0.013), down on RPE1 (-0.023) -- not the
  "PDS not down on both lines" bar either.
- avg_score is down on both lines.

Render-free sign accuracy (comparing `D_final`'s sign directly against real
DE, no rendering) evidently does not capture what the full render +
Wilcoxon-recompute pipeline actually measures for this particular change --
plausibly because coverage-weighted averaging's amplitude-shrinking effect
(reports/fusion_mechanism_check.md's own |delta| distribution: lower
median, but a FATTER tail) interacts with the emitter/z-ramp machinery in a
way a static sign comparison can't see. This is a useful calibration point
for the render-free method itself: it is NOT a reliable substitute for the
full harness on every delta-construction change, even though it agreed with
the full harness on SVD deflection (3/3 lines, same direction) earlier this
session -- treat render-free results as a cheap FIRST filter, not a
replacement for the full-harness confirmation, going forward.

**Not adopted.** Sign-vote (`combine_vote`, current production) remains the
production fusion mechanism.
