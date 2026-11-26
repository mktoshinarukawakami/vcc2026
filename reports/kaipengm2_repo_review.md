# kaipengm2/Virtual-Cell-Challenge-2026 — method review (2026-09-15)

Public repo (MIT), LB #82, **score 0.1545618019** (2026-09-10) vs our current
self-best "sukiyaki" 0.1231. Cloned and read in full (`model.py`, `predict.py`,
`prepare.py`, `compact.py`; `pack.py` skimmed -- just repacks/uploads via
vcc-cli 0.2.0, no modeling content).

## Sources and weights

`predict.py`:
```python
SOURCES = ["K562_GWPS_CPM_full_statistics.npz", "HCT116_full_statistics.npz",
           "HEK293T_full_statistics.npz", "H1_2025_full_statistics.npz"]
WEIGHTS = [2, 1, 1, 2]
```
Plus CD4 (Marson2025 GWCD4i) blended in AFTERWARD at weight 0.5 (see below) --
not a co-equal 5th vote member.

**Key difference: a 4th base source, H1_2025 (VCC2025's own H1 hESC 300-gene
CRISPRi data), weighted EQUAL to K562-GWPS (2 each), double HCT116/HEK293T's
weight (1 each).** We have this dataset already ingested (`vcc2025` in our own
five-dataset table, CLAUDE.md) but have **never used it as a vote source** --
this is the single most actionable gap. It's arguably the most lineage
-relevant source available (same challenge lineage/assay family as the actual
VCC2026 target, unlike Orion/K562 which are different platforms entirely).

CD4 is NOT a discrete vote member -- `add_cd4_family` blends it additively,
weight 0.5, into the already-fused base estimate, diluted by existing
source coverage count. This is structurally different from how we tested CD4
(GSE314342) as a co-equal vote source and parked it (`gse314342-cd4t-source`)
-- worth revisiting with THIS blending mechanism instead of a vote slot.

## Delta/effect construction

`load_xatlas`: Bayesian count-blending toward control, `prior = counts +
100000 * control_probability` -- same magnitude pseudo-count as our own
`pc=1e5` shrinkage. Confirms our PC choice is aligned with what a top team
uses independently.

`aligned_effect`: computes effect in TWO spaces in parallel:
  - `log2fc`: `log2((pmean+1)/(cmean+1))`, same idea as our recipe
  - `bulk_delta`: `log1p(50000*pert) - log1p(50000*ctrl)` -- a second,
    differently-scaled effect measure not present in our pipeline at all

**Common-mode subtraction is a single, explicit step** (`common_subtract`):
for every (target, gene) cell, subtract the mean effect across ALL OTHER
targets on that gene (excluding rows where gene==target), i.e. a per-gene
"how much does this gene move on average across unrelated knockdowns"
baseline gets removed. Applied inside `fuse_source_centered` (base sources,
`common_subtract=1`, full subtraction) AND inside `aligned_cd4`
(`common_subtract=1`, `center_scope="source"`). This is a single unified
formulation of what we do with THREE separate steps (`ctrl_cov_deflate`,
`gram_deflate`, `anti_share`) -- worth comparing whether their one-step
common-mode removal is more complete than our three-step stack.

## Cross-source fusion: weighted AVERAGE, not a sign vote

`fuse_source_centered`: `numerator += weight * effect`, `denominator +=
weight * coverage_mask`, `result = numerator / denominator`. **This is a
coverage-weighted mean across sources, not a discrete sign-vote
(`combine_vote`) like ours.** A source that disagrees in sign still pulls the
average toward it proportional to its weight and coverage -- no "does the
majority agree" gate at all. This is a fundamentally different combination
mechanism from our entire `combine_vote`-based pipeline and is worth a direct
harness A/B (mean-fusion vs sign-vote at matched source weights) independent
of any weight-ratio tuning.

## Promoter-neighbour handling: a ceiling, not an override

`apply_promoter_prior`: for each (target, neighbour) pair within 5000bp
(vs our 1-2kb, 66 pairs -- theirs likely covers far more of the panel),
computes a smooth ramp `remaining = fraction + (1-fraction) * ramp` where
`ramp = clip(log10(distance/500), 0, 1)` (`fraction` floor = 0.15), then
**caps** the desired post-perturbation probability at `control[gene] *
remaining` -- only touches cells where the fused estimate already predicts
MORE expression than the ceiling allows; never force-sets a value below what
the fused estimate already says. This is strictly gentler than our discrete
override (which sets -1.4/-0.7 unconditionally, now gated by real Orion sign
-- see [[promoter-override-adopted]]) and structurally cannot introduce a
false positive the way ours could before the 2026-09-15 gate: it can only
correct an UNDER-repression, never invent one where the fused sources already
agree on a repression.

## Emitter: `dual_moment_counts` -- a real moment-matching IPF, not a heuristic

This is their answer to the exact n_pred/rank-separation problem the
external "mass-concentration" memo fragment was trying to patch (see
[[mass-concentration-emitter]], NOT adopted -- structurally couldn't clear
the NMAE gate). Their mechanism:

1. Two "desired" probability profiles are computed per target -- one from the
   `log2fc`-space effect (amplitude 0.6, clip 3), one from `bulk_delta`-space
   (amplitude 0.3, clip 3) -- both promoter-capped.
2. `dual_moment_counts(template, probability, bulk_probability, depths, seed)`
   runs an iterative proportional-fitting loop: alternately (a) rescale each
   cell's profile so the CROSS-CELL MEAN matches `probability` exactly
   (matches our z-ramp/analytic-match goal), and (b) compute a depth-weighted
   first/second moment and apply a multiplicative "tilt" so the
   DEPTH-COVARIANCE (how strongly a gene's expression scales with a cell's
   total depth) matches `bulk_probability` -- a SECOND, independent real
   moment, not a heuristic. This is exactly the missing ingredient our
   uniform-multiplicative delta scaling lacks: it reshapes the PER-CELL
   distribution (not just the mean) using an actual measured statistic, so a
   low-CPM gene's zero-cells can still gain nonzero mass without an arbitrary
   "put X% of cells in a hot bucket" knob.
3. `repair_bulk_totals`: an exact combinatorial fix-up (not stochastic
   rounding alone) guaranteeing both row depths (cell totals) AND column
   totals (gene bulk sums) match EXACTLY after integer rounding -- more
   rigorous than our bootstrap+renorm+analytic-match-correction stack.

**This is very likely the largest single contributor to their FID/n_pred
advantage over us**, and directly explains why our own heuristic
mass-concentration patch couldn't clear the NMAE gate: it had no real second
moment to target, only an arbitrary frac/push knob.

## Summary diff table

| Aspect | Ours ("sukiyaki", 0.1231) | kaipengm2 (0.1545618019) |
|---|---|---|
| Sources | K562-GWPS + Orion HCT116 + Orion HEK293T (3) | + **H1_2025** (4th, weight=K562) + CD4 (additive, not a vote slot) |
| Weights | K562:HCT:HEK = 3:1:1 | K562:HCT:HEK:H1 = 2:1:1:2, CD4 weight 0.5 additive |
| Per-source blend | pc=1e5 shrinkage + donor-SVD-4 denoise | pc=1e5-equivalent Bayesian blend (no SVD denoise step visible) |
| Fusion across sources | discrete sign vote (`combine_vote`) | coverage-weighted AVERAGE (no vote gate) |
| Common-mode removal | 3 separate steps (ctrl_cov_deflate, gram_deflate, anti_share) | 1 step: subtract per-gene mean effect across other targets |
| Promoter neighbour | discrete override -1.4/-0.7, now real-sign-gated (47/66 kept) | smooth ceiling, log-ramp 500-5000bp, caps only, never force-sets |
| Emitter | per-cell uniform multiplicative delta scaling + z-ramp + analytic-match (heuristic mass-concentration patch tested, rejected) | `dual_moment_counts`: real dual-moment IPF (CPM mean + depth-covariance) + exact integer bulk-total repair |
| Score | 0.1231 | 0.1545618019 |

## Candidate next actions (not yet tried, roughly by expected impact)

1. **Add H1_2025 (VCC2025 H1 hESC) as a 4th vote source**, weight comparable
   to K562. We already have this data ingested. Cheapest structural change
   to test given existing infra, and the most lineage-relevant source we're
   currently NOT using at all.
2. **Try `dual_moment_counts`-style emitter** (real moment-matching, not a
   heuristic frac/push knob) -- highest expected impact given it likely
   explains most of the score gap, but the most implementation work (needs a
   real "bulk"/depth-covariance moment per gene from our own source data,
   which we may not currently compute).
3. **A/B weighted-average fusion vs sign-vote** at matched source weights --
   orthogonal to weight-ratio tuning, cheap to test with the existing
   `vote_weight_sweep.py` infra (swap `combine_vote` for a coverage-weighted
   mean).
4. **Promoter ceiling instead of override** -- refine the existing gated
   override into a smooth, wider-window cap; incremental over the
   2026-09-15 gate.

Per user instruction 2026-09-15: from now on, one structural change per
submission ([[single-variable-submissions-required]]) -- these four are
each separate harness-then-submit cycles, not a bundle.

## 2026-09-15 follow-up: H1_2025 coverage reality check (BEFORE the harness sweep)

Ingested all 3 VCC2025 partitions (train+validation+test, previously only
train was ingested) -- see `docs/dataset_notes/vcc2025.md` addendum and
`scripts/merge_vcc2025_partitions.py`. Result: **300 total H1 targets
(0 cross-partition collisions), but only 25/300 (8.3%) overlap the official
VCC2026 panel.** Two consequences that change the priority-1 rationale:

1. **Zero overlap with the 29 K562-GWPS-uncovered targets** -- the
   hypothesis that adding H1 as a 4th source would alleviate the 29-target
   vote-degeneration problem ([[k562-gwps-vote-underweighted]]) does NOT
   hold; H1 cannot rescue those specific 29 rows at all.
2. H1 only ever participates in the vote for 25/300 official targets total
   -- a much smaller lever than the "weight = K562's weight" framing implied.
   Its expected overall score impact is bounded by its coverage, likely on
   the same order as the CD4-source experiment we already parked (which had
   similarly sparse, insufficient-lift coverage).

H1 solo sign-accuracy (harness proxy, LOW POWER -- only 7/184 Jurkat and
11/185 RPE1 targets are H1-covered): Jurkat 0.576 (n=6304), RPE1 0.652
(n=11925). Comparable to K562-GWPS solo (0.6515/0.6410) on RPE1, worse on
Jurkat, but the target count is too small to trust either number much.

**Recommendation given this**: the H1 source is real and now available
(durable pipeline improvement regardless of what happens next), but its
expected score impact is far smaller than kaipengm2's weight-parity with
K562 implied, because coverage of the official panel is only 8.3% for us.
It's plausible kaipengm2's own real effective coverage is similarly modest
and H1's contribution to their score is smaller than its weight suggests --
or their result benefits far more from the dual-moment emitter and/or
weighted-average fusion (items 2-3 in the original diff) than from H1
specifically. Worth a cheap harness weight sweep still (low-risk, data
already prepared) but expectations should be small, not "closes several %
of the gap" as originally framed.
