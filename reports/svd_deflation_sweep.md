# Source-library SVD deflation — harness sweep (2026-09-16)

Tests `renderer_pds_topline.SVD_V8`/`SVD_COEF` (inserted right after
`anti_share`, same pipeline position as the rejected anti_share/gram_deflate
attempts) on top of the current production recipe (v5 K562:HCT:HEK=3:1:1,
z-ramp, gated promoter override, dual-moment IPF emission = current
self-best "nikujaga"). V8 built from the FULL source libraries (HCT116
17,373 / HEK293T 17,391 / K562-GWPS 9,853 targets, pc=1e5), not the 300
-target submission panel -- see `reports/svd_source_deflation.md` for the
leave-one-source-out validation (V8 explains 43-49% of a held-out Orion
line's own variance, 1100-1575x above a random rank-8 basis; only 0.39% /
8.75x for K562-GWPS, since Orion/K562 are different platforms).

9 configs (coef in {0.25,0.5,0.75} x rank in {4,8,16}) + baseline "off",
1 seed x 2 lines.

## "No rescaling needed" check (user's explicit ask)

`lfc_median_final` and `n_real_mean` stay close to baseline at moderate
settings (coef<=0.5, rank<=8: Jurkat n_real_mean drifts <=1.4 cells out of
68.0; RPE1 <=1.3 out of 62.2) -- matches the top team's reported "emission
barely changes" behavior reasonably well. **This breaks down at the most
aggressive setting (coef=0.75, rank=16): n_real_mean drops ~7-8% on both
lines** (Jurkat 68.0->62.8, RPE1 62.2->57.8) -- at that extreme, our
implementation IS causing some rescaling, unlike what was reported for
their setting.

## Result: consistent, opposite-direction split between the two lines

Δ vs off, full 9-config grid:

| line | metric | best config | worst config | pattern |
|---|---|---|---|---|
| Jurkat | Δnmae | −0.0012 (c0.5_r4) | −0.0165 (c0.75_r16) | **NEGATIVE in all 9/9 configs** |
| RPE1 | Δnmae | +0.0022 (c0.75_r8) | −0.0022 (c0.75_r16) | **POSITIVE in 8/9 configs** (barely) |
| Jurkat | Δpds | +0.0095 (c0.75_r8) | −0.0511 (c0.75_r16) | positive at r4/r8, catastrophic at r16 |
| RPE1 | Δpds | +0.0119 (c0.5_r4) | −0.0448 (c0.75_r16) | positive only at r4, negative at r8/r16 |

**Rank=16 is the worst setting on both lines at every coefficient** --
matches the mechanistic expectation from the rejected gram_deflate/
anti_share attempts: past some rank, even a source-library-derived basis
starts eating real per-target signal (Jurkat c0.75_r16: PDS −0.051, NMAE
−0.0165, both the worst of the whole grid; RPE1 same config: PDS −0.045,
the only RPE1 config where NMAE also goes negative).

**No single config clears "NMAE up AND PDS not down" on BOTH lines.**
Every rank-4/rank-8 config shows the identical split: Jurkat NMAE always
negative (never crosses zero across the whole grid), RPE1 NMAE always
barely positive (+0.0007 to +0.0022, thin margins, comparable in size to
the dual-moment 3-seed RPE1 NMAE gain that was itself judged thin). The
best joint candidates by "least total damage" are c0.5_r4 or c0.75_r8
(Jurkat avg ~0.0000, RPE1 avg ~0.0000 to +0.0042), but neither clears the
gate -- Jurkat's NMAE cost is real and consistent, not noise.

## Interpretation

The leave-one-source-out validation confirmed V8 is a real, non-random
signal (not an artifact of curve-fitting the basis to whichever sources
built it) -- but it is heavily Orion-platform-dominated (43-49% held-out
variance) and barely present in K562-GWPS (0.39%). It's plausible this
extracted direction partly captures Orion-specific technical structure that
happens to slightly help RPE1 (more Orion-correlated biologically?) while
costing Jurkat (where removing it also removes some real Jurkat-relevant
signal) -- speculative, but the empirical asymmetry itself is solid (100%
consistent in direction within each line across all 9 configs).

## Verdict: NOT adopted

Does not clear the standing decision rule on both lines at any tested
config. Rank=16 replicates the old gram_deflate failure mode outright.
Rank=4/8 are gentle but net-negative on Jurkat specifically, with only a
thin RPE1 gain that doesn't offset it. Not recommended for production.

## 3rd-line confirmation via H1 harness (2026-09-18)

Jurkat/RPE1 alone left a 1-1 split unresolvable — RPE1's own NMAE/sign-acc
gain was thin enough that it wasn't clear whether Jurkat was a genuine
casualty of the deflation or an outlier line. Ran the same `c0.5_r8` config
(top team's reported setting) vs `off` on the new H1 harness line
(`scripts/build_h1_harness_bundle.py`, real vcc2025 train+validation+test
pooled, 300 targets) as the tiebreaker, 1 seed (111101):

| metric | Jurkat Δ | RPE1 Δ | H1 Δ |
|---|---|---|---|
| avg_score | −0.0054 | −0.0004 | +0.0011 |
| pds_cosine | −0.0008 | −0.0050 | +0.0074 |
| **nmae** | **−0.0029** | **+0.0016** | **−0.0011** |
| **sign_acc_modelsig** | **−0.0038** | **+0.0015** | **−0.0037** |
| fid_raw | −0.0033 | −0.0046 | −0.0008 |
| reach_raw | −0.0179 | +0.0082 | +0.0005 |

**2/3 lines reject on both decision-relevant metrics**: H1's nmae and
sign_acc_modelsig both move the same direction as Jurkat (worse), not RPE1.
H1's avg_score/pds_cosine move the same direction as RPE1's improvement, but
per the standing decision rule ("local PDS-only improving does NOT justify
adoption" — memory `asym-ridge-k562-donor-rejected` / user 2026-09-11) that
PDS/avg movement carries no weight on its own.

**Conclusion: SVD source deflation rejection is now confirmed on 3 lines,
not 2. Jurkat is not an outlier — H1 replicates Jurkat's rejection signal on
nmae and sign-acc, the metrics the decision rule actually gates on.** Final,
no further re-litigation planned unless a 4th independent line surfaces new
evidence.
