# Bare transfer backbone: step ladder + decomposition/conservation mechanism test

2026-08-28. Script: `scripts/renderer_transfer_backbone.py`. Harness: local
Jurkat/RPE-1 proxy panels (`data/interim/eval_bundle_v2/{Jurkat,RPE1}/`,
184/185 targets each -- **not the official 300-target panel**, see
`reports/backbone_300panel_coverage.md`). 3 seeds (11,22,33) per config except
where noted. `pds_cosine`/`avg_score`/`de_wilcoxon_lfc_nmae` are all
`from_replicate` (real-bundle-relative) values.

## Coverage (harness panel; official-300-panel numbers are separate, see below)

| source | Jurkat (184 targets) | RPE-1 (185 targets) |
|---|---|---|
| orion HCT116 | 162 | 156 |
| orion HEK293T | 162 | 156 |
| replogle K562 | 135 | 131 |
| ANY of 3 | 165 | 163 |
| fallback to panel mean (no source at all) | 19 | 22 |

**On the official 300-target VCC2026 panel the picture is completely
different: HCT116/HEK293T cover 300/300, replogle K562 covers 0/300** (our
replogle ingestion is essential-screen-only, 2,058 genes, and the official
panel appears to be non-essential/perturbable genes by design -- see
`reports/backbone_300panel_coverage.md` for the full explanation). This
contradicts the memo's claimed ~267/300 (or 299/300 with 1 fallback); it does
not block the harness experiments below (which don't use the official panel),
but it does mean **the memo's 3-source design cannot currently be built for a
real submission** without first ingesting replogle K562 genome-wide data.

## conserved_score definition selection (1 seed, both lines, at tw=0/alpha=1.3/shrink=1.0)

| definition | Jurkat pds | Jurkat avg | Jurkat nmae | RPE1 pds | RPE1 avg | RPE1 nmae |
|---|---|---|---|---|---|---|
| `agree_speak` = n_agree/n_speak | 0.4136 | 0.0476 | -0.6703 | 0.4286 | -0.0019 | -0.6936 |
| `abs_sum_n` = \|Σsign\|/3 (fixed denom) | **0.4902** | **0.0695** | **-0.4851** | **0.4318** | **0.0077** | **-0.5015** |

`abs_sum_n` wins on avg_score, pds, and nmae, on both lines, from a single
seed -- consistent direction, adopted for everything below. (`abs_sum_n`
penalizes agreement between only 2/3 speaking sources relative to 3/3
agreement, unlike `agree_speak` which treats both as 1.0; this extra
discount on thinner evidence is apparently the better prior.)

## Step ladder (3 seeds, mean +/- std)

Step 1 ("現行"/baseline) is **not re-run here** -- it is the actual production
design (single pooled-orion source, z-branch alpha-compression |z|>=2,
kappa=0.01, Gram-whitened), cited from `reports/renderer_gram_whiten.md`
(same harness, a prior session's 3-seed run): Jurkat avg=0.0460/pds=0.1225/
nmae=-0.2448; RPE-1 avg=-0.0030/pds=0.1362/nmae=-0.2313.

Steps 2-5 use the bare backbone (no z-branch, no whitening, no |r| tiering),
`conserved_score=abs_sum_n`, isolating one change per step:

| step | config | Jurkat pds | Jurkat nmae | Jurkat avg | RPE1 pds | RPE1 nmae | RPE1 avg |
|---|---|---|---|---|---|---|---|
| 1 current (cited) | orion-1-source, z-branch, whiten, kappa=0.01 | 0.1225 | -0.2448 | 0.0460 | 0.1362 | -0.2313 | -0.0030 |
| 2 3-source only | tw=1(no decomp), a=0(off), shrink=0.01 | 0.078 ± 0.028 | -0.211 ± 0.005 | -0.038 ± 0.010 | 0.007 ± 0.007 | -0.249 ± 0.011 | -0.121 ± 0.005 |
| 3 + template removed | tw=0, a=0(off), shrink=0.01 | 0.064 ± 0.025 | -0.204 ± 0.005 | -0.038 ± 0.007 | 0.014 ± 0.008 | -0.246 ± 0.011 | -0.118 ± 0.005 |
| 4 + conserved_alpha 1.30 | tw=0, a=1.3, shrink=0.01 | 0.066 ± 0.029 | -0.203 ± 0.005 | -0.035 ± 0.009 | 0.008 ± 0.007 | -0.247 ± 0.011 | -0.119 ± 0.005 |
| 5 + shrinkage 1.0 | tw=0, a=1.3, shrink=1.0 | **0.504 ± 0.013** | -0.476 ± 0.010 | **0.074 ± 0.005** | **0.450 ± 0.020** | -0.484 ± 0.016 | **0.015 ± 0.007** |

**Reading this honestly:**

- Steps 2->3->4 (all at shrinkage=0.01, matching current production's kappa)
  are statistically indistinguishable from each other -- differences are
  smaller than the seed-to-seed std. At this magnitude the decomposition and
  conservation-weighting reshape a near-zero signal into another near-zero
  signal; you cannot see their effect here. They also sit **below** the cited
  current baseline on pds/avg_score on both lines at this magnitude -- 3-source
  pooling alone, undamped decomposition, none of it beats the current
  whitened design while shrinkage stays tiny.
- Step 5 (shrinkage 1.0) is where everything moves: pds_cosine roughly
  **quadruples to 5x** on both lines (Jurkat 0.066->0.504, RPE-1 0.008->0.450),
  avg_score turns solidly positive on Jurkat and flips from a large negative
  to a small positive on RPE-1, direction fidelity goes from near-zero/negative
  to +0.44/+0.24.
- **NMAE does NOT stay flat.** It roughly doubles in magnitude going from
  step 4 to step 5 (Jurkat -0.203->-0.476, RPE-1 -0.247->-0.484), and step 5's
  NMAE is also about 2x worse than the cited current-production baseline
  (-0.245/-0.231). This is a real cost, not a wash -- see the mechanism test
  below for whether it's *smaller* than it would be without decomposition.

## Mechanism test: is decomposition+conservation *why* shrinkage=1.0 survives?

The step ladder alone can't answer this -- steps 2-4 only differ at
shrinkage=0.01 where the effect is invisible, so an untested cell is
"3-source, no decomposition, no conservation weighting, but full shrinkage".
Ran it directly (3 seeds, both lines): `n_sources=3, template_weight=1.0
(=no decomposition), conserved_alpha=0 (off), shrinkage=1.0`.

| condition | Jurkat pds | Jurkat nmae | Jurkat avg | RPE1 pds | RPE1 nmae | RPE1 avg |
|---|---|---|---|---|---|---|
| raw 3-source @ shrink=1.0 (no decomp, no conservation) | 0.395 ± 0.009 | **-1.083 ± 0.016** | -0.025 ± 0.004 | 0.382 ± 0.012 | **-0.832 ± 0.018** | -0.029 ± 0.005 |
| step 5 (+ decomposition + conserved_alpha=1.3) | **0.504 ± 0.013** | -0.476 ± 0.010 | **0.074 ± 0.005** | **0.450 ± 0.020** | -0.484 ± 0.016 | **0.015 ± 0.007** |

**This confirms the user's hypothesis, cleanly, on both lines, 3 seeds each:**
at the same full shrinkage, decomposition+conservation weighting roughly
**halves** the NMAE blowup (Jurkat -1.08->-0.48, RPE-1 -0.83->-0.48) while
simultaneously *raising* pds_cosine (Jurkat +0.11, RPE-1 +0.07) and flipping
avg_score from negative to positive on both lines. Common-component removal
+ agreement-based reweighting is doing real, reproducible protective work,
not just adding noise that happens to cancel. The nuance: it doesn't make
NMAE *free* at shrinkage=1.0 (still ~2x the current-production baseline's
NMAE) -- it makes the tradeoff net-positive instead of net-negative.

## Caveat on the 0.542 -> 0.82 target

All pds_cosine values above are on the **local harness's** proxy panel, which
is a different target population from the official 300-gene submission panel
(and, per the coverage finding, K562 currently can't even contribute to that
panel). Local harness pds_cosine is running noticeably higher here (0.45-0.50)
than the real leaderboard's 0.542, but the two are not on a verified common
scale -- treat this as strong mechanistic validation, not a scale-matched
prediction of the real-leaderboard number. A real submission attempt is the
only way to know if this backbone reaches anywhere near 0.82.
