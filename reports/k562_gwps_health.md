# K562-GWPS health investigation (2026-09-11)

Triggered by the asymmetric-ridge pre-check finding same-target cosine
(K562-GWPS vs Orion HCT116) ≈ 0.0036 on a 300-target sample. User: verify
whether K562-GWPS is broken, and whether it's hurting the vote.

## ③ Reconstruction health

**Same-target cosine — dataset-wide, not a fluke.** All 9,213 shared
K562-GWPS/Orion-HCT116 targets: mean 0.0036, median 0.0037, p10 −0.0045,
p90 0.0116. **0.000 fraction exceed 0.1.** Essentially zero everywhere.

**Flat across n_cells — rules out the low-cell-count/discretization hypothesis.**
mean|cos| by n_cells bin: 50–150 cells → 0.0063; 150–300 → 0.0060; 300+ → 0.0059.
If sampling noise from thin per-target pools were the cause, higher-n_cells
targets should correlate better with Orion. They don't — flat.

**Internal self-consistency: NOT broken.** Known protein-complex members'
K562-GWPS-alone profiles, pairwise cosine vs a random-pair baseline (n=200):

| complex | median cosine | random-pair median |
|---|---|---|
| **ribosome_L** (16 genes) | **0.495** | 0.067 |
| **ribosome_S** (16 genes) | **0.491** | 0.030 |
| proteasome (14 genes) | 0.106 | 0.054 |
| mito complex I (8 genes) | 0.065 | 0.055 |

Ribosomal-subunit KDs correlate strongly with each other (~7× random) — the
gene axis and target axis inside K562-GWPS are correctly aligned; a scrambled
reconstruction could not produce this. On-target self-KD (n=21 complex-member
targets): median −0.896, 100% negative — clean.

**Verdict: K562-GWPS is not scrambled/broken.** It has real, coherent signal
for well-characterized complexes; weaker/noisier for others (typical of a
lower-depth bulk reconstruction). The near-zero cross-dataset cosine with
Orion is a real phenomenon, not a data-quality bug per se — see ① below for
what it means in practice.

## ① Solo sign-accuracy vs real Jurkat/RPE1 DE (render-free)

Against reference-significant genes, each source's OWN raw delta sign,
restricted to genes it actually speaks on (nonzero — abstention excluded):

| source | Jurkat | RPE1 |
|---|---|---|
| K562-GWPS alone | 0.6515 (n=102,390) | 0.6410 (n=101,130) |
| **Orion, 2-line merged vote** | **0.6825** (n=57,440) | **0.6379** (n=58,328) |
| Orion HCT116 alone | 0.5997 | 0.5868 |
| Orion HEK293T alone | 0.6078 | 0.5644 |
| **3-source vote (current production)** | **0.6052** | **0.5951** |

**The current 3-source equal-weight vote underperforms EITHER pure source
alone, on both lines.** K562-GWPS alone beats each *individual* Orion line
(0.60–0.61) but not the Orion-merged vote (0.68 Jurkat / 0.64 RPE1, which is
the best single number on Jurkat). Root cause: Orion HCT116 and HEK293T are
the same platform/protocol — highly correlated, effectively one source that
counts as two votes, so the current recipe gives Orion 2/3 weight and
K562-GWPS 1/3, opposite of what the accuracy numbers support.

## Disagreement-derived weight (render-free) — `scripts/k562_orion_disagreement.py`

Where K562-GWPS and the Orion-merged vote both speak and DISAGREE on sign,
which one matches real DE:

| line | K562 right | Orion right | implied K562:Orion |
|---|---|---|---|
| Jurkat | 45.1% (n=9346/20736) | 54.9% (n=11390) | 0.45 : 0.55 |
| RPE1 | 44.4% (n=8813/19842) | 55.6% (n=11029) | 0.44 : 0.56 |

**Extremely consistent across both lines.** The data says close to an equal,
slightly Orion-favoring weight for a properly MERGED 2-way vote — not a
K562-upweighted 3-way vote.

Coverage: K562-only-speaks is much larger than Orion-only-speaks (Jurkat
54,070 vs 7,087; RPE1 55,037 vs 10,453) — K562-GWPS drives most of the vote's
*coverage*, Orion mostly resolves *disagreements*.

## Harness verification — running

`scripts/vote_weight_sweep.py`, 4 configs × 3 seeds × 2 lines (zramp_fast,
anti_share unchanged at 0 to isolate the vote-weight variable):

- `v1_equal` — current production (3-source equal weight)
- `v2_orionmerge_1to1` — **primary candidate**: Orion HCT116+HEK293T merged
  into one vote first, then 1:1 against K562-GWPS
- `v3_k562w2` — K562 weight=2, Orion each=1 (K562 majority) — the
  disagreement data argues against this being optimal, kept for completeness
- `v4_k562primary` — K562-GWPS if it covers a target, else Orion-merged
  fallback (K562 covers 271/300 official panel; Orion covers 300/300)

Decision rule (user): local NMAE improving may justify adoption; local
PDS-only improving does not (asymmetric local/prod transfer — matches
6-source, bound_anchor, qmatch, clip-pre, CD4T, all today's other lines);
local PDS dropping = caution. If sign-accuracy rises, NMAE is expected to rise
with it (this is the scenario the rule predicts DOES transfer).

## Results (complete, 3 seeds × 2 lines × 6 configs)

Δ vs `v1_equal` (current production):

| config | Jurkat avg / pds / nmae / sign-acc | RPE1 avg / pds / nmae / sign-acc |
|---|---|---|
| v2_orionmerge_1to1 | −0.001 / +0.014 / −0.0001 / +0.046 | −0.0003 / +0.028 / +0.003 / +0.017 |
| **v3_k562w2 (2:1:1) — ADOPTED 2026-09-14** | **+0.008 / +0.027 / +0.014 / +0.038** | **+0.003 / +0.028 / +0.004 / +0.013** |
| v5_k562w3 (3:1:1) | +0.008 / +0.010 / **+0.020** / +0.053 | +0.004 / +0.031 / **+0.007** / +0.013 |
| v6_k562w4 (4:1:1) | +0.006 / +0.012 / +0.019 / +0.061 | +0.001 / +0.030 / +0.007 / +0.016 |
| v4_k562primary (K562-only limit) | +0.027 / **−0.012** / +0.028 / +0.086 | **−0.004** / **−0.010** / +0.010 / +0.015 |

**Across the whole continuum (v3→v5→v6), PDS never drops below baseline on
either line** — only v4's hard per-target switch (K562-primary, Orion
fallback for the 271/29 split) crosses into PDS-negative territory, exactly
as the "regime-mixing" theory predicted. NMAE keeps improving smoothly from
v3 through v5/v6 (Jurkat +0.014→+0.020→+0.019; RPE1 +0.004→+0.007→+0.007),
suggesting v5/v6 may be an even better adopt candidate than v3 by the same
decision rule — bigger NMAE gain, PDS still positive everywhere. Not
switched mid-build (v3's ~85-min production build was already >80% done);
v5 (3:1:1) is the leading candidate for the next submission slot pending
v3's real-LB confirmation of the NMAE/PDS transfer.

Full data: `reports/vote_weight_sweep.csv`.

## 2026-09-15 extension: consolidate-Orion + weight (external memo item 1)

Memo (via user): "collapsing the redundant triplet to one member" (their
7-reference-study case) beats an unweighted average, and matches our finding
that Orion HCT116+HEK293T (same platform, effectively one source voting
twice) underperform when kept as 2 separate equal votes. v2 (Orion merged
1:1 vs K562, unweighted) alone left NMAE flat -- consolidation and
reweighting were hypothesized to be independent, compounding effects. Tested
by ALSO weighting the merged-Orion vote against K562 at 2:1 (v7) and 3:1
(v8), same downstream pipeline as v3/v5/v6 (self-gene zero, ctrl_cov_deflate,
z-ramp, |lfc|-bound clip, promoter override).

Δ vs `v1_equal` (current pre-reweight production), 3 seeds x 2 lines:

| config | Jurkat avg/pds/nmae/sign-acc | RPE1 avg/pds/nmae/sign-acc |
|---|---|---|
| v3_k562w2 (2:1:1, unmerged) | +0.008 / +0.027 / +0.014 / +0.038 | +0.003 / +0.028 / +0.004 / +0.013 |
| v5_k562w3 (3:1:1, unmerged) | +0.008 / +0.010 / +0.020 / +0.053 | +0.004 / +0.031 / +0.007 / +0.013 |
| v6_k562w4 (4:1:1, unmerged) | +0.006 / +0.012 / +0.019 / +0.061 | +0.001 / +0.030 / +0.007 / +0.016 |
| v7_orionmerge_w2 (merged Orion : K562 = 1:2) | +0.002 / +0.008 / +0.013 / +0.069 | +0.001 / +0.034 / +0.007 / +0.023 |
| **v8_orionmerge_w3 (merged Orion : K562 = 1:3)** | **+0.004 / +0.007 / +0.020 / +0.078** | **−0.003 / +0.030 / +0.008 / +0.020** |

Effective K562 weight fraction: v6 and v7 both put 66.7% of vote mass on
K562 (33.3% on Orion) -- a matched comparison of "merge first" (v7) vs
"don't merge" (v6) at the SAME K562 fraction. Result is mixed, not a clean
win for merging: v7 has better sign-acc (+0.069 vs +0.061 Jurkat, +0.023 vs
+0.016 RPE1) and better PDS on RPE1 (+0.034 vs +0.030), but WORSE NMAE gain
on Jurkat (+0.013 vs +0.019) -- merging does not universally dominate
unmerged weighting.

**v8 is the best-or-tied NMAE performer on both lines** among all
non-v4 candidates (+0.020 Jurkat, tied with v5; +0.008 RPE1, best of all),
with PDS still clearly positive on both lines (no PDS-drop concern -- v4
remains the only config where PDS goes negative). Caveats: v8's FID cost is
the largest of the group (-0.028 Jurkat, -0.030 RPE1, vs v3/v5/v6's -0.007
to -0.019), and RPE1 avg_score composite actually goes slightly NEGATIVE
(-0.0032) for v8 because of it -- every other candidate (v3/v5/v6/v7) stays
avg-positive on both lines. Per the decision rule (NMAE-up + PDS-not-down
is the gate, not avg_score), v8 still clears it, but the FID/avg tradeoff is
worth flagging before choosing it over v5/v6.

v4_k562primary (K562-primary + Orion-fallback-for-uncovered, i.e. "remove
Orion entirely except the ~29 targets it alone covers") remains the
outlier: biggest sign-acc/NMAE gain (+0.086/+0.028 Jurkat) but PDS DROPS on
BOTH lines (-0.012/-0.010) -- reject per the decision rule regardless of the
NMAE gain. Full data: `reports/vote_weight_sweep.csv`.

## 2026-09-15: the 29 K562-uncovered targets under v5 (K562 weight=3)

User concern (relayed via a third memo fragment: "detection calibration
extending unsupported targets"): K562-GWPS covers 271/300 official targets;
for the other 29, `combine_vote` with weights {K562:3, HCT:1, HEK:1}
degenerates to Orion-only (HCT116+HEK293T, unweighted by K562's absence) --
do these 29 get a systematically worse/different treatment?

Checked three ways:

1. **Harness sign-accuracy split (render-free proxy)**: only 4/184 (Jurkat)
   and 2/185 (RPE1) harness targets are K562-uncovered -- essential-gene
   panels are almost universally K562-covered, unlike the official 300,
   which includes more genes outside GWPS's screen design. **No statistical
   power** (0 reference-significant DE rows landed on the uncovered targets
   in either line) -- this proxy can't answer the question.

2. **Structural check on the actual production v5 D-matrix** (context A,
   `v11_D_final_A_ratio_r3-1-1_..._prom.npy`): the 29 uncovered targets have
   **24% higher mean |delta| L1 norm** (2033.6 vs 1644.6 for the 271
   covered) and their predicted profiles are **~2x more mutually similar**
   to each other (within-group pairwise cosine mean 0.195, median 0.223)
   than a matched random sample of covered targets (mean 0.090, median
   0.096). This is a real, structural difference: the 29 fall-back targets
   are both louder and less distinguishable from EACH OTHER than the rest
   of the panel -- a plausible PDS-discrimination risk specific to this
   subset (PDS rewards being distinguishable from other perturbations in
   the same context).

3. **Raw Orion HCT116/HEK293T inter-line sign agreement** (pre-vote,
   pc=1e5): uncovered 0.568 vs all-covered 0.570 -- **essentially
   identical**. The Orion source data itself is NOT noisier for these 29
   genes; the elevated magnitude/similarity is a downstream artifact of the
   vote+z-ramp+clip pipeline treating the K562-absent fallback case
   differently, not upstream data quality.

**Verdict: the 29 targets look like a real (if modest) drag candidate** --
not because Orion is unreliable for them, but because the current
weight-3-favoring-K562 vote pipeline produces louder, more mutually similar
predictions for exactly the rows where K562 can't participate. Worth a
dedicated fix (e.g. detect K562-absence and fall back to an UNWEIGHTED
Orion-only vote for just those 29, instead of letting the K562=3 weighting
degenerate silently) as its own single-variable harness test, per
[[single-variable-submissions-required]]. Not yet built/tested.
