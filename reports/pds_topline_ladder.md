# PDS-topline backbone: 7-element ladder

## Findings (3-seed means; scripts/renderer_pds_topline.py + run_pds_topline_ladder.py)

Ladder step -> plan element. Steps 1b/step2 are an accidental duplicate config in
the orchestrator (both 6-source blend); the plan's intended "step 1b" (3-src +
analytic render) is `step1_an`.

| step | element | Jurkat PDS | RPE1 PDS | J NMAE raw | R NMAE raw | J avg | R avg |
|---|---|---|---|---|---|---|---|
| 1  | 3-src blend, no analytic | 0.613 | 0.497 | -0.399 | -0.411 | 0.115 | 0.033 |
| 1_an | + analytic render (elem 7) | 0.647 | 0.595 | -0.370 | -0.386 | 0.125 | 0.059 |
| 2  | + 6 sources (elem 1) | **0.830** | **0.813** | -0.062 | -0.169 | 0.201 | 0.114 |
| 3  | + weighted sign vote, learned w (elem 2) | 0.803 | 0.826 | **+0.172** | **+0.062** | **0.338** | **0.212** |
| 4  | + donor SVD-4 (elem 3) | **0.919** | **0.923** | +0.204 | +0.019 | 0.310 | 0.187 |
| 5  | + control-cov k=20 (elem 4) | **0.926** | **0.992** | +0.149 | -0.009 | 0.284 | 0.179 |
| 6  | + Gram deflate d=10 (elem 5) | 0.883 | 0.948 | +0.102 | -0.052 | 0.248 | 0.150 |
| 7  | + p99 norm-restore (elem 6) | 0.881 | 0.949 | +0.097 | -0.059 | 0.259 | 0.155 |

**What works**

- **Analytic bulk-match render (elem 7 "output")**: +0.03 / +0.10 PDS, MSE raw
  down ~15%. Kept for the whole ladder.
- **6 sources (elem 1)** is the single biggest lever: +0.18 / +0.22 PDS over the
  3-source blend, and NMAE raw goes -0.37 -> -0.06 / -0.17, MSE raw ~thirds.
  Adds nadig HepG2 + the other harness line (replogle RPE1 for the Jurkat eval /
  nadig Jurkat for the RPE1 eval).
- **Weighted sign vote (elem 2)** with **CV-learned weights** beats equal-weight
  voting by +0.14 PDS and flips NMAE raw from -0.48 to +0.17 -- the
  leave-one-line-out PDS-proxy weight learning (scripts/pds_topline_weights.py)
  transfers to the real harness metric. Learned weights drive orion
  HCT116/HEK293T -> ~0 and favour nadig HepG2 / the other harness line /
  K562-GWPS. Vote vs a good blend is ~PDS-neutral but roughly doubles avg_score.
- **Donor-side SVD-4 (elem 3)** is the second lever: both lines -> ~0.92 PDS
  (+0.12 / +0.10 over the vote), MSE raw also improves.
- **Control-covariance removal (elem 4)**: +0.07 PDS on RPE1 (p53-WT, strong
  shared programs), ~neutral on Jurkat; k=20 by cross-line average. Mild net
  positive; small NMAE cost on Jurkat.

**What does NOT reproduce**

- **Gram deflate (elem 5)**: monotonically *loses* PDS on both lines
  (d=10/15/20: Jurkat 0.926 -> 0.883 / 0.842 / 0.821; RPE1 0.992 -> 0.948 /
  0.919 / 0.883). After donor-SVD + control-cov the top eigen-directions of the
  300-row delta Gram ARE the genuine large-effect perturbation signal (RPL/RPS
  etc.), so projecting them out erases discriminability. Tested as top-k
  eigenvector projection-out (`D - Uk Uk^T D`), matching the memo's "deflate the
  first 10-20 directions"; a softer inverse-sqrt whitening was not tried.
- **Row-norm restore (elem 6)**: confirmed **PDS-invariant** (step 6 -> 7 flat
  within seed noise, both lines) -- but the memo's premise "step 6 breaks MSE,
  step 7 restores it" does not hold here: deflate never broke MSE (it stayed
  ~flat/low), so p99 restore has nothing to repair and in fact nudges MSE raw
  *up* by rescaling rows back toward pre-deflation magnitude.

**Best config = step 5** (6-source + learned-weight vote + donor-SVD-4 +
control-cov-20; NO Gram deflate, NO norm restore): Jurkat PDS 0.926 / NMAE raw
+0.149 / MSE raw 0.0069; RPE1 PDS 0.992 / NMAE raw -0.009 / MSE raw 0.0092.
Step 4 is within noise on PDS and slightly better on avg_score / Jurkat NMAE, so
"step 4 or 5" is the operating point. The PDS<->MSE tension IS resolved on the
harness -- but by elements 1/2/3/4 + analytic render, not by the
Gram-whitening + norm-restore pair the memo emphasised.

**Critical caveat for a real submission.** These gains ride on nadig HepG2 /
replogle RPE1 / nadig Jurkat / K562-GWPS as transfer sources, and the CV-learned
weights zero out orion. The local harness panels are essential-gene-heavy so all
those sources have coverage there; the **official 300-target panel is not**
(`reports/backbone_300panel_coverage.md`: orion 300/300, K562-GWPS 271/300, the
essential screens ~0/300). A real 6-source submission on the official panel would
fall back to orion + K562-GWPS only, where the learned (orion~=0) weights break.
**Not submitted. Do not submit this weight vector without re-solving weights on
official-panel-covering sources.**


2026-08-30. Harness: local Jurkat/RPE1 proxy panels (`data/interim/eval_bundle_v2/{Jurkat,RPE1}`), NOT the official 300 panel. All metrics `from_replicate` unless noted `_rawagg` (pre-scaling agg mean). `MSE raw` = `expr_mse_unbiased_capped_raw`; `MSE uncap` = `expr_mse_unbiased_raw`; `NMAE raw` = `de_wilcoxon_lfc_nmae` (from_replicate). Sources per line: 5 active (the evaluated line dropped from the 6-source set). shrinkage=1.0 fixed, Poisson-free stochastic rounding, self-KD unchanged.

See [[vcc2026_local_scoring_caveats]]: harness PDS is not on the real-LB 0.641→0.82 scale.

## Ladder

| step | line | n_seed | PDS | MSE raw | MSE uncap | NMAE raw | avg_score |
|---|---|---|---|---|---|---|---|
| step1_noan | Jurkat | 1 | 0.6127 | 0.0288 | 0.0287 | -0.3989 | 0.1150 |
| step1_noan | RPE1 | 1 | 0.4969 | 0.0270 | 0.0268 | -0.4111 | 0.0334 |
| step1_an | Jurkat | 1 | 0.6453 | 0.0247 | 0.0244 | -0.3703 | 0.1243 |
| step1_an | RPE1 | 1 | 0.5936 | 0.0230 | 0.0225 | -0.3882 | 0.0565 |
| step1 | Jurkat | 3 | 0.6471±0.0016 | 0.0247±0.0000 | 0.0244±0.0000 | -0.3698±0.0009 | 0.1247±0.0017 |
| step1 | RPE1 | 3 | 0.5946±0.0014 | 0.0230±0.0000 | 0.0225±0.0000 | -0.3857±0.0080 | 0.0586±0.0035 |
| step1b | Jurkat | 3 | 0.8296±0.0026 | 0.0083±0.0000 | 0.0080±0.0000 | -0.0615±0.0014 | 0.2005±0.0016 |
| step1b | RPE1 | 3 | 0.8132±0.0051 | 0.0099±0.0000 | 0.0095±0.0000 | -0.1689±0.0041 | 0.1135±0.0026 |
| step2 | Jurkat | 3 | 0.8296±0.0026 | 0.0083±0.0000 | 0.0080±0.0000 | -0.0615±0.0014 | 0.2005±0.0016 |
| step2 | RPE1 | 3 | 0.8132±0.0051 | 0.0099±0.0000 | 0.0095±0.0000 | -0.1689±0.0041 | 0.1135±0.0026 |
| step3 | Jurkat | 3 | 0.8033±0.0018 | 0.0112±0.0000 | 0.0108±0.0000 | 0.1724±0.0015 | 0.3381±0.0007 |
| step3 | RPE1 | 3 | 0.8264±0.0045 | 0.0084±0.0000 | 0.0079±0.0000 | 0.0621±0.0046 | 0.2119±0.0012 |
| step4 | Jurkat | 3 | 0.9192±0.0059 | 0.0065±0.0000 | 0.0061±0.0000 | 0.2037±0.0029 | 0.3098±0.0013 |
| step4 | RPE1 | 3 | 0.9232±0.0010 | 0.0088±0.0000 | 0.0082±0.0000 | 0.0186±0.0044 | 0.1873±0.0020 |
| step5_cc20 | Jurkat | 3 | 0.9260±0.0089 | 0.0069±0.0000 | 0.0065±0.0000 | 0.1493±0.0025 | 0.2836±0.0015 |
| step5_cc20 | RPE1 | 3 | 0.9919±0.0055 | 0.0092±0.0000 | 0.0086±0.0000 | -0.0085±0.0046 | 0.1789±0.0002 |
| step6_cc20_d10 | Jurkat | 3 | 0.8828±0.0103 | 0.0062±0.0000 | 0.0058±0.0000 | 0.1022±0.0019 | 0.2478±0.0021 |
| step6_cc20_d10 | RPE1 | 3 | 0.9483±0.0044 | 0.0096±0.0000 | 0.0086±0.0000 | -0.0518±0.0041 | 0.1499±0.0010 |
| step7_cc20_d10_p99 | Jurkat | 3 | 0.8811±0.0115 | 0.0075±0.0000 | 0.0071±0.0000 | 0.0969±0.0015 | 0.2585±0.0027 |
| step7_cc20_d10_p99 | RPE1 | 3 | 0.9488±0.0040 | 0.0112±0.0000 | 0.0107±0.0000 | -0.0593±0.0042 | 0.1554±0.0010 |

## Step 5 — control-covariance dimension sweep (seed 11)

| ctrl_cov_k | line | PDS | MSE raw | NMAE raw |
|---|---|---|---|---|
| 5 | Jurkat | 0.9016 | 0.0067 | 0.1808 |
| 5 | RPE1 | 1.0054 | 0.0090 | -0.0090 |
| 10 | Jurkat | 0.9107 | 0.0068 | 0.1676 |
| 10 | RPE1 | 0.9957 | 0.0091 | -0.0096 |
| 15 | Jurkat | 0.9224 | 0.0069 | 0.1603 |
| 15 | RPE1 | 0.9935 | 0.0092 | -0.0142 |
| 20 | Jurkat | 0.9260±0.0089 | 0.0069±0.0000 | 0.1493±0.0025 |
| 20 | RPE1 | 0.9919±0.0055 | 0.0092±0.0000 | -0.0085±0.0046 |

## Steps 6–7 — Gram deflate sweep + norm restore (seed 11)

| config | line | PDS | MSE raw | MSE uncap | NMAE raw |
|---|---|---|---|---|---|
| step6_cc10_d10 | Jurkat | 0.8621 | 0.0062 | 0.0058 | 0.1095 |
| step6_cc10_d10 | RPE1 | 0.9532 | 0.0096 | 0.0086 | -0.0552 |
| step6_cc10_d15 | Jurkat | 0.8424 | 0.0060 | 0.0056 | 0.0870 |
| step6_cc10_d15 | RPE1 | 0.9194 | 0.0098 | 0.0085 | -0.0735 |
| step6_cc10_d20 | Jurkat | 0.8209 | 0.0057 | 0.0053 | 0.0691 |
| step6_cc10_d20 | RPE1 | 0.8833 | 0.0099 | 0.0084 | -0.0815 |
| step6_cc20_d10 | Jurkat | 0.8828±0.0103 | 0.0062±0.0000 | 0.0058±0.0000 | 0.1022±0.0019 |
| step6_cc20_d10 | RPE1 | 0.9483±0.0044 | 0.0096±0.0000 | 0.0086±0.0000 | -0.0518±0.0041 |
| step7_cc10_d10_p99 | Jurkat | 0.8585 | 0.0076 | 0.0072 | 0.1027 |
| step7_cc10_d10_p99 | RPE1 | 0.9557 | 0.0112 | 0.0107 | -0.0623 |
| step7_cc10_d15_p99 | Jurkat | 0.8403 | 0.0079 | 0.0075 | 0.0800 |
| step7_cc10_d15_p99 | RPE1 | 0.9164 | 0.0118 | 0.0112 | -0.0981 |
| step7_cc10_d20_p99 | Jurkat | 0.8196 | 0.0081 | 0.0077 | 0.0589 |
| step7_cc10_d20_p99 | RPE1 | 0.8800 | 0.0121 | 0.0115 | -0.1086 |
| step7_cc10_d15_l2 | Jurkat | 0.8395 | 0.0089 | 0.0085 | 0.0706 |
| step7_cc10_d15_l2 | RPE1 | 0.9180 | 0.0114 | 0.0109 | -0.0968 |
| step7_cc20_d10_p99 | Jurkat | 0.8811±0.0115 | 0.0075±0.0000 | 0.0071±0.0000 | 0.0969±0.0015 |
| step7_cc20_d10_p99 | RPE1 | 0.9488±0.0040 | 0.0112±0.0000 | 0.0107±0.0000 | -0.0593±0.0042 |

## Weight-learning sanity — step 3 vote, learned vs equal weights (seed 11)

| weights | line | PDS | NMAE raw | avg_score |
|---|---|---|---|---|
| equal | Jurkat | 0.6646 | -0.4815 | 0.1715 |
| equal | RPE1 | 0.6866 | -0.3949 | 0.1041 |
| CV-learned | Jurkat | 0.8033±0.0018 | 0.1724±0.0015 | 0.3381±0.0007 |
| CV-learned | RPE1 | 0.8264±0.0045 | 0.0621±0.0046 | 0.2119±0.0012 |

## Pre-flight — analytic bulk match (element 7 render), OFF vs ON, step 1, seed 11

| variant | line | PDS | MSE raw | NMAE raw |
|---|---|---|---|---|
| step1_noan | Jurkat | 0.6127 | 0.0288 | -0.3989 |
| step1_noan | RPE1 | 0.4969 | 0.0270 | -0.4111 |
| step1_an | Jurkat | 0.6453 | 0.0247 | -0.3703 |
| step1_an | RPE1 | 0.5936 | 0.0230 | -0.3882 |

## Norm-restore check (element 6): step 6 should hurt MSE/NMAE, step 7 restore

- **Jurkat**: PDS 0.9260±0.0089 → 0.8828±0.0103 → 0.8811±0.0115; MSE raw 0.0069±0.0000 → 0.0062±0.0000 → 0.0075±0.0000; NMAE raw 0.1493±0.0025 → 0.1022±0.0019 → 0.0969±0.0015
- **RPE1**: PDS 0.9919±0.0055 → 0.9483±0.0044 → 0.9488±0.0040; MSE raw 0.0092±0.0000 → 0.0096±0.0000 → 0.0112±0.0000; NMAE raw -0.0085±0.0046 → -0.0518±0.0041 → -0.0593±0.0042
