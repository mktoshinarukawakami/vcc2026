# Context-identity challenger diagnostics: pre-registration DRAFT (2026-10-22)

**Status: DRAFT, not frozen.** Nothing here has been run. Per the directive, no diagnostic runs before the
Safe artifact freeze. Two open decisions (section 0) need the user before freezing. Definitions below are fixed
before any metric is computed and do not change after results are seen.

## 0. Feasibility facts found while drafting (data inspection only, no metrics)

DepMap Public 24Q4 coverage of the three source lines:

| source line | DepMap ID | CCLE expression | CRISPR gene effect |
|---|---|---|---|
| K562 | ACH-000551 | yes | yes |
| HCT116 | ACH-000971 | yes | yes |
| HEK293T | not in DepMap; nearest "HEK TE" ACH-000049 | HEK TE only | **no (HEK TE has none either)** |

Consequences:

1. **Diagnostic A cannot satisfy "3/3 folds" as written.** The HEK293T fold has no gene effect for the held-out line,
   and HEK293T has no gene effect as a training line either.
   - **Open decision A:** either
     - (a) declare A **NOT_EVALUABLE → FAIL** (no challenger from A), or
     - (b) evaluate A on the two evaluable folds (K562, HCT116) only, with HEK293T excluded from fitting, and change the
       PASS rule to "2/2 evaluable folds".
   - (b) changes the user's PASS rule, so it is the user's call.
   - **Recommended: (a)**, because the pre-stated rule cannot be met.
2. **Diagnostic B needs a CCLE expression profile for HEK293T.**
   - **Open decision B:** use HEK TE (ACH-000049, HEK-derived) as the expression proxy, recorded as a proxy, or declare B
     NOT_EVALUABLE.
   - **Recommended: use the HEK TE proxy and record it.**
3. **Cosine invariance.** A per-target positive scalar gain (diagnostic A) leaves each target's raw cosine unchanged. A's
   "strong-quartile cosine improvement" is therefore measured on **across-target-centred** profiles (the standing
   centred-evaluation rule). Under raw cosine, A would be gain-invariant by construction.

## 1. Common data (both diagnostics, fixed)

- **Source responses** Δ_s(t) ∈ R^G for s ∈ {K562 (Replogle GWPS bulk delta), HCT116, HEK293T (Orion)}.
  - They are taken exactly as the Safe D builder loads them (`scripts/build_vcc_submission_v11_topline.py` source
    loaders, read-only import), on the active gene axis.
- **Target mask T:** targets present in all three sources, with a finite Δ for every gene in G.
- **Gene mask G:** active-axis genes that are finite in all three sources.
- **Folds:** leave-one-cell-line-out, i.e. hold out L ∈ {K562, HCT116, HEK293T} and use the other two as training sources.
- **Baseline ("fixed-weight Safe")** in each fold: Δ̂_base(t) = Σ_{s≠L} w_s Δ_s(t).
  - w = the Safe vote weights (`reports/pds_topline_weights_official.json`) renormalised over the two training lines.
- **Truth:** Δ_L(t). No validation truth, no D/E/F truth and no leaderboard score is used anywhere.

## 2. Metrics (fixed)

All metrics are computed on the held-out line L.

- **MSE proxy:** mean over t ∈ T and g ∈ G of (Δ̂ − Δ_L)². Reduction = 1 − MSE_ch / MSE_base.
- **Centred profiles:** x̃(t) = x(t) − mean_{t'∈T} x(t'), each centred within its own matrix (prediction or truth).
- **Strong quartile:** targets in the top 25 % of ‖Δ_L(t)‖₂.
- **Strong-quartile cosine:** mean over the strong quartile of cos(Δ̃̂(t), Δ̃_L(t)). Improvement = challenger − base.
- **Centred cosine (B):** the same, over all of T.
- **PDS-like retrieval:** for each t, rank t among all t' ∈ T by Euclidean distance ‖Δ̃̂(t) − Δ̃_L(t')‖.
  Score = mean of 1 − (rank − 1)/(|T| − 1). Degradation = base − challenger.
- **Finiteness:** any NaN or Inf in a prediction or metric → FAIL.

## 3. Diagnostic A: depmap_context_strength_pb_v1

- **Strength:** r_s(t) = ‖Δ_s(t)‖₂ over G.
- **Gene effect:** e_s(t) = DepMap Chronos value for line s and target t.
- **Fit**, on the training lines only, pooled over t: log r_s(t) = a + b·e_s(t) (ordinary least squares).
- **Gain** for the held-out line: g_L(t) = clip(exp(b·(e_L(t) − mean_{s≠L} e_s(t))), 0.5, 2.0). Missing e → g = 1.
- **Challenger:** Δ̂_ch(t) = g_L(t)·Δ̂_base(t).
- **PASS** (user's rule):
  - MSE reduction > 0 in 3/3 folds;
  - median MSE reduction ≥ 10 %;
  - strong-quartile centred-cosine improvement ≥ 0.05;
  - PDS-like degradation ≤ 0.01;
  - no fold with MSE worse than +5 %;
  - NaN/Inf count 0.
- **Final application (only if PASS):** D uses MOLM-13 (ACH-000362) gene effect, E uses U-87 MG (ACH-000075), F uses gain 1.0.

## 4. Diagnostic B: ccle_context_gain_pb_v1

- **Similarity:** sim(L, s) = Pearson correlation of the CCLE-mean-centred log TPM profiles of L and s, over the top 3,000
  CCLE-variable genes. This is the same gene selection as `scripts/match_context_to_ccle.py`. HEK293T uses the HEK TE
  proxy if decision B is yes.
- **Weights:** w_s^B ∝ w_s · exp(sim(L, s)/τ) with τ = 0.1, normalised over the training lines.
- **Challenger:** Δ̂_ch(t) = Σ_{s≠L} w_s^B Δ_s(t).
- **PASS** (user's rule):
  - centred cosine improved in 3/3 folds;
  - median centred-cosine improvement ≥ 0.05;
  - strong-quartile improvement ≥ 0.10;
  - MSE proxy reduction ≥ 10 %;
  - no fold with centred cosine worse by > 0.02;
  - PDS-like degradation ≤ 0.01;
  - NaN/Inf count 0.
- **Final application (only if PASS):** D uses sim(MOLM-13, s), E uses sim(U-87 MG, s); F keeps the Safe weights.

## 5. Winner rule (from the directive; unchanged)

- A only passes → A. B only passes → B.
- Both pass → the larger median MSE reduction, then the better worst fold, then lower complexity.
- Both fail → no challenger (Safe only).
- No threshold or formula changes after results.
