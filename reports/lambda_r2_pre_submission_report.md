# Lambda 0.78 (K562-missing pb amplitude), Render 2: pre-submission report (2026-10-06/07)

Status: built, prepped, gates passed. Submitted only after this report. Model name "開運". Entry: see the ledger section below.

## 1. What was tested
- Question: does reducing pb amplitude on the 29 K562-missing targets (λ = 0.78, others 1) improve MSE at matched B?
- Comparison base: otafuku sauce (k=100 untested-gene collapse, M = 1.3863, 2–50 kb cap).
- Only the pb-side amplitude of 29 rows changed. CPM side, SVD-4, vote, pseudocount, neighbour cap and collapse are unchanged.
- Common scalar per context (pb side only, same for all targets): s_A = 1.01734, s_B = 1.01762, s_C = 1.01905 (= sqrt(B_ref / B_render1), per the pre-render procedure).
- This is a pb-only allocation test. DE metrics are NOT guaranteed unchanged; they are reported below.

## 2. Gates (rendered candidate)
- B (scoring-matched, this box's implementation): A 0.180496 / B 0.170724 / C 0.174857 vs otafuku 0.180511 / 0.170748 / 0.174876 (within 0.02%).
- Claim: A 0.189848 / B 0.216416 / C 0.219811. B/claim: 0.951 / 0.789 / 0.796 (all ≤ 1).
- Production-matched diff-space cosine: median 1.0000 in all contexts; 0 targets below 0.9 (diagnostic file: lambda_r2_diffcos_diagnostic.md).
- Pseudobulk direction (base vs candidate, all 300 panel genes removed; scripts/pb_direction_compare.py; reports/pb_direction_compare.csv): see section 4.

## 3. DE sign flips, stratified (diagnostic only; not a pass/fail gate)
Definitions. Denominator = calls of target × tested gene (control CPM ≥ 5, self gene excluded). "Flip" = sign(LFC_base) ≠ sign(LFC_candidate). The threshold rows keep calls where BOTH |LFC_base| ≥ thr AND |LFC_candidate| ≥ thr. No significance filter. There is no render-to-render noise baseline (see section 6).

| context | group | all calls: flips / N (rate) | both |LFC| ≥ 0.1 | both |LFC| ≥ 0.2 |
|---|---|---|---|---|
| A | all | 330,525 / 2,975,400 (11.1%) | 4,497 / 667,285 (0.67%) | 124 / 286,712 (0.04%) |
| A | K562-missing 29 | 51,384 / 287,622 (17.9%) | 669 / 50,952 (1.31%) | 14 / 25,812 (0.05%) |
| A | rest 271 | 279,141 / 2,687,778 (10.4%) | 3,828 / 616,333 (0.62%) | 110 / 260,900 (0.04%) |
| B | all | 421,116 / 2,878,800 (14.6%) | 23,585 / 738,628 (3.19%) | 4,019 / 298,824 (1.35%) |
| B | K562-missing 29 | 70,264 / 278,284 (25.2%) | 3,222 / 54,497 (5.91%) | 520 / 25,095 (2.07%) |
| B | rest 271 | 350,852 / 2,600,516 (13.5%) | 20,363 / 684,131 (2.98%) | 3,499 / 273,729 (1.28%) |
| C | all | 356,432 / 3,033,000 (11.8%) | 4,629 / 667,181 (0.69%) | 81 / 276,435 (0.03%) |
| C | K562-missing 29 | 51,817 / 293,190 (17.7%) | 608 / 52,488 (1.16%) | 5 / 26,216 (0.02%) |
| C | rest 271 | 304,615 / 2,739,810 (11.1%) | 4,021 / 614,693 (0.65%) | 76 / 250,219 (0.03%) |

Reading (diagnostic only): most flips are on near-zero LFCs. Flips above |LFC| ≥ 0.2 are rare in A and C, and somewhat more common in B. The K562-missing group flips more often than the rest in every context at every threshold. Raw flip rates are not interpretable without a render-noise baseline. Source table: reports/lambda_sign_flips_stratified.csv.

## 4. Pseudobulk direction, base vs candidate (PDS-style: all 300 panel genes excluded)
| context | group | n | cosine median | p10 | min |
|---|---|---|---|---|---|
| A | K562-missing | 29 | 0.999872 | 0.999836 | 0.999817 |
| A | rest | 271 | 0.999989 | 0.999983 | 0.999970 |
| B | K562-missing | 29 | 0.999875 | 0.999812 | 0.999658 |
| B | rest | 271 | 0.999991 | 0.999986 | 0.999972 |
| C | K562-missing | 29 | 0.999852 | 0.999813 | 0.999806 |
| C | rest | 271 | 0.999989 | 0.999986 | 0.999979 |

Most-changed targets (lowest cosine): A TDRD7, EPHB2, NICN1, PBLD, HEATR6; B MAPK7, TMEM79, SNN, SOCS5, SLC44A1; C SOCS5, TBC1D19, PSMB9, SEMA4F, TMEM79. Most of these are K562-missing targets. Direction is essentially preserved (median ≥ 0.99985 everywhere). PDS, which is scale-invariant per target, is expected to move very little from this. Any PDS change would come from the render's sampling, not the scale.

## 5. n_pred (DE calls per target)
| context | group | base median → candidate median |
|---|---|---|
| A | K562-missing 29 | 6517 → 6530 |
| A | rest 271 | 6067 → 6067 |
| B | K562-missing 29 | 5346 → 5341 |
| B | rest 271 | 5132 → 5120 |
| C | K562-missing 29 | 5821 → 5812 |
| C | rest 271 | 5649 → 5650 |

Per-target changes range from about −94 to +84 calls in A, −55 to +65 in the K562-missing group in B. Whole-context medians: A 6093.5 → 6090, B 5145 → 5151, C 5661 → 5665. Files: reports/lambda_de_npred_{A,B,C}.csv.

## 6. Limits and what was not established
- No render-to-render noise control. The same-seed reruns are near-identical in direction (section 4), but the DE flip rates have not been measured against a second render of the same base.
- "Cell totals unchanged" means the total UMI summed over each target's 400 cells is identical between base and candidate, for every target (max abs relative change 0). It does NOT mean per-cell totals are unchanged. Per-cell library-size change (max relative, per context): A 1.4%, B 4.3%, C 1.3%.
- The 0.78 value comes from the audit's median ratio (24.0/30.7). It is a test level, not an optimum, and it may not transfer to other missing-source patterns.
- The K562-missing group is the only group changed. A positive or negative result must not be generalised to other missing-source cases, and must not be read as a verdict on normalisation under missing sources (not a bug claim).

## 7. Decision rules (provisional, set before submission)
- MSE raw < 0.930: promising (provisional level, not significance).
- MSE raw > 0.936: reject.
- Between: hold.
- Adoption requires PDS, DE metrics and Overall together. If MSE improves but Overall worsens, do NOT promote to self-best automatically.
- No numeric MSE prediction is made here: there is no evidence base to quantify the allocation effect.

## 8. Artefacts
- prep file: pred_lambda_r2.vcc, sha256 98d7cd7d87f458f18e6d89717a2a75099fe903ec77c1be59da8d23ec9ffdc310
- Build: scripts/lambda_build.py (RTAG=r2, S_A/S_B/S_C as in section 1, LAMBDA_K562MISS=0.78).
- Output dir: ...pbvoteagree-punchnorm1.15_lambda078-k562missing-otafuku-base-r2
- DE: scripts/de_compare_lambda.py (per-gene tables reports/lambda_de_pergene_{A,B,C}.parquet)
- Direction: scripts/pb_direction_compare.py
