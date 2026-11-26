# Cross-review: A2 (Metric & Scoring) reviews A3 (Transfer Biologist)

Date: 2026-10-17. Read-only. I wrote only this file.

What I reviewed: `agent_outputs/A3_transfer_biologist.md`, all 343 lines.

How I checked it:
- I re-opened the cited evidence and re-ran two small read-only counts (a regex over `pert_counts.csv`, and a grep of the KOLF metadata).
- I compared A3's magnitudes with my own marginal-value and detectability analysis (`agent_outputs/A2_metric_analyst.md`, sections F6–F10 and §5).

Labels: **PASS** means the claim matches the cited evidence; **FAIL** means it does not. VERIFIED, UNVERIFIED and ESTIMATE are used as in my report.

---

## 1. Spot-checks of A3's VERIFIED claims

| # | A3 claim | cited evidence | result | notes |
|---|---|---|---|---|
| S1 | **V16** (core-family regex hits exactly CDK8, EEF1A2, MED13, MED15, MED25, NUP37, PSMB9), **V17** (43/300 zinc-finger prefixes), **V18** (all 32 named symbols are in the panel) | `/home/user/vcc/data/external/vcc_2026_controls/pert_counts.csv` | **PASS** | I re-ran A3's regexes: 300 unique targets, the same 7 core hits, 43 ZF-prefix symbols, 0 of the 32 named symbols missing. Caveat: the "almost free of core machinery" reading in §6.0 rests on family prefixes; the functional classification is ESTIMATE, as A3 says. |
| S2 | **V22**: LOCO cosine / sign accuracy for K562 0.049/0.555, HCT116 0.0155/0.500, HEK293T 0.0155/0.500, H1 0.069/0.525; K562 Q4 0.134/0.685, Q1 0.030/0.505 | `/home/user/vcc/reports/loco_benchmark.md` L11-20, L25, L39, L98 | **PASS (numbers)**, with minor labelling issues | (a) The H1 row comes from the "+H1 (4 sources)" run (L96-98), with H1 held out. The table header "LOCO with 3 sources" does not cover it. (b) Values are medians. The cosine is centred over all genes; only sign accuracy uses the top-200 \|z\| genes (`scripts/loco_benchmark.py` L35-38, L195-206, L221-222). (c) LOCO uses **equal** weights, not 3:1:1 (script L27-29), so it says nothing about the production weighting. (d) These are the numbers after the mid-run pseudocount fix (`self_best_checksums.md` L2562-2580). |
| S3 | **V24**: held-out CD4 0.0077/0.505 | `loco_benchmark.md` L169-171 | **PASS** | — |
| S4 | **V23**: c_agg K562 0.1508, HCT116 0.0420, HEK293T 0.0343, H1 0.0814 | `/home/user/vcc/reports/loco_cagg_suite.md` L9-16 | **PASS (numbers), FAIL (interpretation)** | See E3. |
| S5 | **V28**: K562:Orion reliability from disagreements is 45:55 on Jurkat and 44:56 on RPE1 | memory `k562-gwps-vote-underweighted.md` L29 | **PASS** | The interpretation leaves out a conflict with production's weighting; see E5. |
| S6 | **V27**: solo sign accuracy K562 0.65/0.64, Orion 0.68/0.64, 3-source vote 0.61/0.60; H1 0.576/0.652 on 7/11 targets | memory `k562-gwps-vote-underweighted.md` L22-23; `kaipengm2-repo-review.md` L27-28 | **PASS** | The source note itself calls the H1 figure "low power". |
| S7 | **V30**: CD4 as a 4th vote on the harness; Jurkat avg 0.1740 → 0.1696, sign_acc_modelsig 0.7036 → 0.6956; RPE1 0.1080 → 0.1082 | `/home/user/vcc/reports/marson_source_sweep.csv` rows 2-3, 5-6 | **PASS (numbers), incomplete** | The same rows show scaled NMAE got *worse* on both lines (Jurkat −0.0531 → −0.0624, RPE1 −0.1567 → −0.1637) while PDS rose (+0.013, +0.0095). Under the project rule, NMAE is the reason to reject; a −0.008 move in sign accuracy on a single seed (111101) is not evidence by itself. |
| S8 | **V31**: CD4 pseudobulk-only source on the harness, PDS Jurkat +0.0013, RPE1 −0.0256 | `/home/user/vcc/reports/pb_cd4_source_gate_check.md` L6, L11 | **PASS** | — |
| S9 | **V32**: houji-cha moved the LB 0.1398 → 0.1326 and PDS 0.815 → 0.795; the build was confounded | consult §5-6; the exact status JSONs (mugi-cha `XDORMA5J8jckjs99lrxY`, houji-cha `5toJOoAR5cP3C2cGZokl`) | **PASS** | Exact values: Overall 0.139758 → 0.132582 (−0.007176), PDS 0.814816 → 0.795444. |
| S10 | **V35**: キムライプ MSE +0.003 / REACH +0.003 vs toki315; ara-jiru +0.0059 / +0.0041 | exact status JSONs | **PASS** | Exact: キムライプ +0.00315 / +0.00266; ara-jiru +0.00593 / +0.00405. |
| S11 | **V9**: preflight counts an Orion target as covered when kd_quality is pass **or** fail | `src/vcc2026/production/preflight.py` L33-39 | **PASS** | — |
| S12 | **V11**, **V15**, **V19**, **V21**, **V40** | `context_identification.md` L75-83; `context_response_profiles.md` L55-62; `p53_targets_in_panel.md` L5, L33-41; `expr_gain_diag.md` L12-24; figshare JSON | **PASS** | — |

**Overall**: every number I re-checked (more than 12 claims) matches its source. The problems are in what A3 infers from those numbers and in what it leaves out (§2).

---

## 2. Errors, overclaims, unsupported numbers, and missing vetoes or caveats

### Errors

**E1 — FAIL. §6.1 "VERIFIED anchors: single source or weight changes have moved Overall between −0.0072 (houji-cha) and +0.0014 (sukiyaki)".**
- The positive end is wrong. The single-variable real-LB reweight 1:1:1 → 2:1:1 ("tempura") gained **+0.0068** (`self_best_checksums.md` L646-653; memory `k562-gwps-vote-underweighted`).
- A source-side processing change, posterior wall, lost **−0.0211** (consult §5).
- The correct anchor range for source content and weights is therefore **−0.0072 to +0.0068**, or down to −0.021 if source processing counts.
- This matters because the range is A3's anchor for its "10⁻³ band", and it understates both the upside and the downside for A and B.

**E2 — minor FAIL. §6.1 "amplitude reallocations moved it within about ±0.0006".**
- Potato gratin (agreement-weighted amplitude) lost −0.0013 (`instructions_log.md` L322-327), so the band is about ±0.0013.
- A3 lists potato gratin in V35 but without its number.

### Overclaims

**E3 — overclaim. §6.0 bottom line: "KOLF is no worse a donor than a somatic line", based on V23 and V27.**
- **Direction is reversed.** V23 measures H1 as the held-out line *predicted from* somatic donors. It does not measure H1 (or KOLF) acting *as* a donor.
- **Different evaluation sets.** H1 has n_shared = 300 (the VCC2025 panel targets), while HCT116/HEK293T have about 18,300 genome-wide targets, mostly weak. Their cosines are not comparable.
- **The ledger's own synthesis says the opposite**: "H1's own effects are comparatively harder to predict from the other 3 lines ... (flatter quartile rise)" (`self_best_checksums.md`, LOCO entry after L2590).
- **c_agg failed its validation against leaderboard facts.** Agreement weighting scores *higher* on c_agg in all 4 lines, but scored *worse* on the LB (`loco_cagg_suite.md` Item 1; `self_best_checksums.md` L2845 "VALIDATION FAILED on 2/3 facts").
- **The donor-direction evidence that does exist is a no-op**: adding H1 as a voting source moved the other lines by ≤ 0.002 (ledger LOCO entry).
- **V27 has very low power** (7/11 targets).
- This should be downgraded to UNVERIFIED (weak).

**E4 — incomplete. V30 (see S7).** It omits the NMAE worsening, which is the rule-relevant metric.

**E5 — interpretation gap. V28 is used as "reliability ≈ same across lines", but it conflicts with production's weights.**
- The harness disagreement estimate (K562:Orion 45:55) points *away* from production's leaderboard-backed 3:1:1, which is 60:40.
- On the LB, going from 33:67 (1:1:1) to 50:50 (2:1:1) gained +0.0068.
- So a "reliability-weighted" rule estimated on the harness would move weights back toward a configuration the LB already scored as worse. A3 does not flag this concrete risk for B.

**E6 — weak evidence. V20 (p53 gate ON = OFF).**
- That harness run was in a broken regime: avg_score −0.69, MSE 0, PDS from_baseline 0.014 (`p53_gating_experiment.md` L24-33).
- "Identical ON/OFF" therefore says little about how relevant p53 is now.

**E7 — speculative. V45 ("the int8 step 0.04 erases weak-gene signs") and U3.**
- The arithmetic is right: 0.04/0.58 = 6.9 %.
- But the comparison mixes units. The meaning of the KOLF viewer values is unknown, and production's lfc bound applies to *post-shrink* deltas. This should be labelled ESTIMATE, as U3 implies.

### Missing hard vetoes and caveats

**M1 — missing veto: detectability floor.**
- On the LB, REACH alone drifts by up to ±0.011 raw (about ±0.002 Overall) across 9 pairs where nothing on the DE side was designed to change (A2 F8). Drift in PDS and MSE is unmeasured.
- A3 puts restricted A and B in the "10⁻³ band" but does not draw the consequence: such effects **cannot be confirmed with one submission** under the single-variable rule.
- Every candidate needs a pre-registered expected effect of at least ~0.002 Overall before it gets a slot.

**M2 — missing veto: the m_cap STOP.**
- A3 cites m_cap 1.7 (V3) but does not work out the margins. The derived m is 1.5354 / 1.5910 / 1.6597, which leaves **18.4 / 12.4 / 4.7 %** headroom on B(m=1) before STOP (`m_policy.py` L85-96).
- A KOLF vote, or masking pluripotency genes, can lower pseudobulk energy: more disagreement, with agreement-shrink 0.5, means a lower norm. That could trip the STOP in the third context.
- This applies to A and B.

**M3 — missing magnitude bound for "coverage filler" use (ESTIMATE).**
- On validation, KOLF in this role would touch at most the 29/300 targets K562 lacks, about 10 % per context.
- Example: a per-target PDS rank gain of +0.05 on those targets is +0.0048 aggregate raw PDS, i.e. **+0.0018 Overall** at slope 2.21. That is at the detectability floor.
- So the restricted use A3 favours is low-magnitude by construction.

**M4 — missing caveat for C: the NMAE cliff.**
- NMAE has no 0 floor (`scoring.py` L187, `ERROR_LINEAR`). At cpm1.2, NMAE raw 1.028 cost −0.127 of NMAE score.
- A3 cites only the net −0.0117.

**M5 — a cheap check A3 defers to 10/22 can be done now on validation.**
- How many of the 29 K562-missing validation targets KOLF covers can be computed from on-disk files: the KOLF `github_gene_ids.txt` and the K562-GWPS target table. Metadata only, minutes.
- A3's U11 frames this only for the final panel.

**M6 — minor caveat on the B rule A3 suggests (exclude KD-failed source rows).**
- The ledger shows the vote sign is robust to cell-starved sources: 0 of 18,102 genes flipped sign; only magnitude moved, at cosine 0.42-0.81 (`self_best_checksums.md` L2732-2790).
- So the expected effect of that rule is probably below the floor too, and it is still a D change that needs a slot.

---

## 3. Agreement with A3's verdicts, from the metric/scoring perspective

| candidate | A3 verdict | A2 verdict | agree? | consistency of magnitudes |
|---|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT, limited to cheap gates | GO_METADATA_ONLY_PREFLIGHT | **Agree** | A3's "10⁻³ band" holds for *restricted* use and matches my M3 bound (~+0.002). For a *co-equal* vote, the corrected anchors (E1) give a band of about **±0.007**, which matches mine (−0.007 to +0.007). We agree on a conditional upside if D/E/F has a pluripotent context; I estimate it at +0.005 to +0.01 (ESTIMATE), A3 leaves it unquantified. A3's pluripotency-mask veto (A-V4) and coverage gate (A-V5) are good additions that my report lacks. |
| B | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | same | **Agree** | A3 estimates ~10⁻⁴ to 10⁻³; I estimate −0.002 to +0.003 with the median below the detectability floor. These are consistent. I would rate confidence *low* rather than A3's "moderate", because of E5: reliability estimates from the harness have already pointed in the opposite direction to the LB. |
| C | POST_FINAL (stricter) | POST_FINAL (stricter) | **Agree** | The reasoning is identical: on the pseudobulk side, m re-derivation cancels the gain; on the CPM side, it trades NMAE against REACH. My curvature bound adds an upside cap of about **+0.0016 Overall** if the per-context optima sit 0.2 (absolute amplitude) from 0.6, against a −0.012 tail. That only strengthens POST_FINAL. |

### Conflicts with my own report, including one correction to mine

1. **My U8 was overstated.** I wrote that the LOCO numbers were "affected by a pseudocount bug later found (ledger L2707)". Re-reading the ledger, the bug was found and **fixed mid-run**, and the published `loco_benchmark.md` numbers are post-fix (L2562-2580). L2707 is about production's exposure to the same bug.
   - The LOCO caveats that actually apply are: equal weights rather than 3:1:1, target sets that differ between held-out lines, the c_agg / MSE-proxy validation failure (L2845), and the two contradictions with the LB (consult §6).
   - A3 is right not to cite the bug. The Coordinator should take this correction in place of my U8.
2. **Anchor range.** My report used tempura's +0.0068 as the upper anchor; A3 used +0.0014. The ledger supports +0.0068 (E1).
3. **B confidence.** A3 says "moderate", I say "low". This is minor and does not change the verdict.

---

## 4. For the Coordinator to resolve, or to ask the human

1. **Fix the source-change anchor range** in the synthesis: −0.0072 (houji-cha) to +0.0068 (tempura), with posterior wall −0.0211 as the processing-change tail (E1).
2. **Downgrade** A3's "KOLF is no worse a donor than a somatic line" to UNVERIFIED (weak) (E3). It should not support the GO for A.
3. **Add a cross-candidate detectability rule** (M1): a pre-registered expected effect of at least ~0.002 Overall before any slot is spent. A3's vetoes do not make this explicit. I did not read the other analysts' reports.
4. **Add the m_cap headroom veto** (M2) for A and B. Context C/F leaves only 4.7 % of B(m=1).
5. **Ask the human** to approve a metadata-only intersection of KOLF's on-disk `github_gene_ids.txt` with the 29 K562-missing validation targets (M5). It is cheap evidence on whether A's coverage-filler route can reach anything at all.
6. **B governance (E5)**: if a reliability rule is ever estimated from the harness or LOCO, decide *in advance* whether it may move weights away from the LB-backed 3:1:1, and in which direction.
7. **Merge overlapping human questions**:
   - A3 Q1 = A2 Q1 (are D/E/F scores hidden until after the deadline?)
   - A3 Q3 ≈ A2 Q4 (small KOLF repo files and the viewer matrix)
   - A3 Q4 (escalate A on pluripotency markers on 10/22): endorsed from the metric side, because A's only above-floor scenario is a lineage match.
8. **Record the correction to A2 U8** (§3, item 1).
