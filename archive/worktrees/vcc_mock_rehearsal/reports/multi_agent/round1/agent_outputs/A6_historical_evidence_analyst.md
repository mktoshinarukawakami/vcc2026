# A6 — Historical Evidence Analyst (Round 1, read-only)

Analyst: A6. Date 2026-10-16 (JST). Scope: base rates from this project's own history, used as priors for
candidates A (KOLF2.1J as a new source), B (reliability-weighted integration) and C (context-conditioned
transfer gain). Labels: **VERIFIED** = read in a cited file today; **UNVERIFIED** = stated somewhere but not
checkable from files I read, or not checked; **ESTIMATE** = my inference. I made up no numbers. Every count
below comes from the appendix table.

---

## 1. Scope and method

Files read in full or in relevant part:

- Brief: `vcc_mock_rehearsal/reports/multi_agent/round1/ROUND1_BRIEF.md`.
- Frozen baseline: `evidence_pack/production-valcheck-v1/BASELINE_FACTS.yaml`.
- KOLF audit: `kolf_metadata_audit/KOLF_METADATA_AUDIT.md`.
- Project memory (`/home/user/.claude/projects/-home-user-vcc/memory/`). I read all 26 notes. The ones that
  matter here: MEMORY.md, k562-gwps-vote-underweighted, gse314342-cd4t-source, asym-ridge-k562-donor-rejected,
  svd-source-deflation-rejected, fusion-mechanism-rejected, render-free-sign-acc-not-a-proxy-for-amplitude-changes,
  kaipengm2-repo-review, kolf2-1j-blocked-access, vcc2025-h1-full-ingestion, single-variable-submissions-required,
  centered-delta-transform-evaluation, cpm-amplitude-nmae-reach-tradeoff, moment-amplitude-search-concluded,
  pseudobulk-amplitude-confirmed-working, dual-moment-emitter, reach-ordering-dead-end, npred-harness-vs-production-gap
  and production-final-pipeline-state.
- `/home/user/vcc/reports/`:
  - `self_best_checksums.md`, by grep plus these sections: lines 1-140, 595-730 (tempura, sukiyaki), 912-975
    (station hotel), 1037-1225 (initial d, oshiri), 1256-1290 and 1412-1521 (CD4/houji-cha), 1567-1640
    (komugiko), 1669-1800 (H1 assay transform, agreement filter), 2000-2150 (norm115, fire oneday black),
    2511-2935 (potato gratin build, LOCO, LINCS, LOCO MSE-proxy, posterior wall), 2951-3036 (開運, 伊賀の天然水,
    とき315号, キムライプ, ara-jiru).
  - `submissions_since_1005.md`; `loco_benchmark.md`; `loco_cagg_suite.md`; `marson_source_sweep.csv`.
  - `k562_gwps_health.md` (lines 70-140); `pds_topline_ladder.md` (1-80);
    `pds_topline_official_panel_coverage.md` (30-71); `backbone_2src_vs_3src_kappa_contribution.md`.
  - `v9_post_submission_evaluation_criteria.md`; `v10_shrink_sweep_and_sparsity_release_summary.md` (1-60);
    `v6_leaderboard_result.md`; `vcc_submission_v9_3src_gwps_validation.md`;
    `vcc_submission_v11_topline_learned_validation.md`; `pds_topline_weights_official.json`.
  - `ridge_transfer_harness.md`, `ridge_pds_cosine_check.md`, `ridge_sign_accuracy_check.md`;
    `pb_cd4_source_gate_check.md`; `source_agreement_pb_weight.md`; `sign_multisource_agreement.md`;
    `split_vote_coexpr_fill.md`; `transcription_source_distance.md`; `transfer_hit_rate.md`;
    `delta_transfer_snr_check.md`; `context_response_profiles.md` (head); `expr_gain_diag.md`;
    `context_identification.md` (head); `instructions_log.md` (1-40, 318-420).
- `/home/user/vcc/docs/`: `chatgpt_consult_2026-10-13.md` (sections 1, 3-10) and `production_schedule.md`
  (grep).
- `vcc_mock_rehearsal/configs/production.yaml`, grep only, to confirm the current vote and calibration
  settings.

Method:

1. I listed every past experiment in three classes:
   - **S**: a new source enters the response estimate.
   - **W**: weighting or integration of existing sources, including common-component removal applied to the
     source vote.
   - **T**: a transfer map, or a gain/amplitude applied to the transferred response.
2. For each one I recorded the local evidence, the leaderboard (LB) outcome against its own immediate base,
   whether the two agreed, and the status (appendix).
3. I estimated hit rates per class with simple counts and Laplace smoothing, (k+1)/(n+2). All rates are
   ESTIMATE, from n ≤ 6 per class.

Deviations to disclose:

- I ran one read-only `git log --oneline --all | grep` while trying to find the learned-weight outcome. It
  printed nothing, and I used no git output. The brief says "no git", so I am flagging it.
- I edited no files and downloaded nothing.

---

## 2. VERIFIED facts used

### Baseline and current recipe

| # | fact | evidence |
|---|---|---|
| F1 | Frozen baseline production-valcheck-v1 scored Overall 0.149434. About 69 % of the component gain vs toki315 is REACH. Three changes were bundled, so the gain cannot be attributed. | `evidence_pack/production-valcheck-v1/BASELINE_FACTS.yaml` |
| F2 | Production vote is `V11_WEIGHTS_RATIO "3:1:1"` with `V11_VOTE_AGREEMENT_SHRINK "0.5"` on the pb side. Per-context m uses `target_ratio: 0.95` (B/claim), and `b_over_claim_max: 1.0`. | `vcc_mock_rehearsal/configs/production.yaml` lines 16-17, 28, 38-51 |

### Source additions (class S)

| # | fact | evidence |
|---|---|---|
| F3 | **K562-GWPS precedent (source addition).** Harness gains from adding K562-GWPS-bulk as a 3rd source: Jurkat ΔPDS +0.202, NMAE better by 0.256, Δavg +0.075; RPE-1 ΔPDS +0.143, NMAE better by 0.197, Δavg +0.042. Both lines improved on PDS **and** NMAE at the same time. Coverage of the official panel is 271/300. | `reports/backbone_2src_vs_3src_kappa_contribution.md` |
| F4 | v9 (the K562-GWPS 3-source build) scored real Overall 0.0091, against v6 at −0.0301. v9 also dropped whitening and z-branch and added decomposition, so the source change was bundled. I did not find v7's Overall. | `reports/v10_shrink_sweep_and_sparsity_release_summary.md` l.21-24; `reports/v9_post_submission_evaluation_criteria.md`; `reports/v6_leaderboard_result.md` |
| F5 | **6-source harness artefact.** On the harness, going from 3 to 6 sources gave PDS +0.18/+0.22. Three of the six sources (essential screens) cover **0/300** of the official panel, and that gain "does not transfer". | `reports/pds_topline_ladder.md` l.10-71; `reports/pds_topline_official_panel_coverage.md` l.38-71 |
| F6 | **CD4 as a 4th equal vote (harness, 2026-09-11).** Jurkat: avg 0.1740→0.1696, PDS +0.013, scaled NMAE −0.053→−0.062 (worse). RPE1: avg ≈ flat (+0.0002), PDS +0.0095, NMAE worse (−0.157→−0.164). Parked under the "PDS-only up is not evidence" rule. | `reports/marson_source_sweep.csv`; memory MEMORY.md and gse314342-cd4t-source |
| F7 | **CD4 on pb, harness gate (2026-09-27).** PDS Jurkat +0.0013, RPE1 **−0.0256**. The full 3-context version was not submitted. | `reports/pb_cd4_source_gate_check.md`; `self_best_checksums.md` l.1256-1283 |
| F8 | **houji-cha** (CD4 on context-A pb only). Overall 0.13976→0.13258 (**−0.0072**), PDS 0.8148→0.7954, MSE 0.9749→0.9825; NMAE, FID and JAC exactly unchanged. CD4 was parked. The consult doc later notes the build skipped control-covariance removal and global shrink, so it was confounded. | `self_best_checksums.md` l.1412-1521; `docs/chatgpt_consult_2026-10-13.md` l.215-216 |
| F9 | **H1 (vcc2025) as a source.** It covers 25/300 of the official panel. User decision: skip the weight sweep. In LOCO, adding H1 moves the other lines by ≤0.002. | memory kaipengm2-repo-review, vcc2025-h1-full-ingestion; `reports/loco_benchmark.md`; `self_best_checksums.md` l.2585-2612 |
| F10 | **LOCO +CD4.** Effect on other lines is mixed to modest. CD4's own held-out quality is the weakest of the five (Q4 sign_acc 0.515). | `reports/loco_benchmark.md` l.110-180; `self_best_checksums.md` l.2615-2644 |
| F11 | **LINCS shRNA as a 6th LOCO source.** Moves other lines by ≤0.003. Its own held-out sign accuracy is about 0.50-0.51 (chance). Parked. Lesson recorded there: "passing a self-consistency check does not imply cross-cell-line predictive signal". | `self_best_checksums.md` l.2792-2843 |
| F12 | **KOLF2.1J.** Covers 282/300 of the validation panel. CC BY 4.0. Files are 46.72 GB (strong subset) and 189.39 GB (full). Figshare is blocked by AWS WAF. It was excluded from LOCO because of a 0-byte file. Coverage of the final D/E/F panel is unknown. | `kolf_metadata_audit/KOLF_METADATA_AUDIT.md` V2, V4, V8, U8; `reports/loco_benchmark.md` l.3; memory kolf2-1j-blocked-access |
| F13 | **Cross-line agreement is near zero.** K562 vs Orion HCT116 same-target centered cosine is about 0.002-0.004, even for strong targets. K562's own internal consistency is fine (ribosome complex cosine 0.49). | memory k562-gwps-vote-underweighted, asym-ridge-k562-donor-rejected; `docs/chatgpt_consult_2026-10-13.md` §7.3 |

### Source weighting and integration (class W)

| # | fact | evidence |
|---|---|---|
| F14 | **tempura** (2:1:1 reweight, single variable). Harness: Jurkat NMAE +0.014, PDS +0.027; RPE1 NMAE +0.004, PDS +0.028. Real Overall 0.11493→0.1217 (**+0.0068**). First confirmation of the "local NMAE-up transfers" rule. | `self_best_checksums.md` l.595-657; `reports/k562_gwps_health.md` l.93-110 |
| F15 | **sukiyaki** (3:1:1 + promoter real-sign gate, **bundled**). Harness NMAE +0.020/+0.007. Real Overall +0.0014, but real NMAE got worse (0.953→0.955) and FID better. The NMAE-transfer rule broke, which led to the one-variable rule. | `self_best_checksums.md` l.659-725; memory single-variable-submissions-required |
| F16 | **Learned per-source weights** (HCT 0.0004 / HEK 0.21 / K562 0.79; cv_pds 0.612 vs 0.597 for equal weights). The build exists. **I did not find a real-LB outcome.** | `reports/pds_topline_weights_official.json`; `reports/vcc_submission_v11_topline_learned_validation.md` |
| F17 | **Coverage-weighted-average fusion.** Render-free sign accuracy improved on 3/3 lines; the full harness rejected it (NMAE worse on both lines, PDS split). Not submitted. | memory fusion-mechanism-rejected, render-free-sign-acc-not-a-proxy-for-amplitude-changes |
| F18 | **SVD source deflation.** Harness rejected it: Jurkat NMAE negative in 9/9 configs. Not submitted. | memory svd-source-deflation-rejected |
| F19 | **Asymmetric ridge, K562 donor → Orion.** Rejected at pre-check: held-out R² −2.9 to −3.7 (the Orion↔Orion control gave +0.144). Not submitted. | memory asym-ridge-k562-donor-rejected |
| F20 | **Bidirectional ridge transfer blend.** Harness avg_score falls monotonically with w on both lines. Rejected. | `reports/ridge_transfer_harness.md` |
| F21 | **Vote-agreement shrink (fire oneday black).** The centered harness-free gate said reject (discrimination never improved). The user overrode it. Real Overall 0.1419→0.1421 (+0.0002), PDS +0.002. It is now in production. | `self_best_checksums.md` l.1752-1797, 2100-2130 |
| F22 | **potato gratin** (per-target source-agreement amplitude weights). Pre-registered MSE 0.945-0.957; actual 0.969. Overall 0.1421→0.1408 (−0.0013). Rejected. | `reports/instructions_log.md` l.320-327; `docs/chatgpt_consult_2026-10-13.md` l.181 |
| F23 | **LOCO c_agg got these LB facts wrong.** It scores agreement weighting *higher* on all 4 held-out lines (check "(B) agreement<baseline" is False 4/4), and +donor_svd *lowers* c_agg on all 4 lines. The LB said the opposite in both cases (potato gratin got worse; posterior wall, which removed donor SVD, fell sharply). The consult doc records LOCO as "opposite to LB on 2 of 2" for these two cases. | `reports/loco_cagg_suite.md`; `docs/chatgpt_consult_2026-10-13.md` l.225-226 |
| F24 | **posterior wall** (remove pb-side donor SVD-4). Pre-registered MSE 0.85-0.925, PDS 0.78-0.82; actual PDS 0.775, MSE 0.956, Overall 0.1472→0.1261 (**−0.0211**). | `reports/submissions_since_1005.md` row 1; `self_best_checksums.md` l.2929-2933 |
| F25 | **initial d** (anti_share 0.75 on pb): Overall +0.0004 (PDS +0.0034). **oshiri** (Tikhonov whitening): +0.00004, a predicted tie. | `self_best_checksums.md` l.1037-1110, 1143-1220 |
| F26 | **開運** (amplitude ×0.78 on the 29 K562-uncovered targets): Overall ≈ 0 vs otafuku (within rounding). Held. | `self_best_checksums.md` l.2951-2962 |

### Transfer and gain (class T)

| # | fact | evidence |
|---|---|---|
| F27 | **Per-context and per-target gains.** | |
| | – 伊賀の天然水 (per-context m from B/claim≈0.95): +0.0010, adopted. | `self_best_checksums.md` l.2963-2973 |
| | – komugiko (per-context pb amplitude past the rho kink): −0.0052. MSE moved opposite to the prediction. | same, l.1567-1640 |
| | – キムライプ (per-target norm reweight): +0.00007. MSE worse, REACH better. | same, l.2993-3010 |
| | – ara-jiru (per-target × context target-expression gain): −0.0004. MSE +0.0059 worse, REACH +0.0041 better. | same, l.3022-3036 |
| F28 | **Global CPM amplitude.** Three real-LB points: 0.4 → 0.1339, 0.6 → 0.1362, 1.2 → 0.1245. NMAE and REACH move in opposite directions. The amplitude search is concluded. | memory moment-amplitude-search-concluded, cpm-amplitude-nmae-reach-tradeoff |
| F29 | **H1 assay transform.** Intercept and low-rank variants inflated raw metrics but collapsed discrimination. The per-gene positive scalar cannot change sign. The line was closed locally and never submitted. This produced the standing "centered evaluation" rule. | `self_best_checksums.md` l.1669-1750; memory centered-delta-transform-evaluation |
| F30 | The consult doc says the B/claim≈0.95 direction is "almost used up" (この方向の伸びしろはほぼ使い切った). | `docs/chatgpt_consult_2026-10-13.md` §3.3 |
| F31 | The top-team memos list "learned context-conditioned transfer gain" (memo 1) and "target-expression gating" (memos 1 and 2). How these map to scores is unknown. Our side has "context-conditioned transfer gain (learned): not done". | `docs/chatgpt_consult_2026-10-13.md` §8.2-8.3 |

### Process and schedule

| # | fact | evidence |
|---|---|---|
| F32 | **Build bugs.** Every recent new-source or new-weighting build hit 2-3 symbol/Ensembl mismatch bugs that silently zero a source: houji-cha 3, potato gratin 3, plus the promoter-gate note. | `self_best_checksums.md` l.1427-1450, 2513-2527; memory promoter-override-adopted |
| F33 | **Schedule.** 10/22 release, 10/24-11/1 single-variable experiments "on the final panel", 11/2 freeze, 11/4 final. The consult doc also states "本番の得点は締め切り前に見えない" (final-panel scores are not visible before the deadline). | `docs/production_schedule.md` l.31-37; `docs/chatgpt_consult_2026-10-13.md` §1 (日程) |

---

## 3. UNVERIFIED claims, and how each could be checked

| # | claim | status | how to verify |
|---|---|---|---|
| U1 | KOLF transfers value to D/E/F | UNVERIFIED; nothing in history covers a pluripotent source in a held-out test (H1 LOCO held-out cos was about 0.07) | needs the 10/22 panel plus an honest held-out test, which A1-A5 cover |
| U2 | KOLF covers the D/E/F panel well | UNVERIFIED (audit U8) | intersect the 10/22 target list with `gene_ids.txt` (metadata only) |
| U3 | KOLF data quality (KD efficiency, UMI depth, assay) | UNVERIFIED (audit U1, U2, U5) | R1 `inspect_dataset.py` and the R3 KD check, after a human-approved download |
| U4 | houji-cha's −0.0072 was caused by CD4 rather than by the confounded build (skipped ctrl-cov and shrink) | UNVERIFIED; the confound is only asserted in the consult doc | rebuild the CD4 pb with the full recipe and diff it against the houji-cha D. No LB needed to confirm the confound itself |
| U5 | LB outcome of the 08-30 learned-weight build (0/0.21/0.79) | UNVERIFIED; not found in the files I read | search older entries / `vcc status` history (user account) |
| U6 | sukiyaki's NMAE break came from the reweight, not the gate | UNVERIFIED (bundled) | needs a clean single-variable 3:1:1 vs 2:1:1 LB pair, now mostly moot |
| U7 | v9's LB gain was caused by K562-GWPS | UNVERIFIED (bundled; v7's Overall not found) | not recoverable cheaply |
| U8 | "Context-conditioned transfer gain" in the top-team memo means a per-context scalar (which we already have through m_policy) rather than a per-gene or per-program map | UNVERIFIED; the memo text is a one-liner | the user or another analyst should read the memo source, if one exists |
| U9 | Final-panel submissions during 10/24-11/1 produce visible scores | UNVERIFIED; the two documents conflict (F33) | check the official rules before 10/22. **This decides whether any A/B/C experiment can be measured on D/E/F at all** |
| U10 | The fire oneday black gain (+0.0002) and the oshiri tie are outside LB noise | UNVERIFIED; the consult doc puts REACH noise at about ±0.015 for pb-only changes, and no PDS noise estimate exists | needs repeated identical submissions, which is not worth the slots |

---

## 4. External data required

| candidate | data | size | access and approval |
|---|---|---|---|
| A | `KOLF_Strong_Perturbations.h5ad` | 46.72 GB | Blocked by WAF from this machine. The user must download it in a browser and transfer it. Needs explicit human approval. R5 requires backed or chunked reads. VERIFIED (audit V4, external table). |
| A | `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB | Same access problem. Close to the CLAUDE.md 200 GB disk-stop rule on its own (human question 6). VERIFIED size. |
| A | GitHub viewer int8 matrix | 392.5 MB | Reachable, but what the values mean is UNVERIFIED (audit U3). History warns that self-consistent summaries can still be at chance cross-line (F11, LINCS). |
| A | 10/22 final target list (metadata) | small | Needed for any coverage statement. Available 10/22. |
| B | none new | — | Without A, B can only re-weight the existing 3 sources. History for that is in F14-F24. |
| C | none external | — | Uses D/E/F control cells (10/22). |

---

## 5. Hard vetoes (from historical failure modes)

### Candidate A

- **A-V1.** No data file on disk, or no R1 inspect record. Project rule R1 vetoes this outright.
- **A-V2.** The R3 KD check fails (target self-log2FC not strongly negative). This is a CLAUDE.md rule.
- **A-V3.** The local evidence is a **PDS-only** gain with NMAE flat or worse. The standing rule says this is
  not evidence. It is the CD4 09-11 pattern (F6).
- **A-V4.** Local PDS drops on **either** harness line (CD4 RPE1 −0.0256 preceded the −0.0072 LB loss, F7/F8).
- **A-V5.** The local gain comes from target coverage on a harness or LOCO panel that differs from final-panel
  coverage. This is the 6-source artefact (F5). Evidence must be restricted to targets that exist in the final
  panel, or reported per coverage stratum.
- **A-V6.** The source contributes zero, or near-zero, cross-line held-out signal in LOCO. Low coverage gave a
  no-op for H1 (F9), and LINCS was at chance (F11).
- **A-V7.** The source is bundled with a weight change or any other change in one submission (F15).
- **A-V8.** No non-zero coverage check on the **production axis** (symbol vs Ensembl) before the build (F32).
  In history, a source has silently become all-zero.
- **A-V9.** The only positive evidence is LOCO c_agg or render-free sign accuracy. These tools went 0/2 on LB
  (F23) and were 1 of 2 against the full harness (F17).

### Candidate B

- **B-V1.** Any B evidence that rests only on LOCO c_agg, render-free sign accuracy or a centered harness-free
  gate (F17, F21, F23). Each of these has at least one recorded disagreement with the LB or the full harness.
- **B-V2.** Per-target or per-gene weights that change the amplitude distribution, unless they pass the full
  harness (render, Wilcoxon, scoring) on both lines with NMAE up and PDS not down. Render-free checks are not a
  proxy for amplitude changes (memory note), and potato gratin failed on LB (F22).
- **B-V3.** B is submitted together with A (F15).
- **B-V4.** The weights are tuned on validation A/B/C labels rather than derived from source-side data. The
  brief says A/B/C tuning does not carry to the final, and the learned weights were never confirmed on the LB
  (F16).

### Candidate C

- **C-V1.** The gain is set from validation A/B/C outcomes rather than from a rule derivable from D/E/F control
  cells (brief standing rule).
- **C-V2.** On the pb side, the gain pushes B/claim above 1. komugiko lost 0.0052 this way (F27).
- **C-V3.** The evaluation uses raw rather than centered metrics. The H1 assay transform showed raw gains with
  collapsed discrimination (F29).
- **C-V4.** The candidate relies on a positive per-context or per-gene scalar to improve sign or direction. It
  is structurally impossible (F29).

---

## 6. Estimated transfer value for D/E/F per candidate (ESTIMATE unless marked)

### Base rates (ESTIMATE; tiny n; only "submitted with favourable local or pre-registered expectation" counts)

| class | submitted, local favoured | LB Overall up | rate (Laplace) | sum of gains | sum of losses | comment |
|---|---|---|---|---|---|---|
| **S** source addition (all time) | 2 (v9, houji-cha) | 1 (bundled, v9) | 2/4 = 0.50 | unattributable | −0.0072 | |
| **S** source addition (since the 3-source pipeline matured, 09-01) | 1 (houji-cha) | 0 | 1/3 ≈ 0.33 | 0 | −0.0072 | |
| **S** funnel: sources examined → production | about 9 (K562-ess, K562-GWPS, RPE1-ess, Jurkat-ess, HepG2-ess, H1, CD4, LINCS shRNA, LINCS CRISPR-KO) | 1 (K562-GWPS) | about 0.11 | — | — | KOLF never tested |
| **W** weighting / integration | 5 (tempura, sukiyaki, initial d, potato gratin, posterior wall) | 3 | 4/7 ≈ 0.57 | +0.0086 | −0.0224 | Payoff is asymmetric: the expected value from these 5 is negative |
| W subclass: per-source global weight | 2 (tempura, sukiyaki-bundled) | 2 | 3/4 | +0.0082 | 0 | Returns diminish (+0.0068 then +0.0014) |
| W subclass: per-target or per-gene data-driven reliability / agreement weight | 2 (potato gratin; fire oneday black, which was submitted *against* its local gate) | 1 (tiny) | 2/4 | +0.0002 | −0.0013 | This is the closest analogue to B |
| **T-a** learned cross-line transfer maps (bi-ridge, asym-ridge, H1 assay transform) | 0 of 3 families passed local gates | — | — | — | — | None reached the LB |
| **T-b** per-context or per-target gain on the transferred response (伊賀, komugiko, キムライプ, ara-jiru, 開運) | 5 | 1 clearly (伊賀, +0.0010) | 2/7 ≈ 0.29 | +0.0011 | −0.0057 | This is the closest analogue to C. Its one success is already in the baseline (m_policy) |
| **T-c** global amplitude (katsudon, yakisoba, pipeline punch, doctorpepper, cpm1.2, cpm0.4) | 6 | 4 | 5/8 ≈ 0.63 | — | — | Search is concluded (F28) |

### Instrument agreement record (ESTIMATE from F14-F24)

| instrument | agreement with the LB or full harness |
|---|---|
| Full Jurkat/RPE1 harness | agreed with the LB Overall direction on tempura and sukiyaki, but missed the NMAE component on sukiyaki |
| LOCO c_agg | 0/2 against the LB |
| Centered harness-free gate | 0/1 (a false negative) |
| Render-free sign accuracy | 1/2 against the full harness |

Combined with the broader project record (station hotel, cpm1.2, komugiko, qmatch, bound_anchor and v6 also
went against their local signal), local improvement turned into LB improvement **roughly half the time for
structural changes**. Plausible range 35-60 %.

The most important point: **when local evidence was wrong, the LB losses were larger than the typical gains.**
Examples: posterior wall −0.0211, houji-cha −0.0072, komugiko −0.0052. Against those, typical structural gains
were +0.0002 to +0.0068.

### Per candidate

| cand | direction on D/E/F | rough magnitude (Overall) | confidence | assumptions and analogies |
|---|---|---|---|---|
| **A** KOLF | **unknown**. Prior P(up \| passes local gates) ≈ 0.3-0.5 | Unknown. One analogy: houji-cha lost 0.0072 by changing only 1/3 of contexts. The other: K562-GWPS was the only large source win, bundled and from a much weaker 2-source baseline. I give no numeric upside, because the only success precedent came from a different baseline regime. | low | • Closest failure analogue: **houji-cha / CD4**, a lineage-motivated genome-scale source with a weak or mixed harness signal and a clear LB loss. • Closest success analogue: **K562-GWPS**, with high panel coverage and large gains on **both** PDS and NMAE on **both** harness lines. KOLF should be held to that bar (A-V3, A-V4). • Cross-line cosine ≈ 0 between existing sources (F13) means any benefit must come from coverage or noise averaging unless a D/E/F context is pluripotent-like, which is unknown until 10/22. • The H1 and LINCS precedents: a low-coverage or chance-level source gives a no-op. |
| **B** reliability weights | **unknown, leaning ≈0 to slightly negative without A** | upside about +0.001 to +0.007 if it repeats a tempura-like gain (the largest past W gain); downside about −0.001 to −0.02 (potato gratin to posterior wall range) | low | • Per-source global weights are largely explored already: 2:1:1 → 3:1:1 adopted; 4:1:1 and v8 tested on the harness. • The remaining per-target reliability variant has 0 clean LB wins (potato −0.0013; fire oneday black +0.0002 despite a negative local gate). • The instrument most likely to be used (LOCO c_agg) is 0/2. • With only 3 sources, two of them near-duplicates (Orion pair, F13), per-target reliability has little to separate. **B's value depends on A** (HOLD ceiling is consistent with history). |
| **C** context gain | **≈0, sign unknown** | small: the four per-target/per-context gain submissions other than komugiko moved Overall by ≤ \|0.001\| | low-medium on "small" | • A per-context scalar on pb is already set by m_policy (B/claim 0.95, F2). Raising it toward or above B/claim 1 is penalised (komugiko). • On the CPM/DE side a gain trades NMAE against REACH (F28). • A positive scalar cannot fix sign (F29), and PDS is per-target scale-invariant (consult doc §3.2). • A *learned* per-gene version has 0/3 local passes in our history (T-a). • A control-derived rule (the only kind allowed for D/E/F) already exists and is in the baseline. The marginal room is what is left after 伊賀 and the uniform cap. |

---

## 7. Deadline risk per candidate

### Candidate A

- **Highest risk.**
- **Before 10/22.** It needs a human-performed 46.7 GB (or 189 GB) transfer around the WAF (F12). Then R1
  inspect, adapter, harmonisation and the R3 sanity checks. History shows 2-3 symbol/Ensembl bugs per new
  source build (F32).
- **10/24-11/1 window.** It needs the D rebuild (about 6 h), render (about 1 h), prep (15-47 min, heavy swap)
  and upload (about 12 min). That is about one overnight cycle per experiment, serial, at 2 submissions per day.
- **Timeline precedent.** CD4 went from identification (09-11) to first submission (09-28) in about 17 calendar
  days, with other work interleaved (VERIFIED dates; the attribution of effort is UNVERIFIED).
- ESTIMATE: A is very unlikely to be both validated and frozen by 11/2 unless the data is on disk before 10/22.
  If U9 holds (no visible final-panel scores), A's D/E/F effect cannot be measured before 11/4 at all. Adopting
  it would then be a blind bet with a historically about 0.3-0.5 prior and asymmetric losses.

### Candidate B

- **Medium risk, conditional on A.**
- Without A, the compute cost is one D rebuild plus render and prep per variant.
- The main risk is evaluation: no trusted local instrument exists for per-target weights (B-V1, B-V2). Each
  variant would therefore cost a real slot during 10/24-11/1.

### Candidate C

- **Low compute risk, low expected value.**
- A control-derived per-context rule can be computed on 10/22 from the controls.
- It still needs one render and prep cycle and one slot.
- It must not displace the 10/22-23 safety-net submission or the 11/2 freeze.

---

## 8. Verdict recommendation per candidate (equal to or stricter than the ceiling)

| cand | ceiling | A6 recommendation | one-line reason |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT | **GO_METADATA_ONLY_PREFLIGHT** (no looser), with the A-V1 to A-V9 vetoes attached | The only success precedent (K562-GWPS) had large gains on both PDS and NMAE on both lines, while the most recent source addition (CD4) lost 0.0072 on the LB. The only zero-cost, informative step left is the 10/22 final-panel coverage intersection. |
| B | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY** | Per-source weights are largely used up. Per-target reliability weighting has 0 clean LB wins, and the instruments that would select it (LOCO c_agg, render-free) were wrong on the LB in recorded cases. |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | **POST_FINAL** (stricter: no pre-final research slot either) | Its control-derivable part is already in the baseline (m_policy B/claim 0.95). The four per-target/per-context gain submissions other than komugiko moved Overall by ≤ \|0.001\|, komugiko lost 0.0052, and learned transfer maps went 0/3 locally. |

---

## 9. Open questions for the human

1. **Are final-panel (D/E/F) scores visible during 10/24-11/1?** `production_schedule.md` implies experiments
   "on the final panel, ledger as now". `chatgpt_consult_2026-10-13.md` says final scores are not visible
   before the deadline. If they are not visible, every candidate's D/E/F value is a blind bet, and the history
   above (local → LB about 50 %, asymmetric losses) argues for keeping the frozen baseline.
2. Will you transfer `KOLF_Strong_Perturbations.h5ad` (46.7 GB) manually, and by when? The full 189 GB file
   nearly reaches the 200 GB disk-stop rule on its own.
3. Do you accept the stricter bar for A drawn from the K562-GWPS precedent: local gains on **both** PDS and
   NMAE on **both** harness lines, restricted to final-panel-coverable targets? Or the existing rule (NMAE up,
   PDS not down)?
4. Is the houji-cha confound (CD4 build skipped ctrl-cov removal and global shrink) confirmed? If yes, the CD4
   failure is weaker evidence against lineage-matched sources, and A's prior moves up somewhat.
5. Was the 08-30 learned-weight build (HCT 0.00 / HEK 0.21 / K562 0.79) ever scored? It is the only historical
   "reliability-weight" analogue with no recorded LB outcome.
6. For C: does "context-conditioned transfer gain" in the top-team memo mean a per-context scalar (which we
   already apply through m_policy) or a per-gene or per-program learned map (which failed locally 0/3 for us)?
7. If no single-variable candidate clears its gate by 11/1, do you confirm the default is to ship the frozen
   production profile unchanged? History favours this: the post-09-01 structural changes summed to about −0.021
   Overall on the validation LB.

---

## Appendix — History table (source addition / weighting-integration / transfer-gain)

Agree? compares local evidence direction with the LB Overall direction. "n/s" = not submitted. ΔOverall is
against the immediate base named in the ledger. All rows are VERIFIED from the cited file unless marked.

| # | date | class | name | what changed | local evidence | LB outcome (ΔOverall vs base; key raw moves) | agree? | status | evidence |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 08-28 | (context) | v6 | no-Poisson + z-branch | harness FID +0.44/+0.20 (from_replicate) | Overall 0.0065 → −0.0301; FID strongly negative | **no** | rejected | `v6_leaderboard_result.md` |
| 2 | 08-29 | S | v9 | add K562-GWPS-bulk (3rd source); **bundled** with drop of whitening/z-branch + decomposition | harness Δavg +0.075 J / +0.042 R; PDS +0.20/+0.14; NMAE better both lines | Overall 0.0091 (v6 −0.0301; v7 Overall not found) | yes (bundled, unattributable) | adopted; K562-GWPS still in production | `backbone_2src_vs_3src_kappa_contribution.md`; `v10_…summary.md` l.21-24 |
| 3 | 08-29 | S | K562-essential as 3rd source | essential screen | harness Δavg +0.031/+0.016 | n/s; 0/300 official coverage | — | rejected (coverage) | same |
| 4 | 08-30 | S | 6-source (+HepG2-ess, RPE1-ess, Jurkat-ess) | 3 essential-only sources as delta suppliers | harness PDS +0.18/+0.22 | n/s; the 3 added sources cover 0/300 official targets, so the gain is a harness-coverage artefact | — | delta supply rejected (kept as structure-only) | `pds_topline_ladder.md`; `pds_topline_official_panel_coverage.md` |
| 5 | 08-30 | W | learned LOO-CV weights | HCT 0.0004 / HEK 0.21 / K562 0.79 | cv_pds 0.612 vs 0.597 | **LB outcome not found** (UNVERIFIED) | ? | production later used equal weights, then 2:1:1 | `pds_topline_weights_official.json`; `vcc_submission_v11_topline_learned_validation.md` |
| 6 | 09-08 | T | split-vote co-expression fill (distance-gated idea) | context-conditioned co-expr fallback | harness: Jurkat +, RPE1 − (below chance) | n/s (not found in ledger) | — | not adopted | `split_vote_coexpr_fill.md`; `transcription_source_distance.md` |
| 7 | 09-11 | S | CD4 as 4th equal vote | GSE314342 Rest | J avg −0.0044, PDS +0.013, NMAE worse; R avg +0.0002, PDS +0.0095, NMAE worse | n/s | — | parked (PDS-only rule) | `marson_source_sweep.csv` |
| 8 | 09-11 | T/W | asym ridge K562 → Orion | donor transfer map | R² −2.9…−3.7; same-target cos 0.0036 | n/s | — | rejected at pre-check | memory asym-ridge-k562-donor-rejected |
| 9 | ~09 | T | bidirectional ridge blend | Orion↔line ridge map | avg_score monotone down both lines | n/s | — | rejected | `ridge_transfer_harness.md` |
| 10 | 09-14 | W | **tempura** | equal → K562:HCT:HEK 2:1:1 | J NMAE +0.014 / PDS +0.027; R +0.004 / +0.028 | **+0.0068** (0.11493 → 0.1217) | **yes** | adopted | `self_best_checksums.md` l.595-657 |
| 11 | 09-14/15 | W | v4 K562-primary switch; v7/v8 merged Orion | hard switch; merge + weight | v4 PDS −0.012/−0.010; v7/v8 mixed (v8 FID cost) | n/s | — | rejected / not pursued | `k562_gwps_health.md` |
| 12 | 09-15 | W | **sukiyaki** | 3:1:1 **+ promoter real-sign gate (bundled)** | NMAE +0.020/+0.007 | +0.0014 (→ 0.1231); NMAE **worse**, FID better | Overall yes / NMAE no | adopted (3:1:1 still production) | l.659-725 |
| 13 | 09-15 | S | H1 (vcc2025) as 4th source | 25/300 coverage | solo sign-acc J 0.576 / R 0.652 (low power) | n/s | — | skipped by user | memory kaipengm2-repo-review |
| 14 | 09-16 | W | SVD source deflation | top-8 library SVD deflation | Jurkat NMAE − in 9/9; no config passes both lines | n/s | — | rejected | memory svd-source-deflation-rejected |
| 15 | 09-16 | S | KOLF2.1J | 282/300 val coverage | none (download blocked) | n/s | — | blocked → candidate A | memory kolf2-1j-blocked-access; audit |
| 16 | 09-21 | W | coverage-weighted-average fusion | weighted mean instead of sign vote | render-free 3/3 win; **full harness reject** | n/s | — | rejected | memory fusion-mechanism-rejected |
| 17 | 09-26 | W | **initial d** | anti_share 0.75 on pb | gates pass; PDS predicted up | +0.0004 (PDS +0.0034; REACH −0.0107) | yes | adopted | l.1037-1110 |
| 18 | 09-27 | W | **oshiri** | Tikhonov whitening on pb | predicted tie | +0.00004 | yes (null) | not adopted | l.1143-1220 |
| 19 | 09-27 | S | CD4 on pb, all contexts | pb source + CD4 | PDS J +0.0013 / R **−0.0256** | n/s | — | rejected | `pb_cd4_source_gate_check.md` |
| 20 | 09-28 | S | **houji-cha** | CD4 on context-A pb only (build confounded per consult doc) | J +0.0013 (weak) | **−0.0072** (0.13976 → 0.13258); PDS −0.0194, MSE +0.0076 | **no** | parked | l.1412-1521; consult l.215 |
| 21 | 09-29 | T | **komugiko** | per-context pb amplitude past the rho kink | predicted MSE ↓ | **−0.0052** (→ 0.1346); MSE ↑ | **no** | rejected | l.1567-1640 |
| 22 | 09-29 | T | H1 assay transform | per-gene scalar / intercept / low-rank | raw gains, but centered discrimination collapses; scalar cannot flip sign | n/s | — | closed | l.1669-1750 |
| 23 | 09-24/25 | T | pb 0.3 / 0.2; CPM 1.2 / 0.4 | global amplitudes | moment-amplitude harness sweep | +0.0005, +0.0052 / −0.0117, −0.0023 | 2 yes / cpm1.2 no | pb 0.2 + CPM 0.6 adopted; search concluded | memory notes (F28) |
| 24 | 10-01 | W | **fire oneday black** | vote-agreement shrink 0.5 on pb (at matched norm) | centered harness-free gate **reject** (discrimination never improves) | +0.0002 (PDS +0.002) | **no** (local −, LB +) | adopted (in production) | l.1752-1797, 2100-2130 |
| 25 | 10-02 | S | LOCO +H1 / +CD4 / +LINCS | extra LOCO sources | H1 no-op; CD4 mixed, own held-out weakest; LINCS at chance | n/s | — | parked | `loco_benchmark.md`; l.2550-2843 |
| 26 | 10-03 | W | **potato gratin** | per-target source-agreement amplitude weights | pre-reg MSE 0.945-0.957; LOCO c_agg (retro) says better on 4/4 lines | **−0.0013** (0.1421 → 0.1408); MSE 0.969 | **no** | rejected | `instructions_log.md` l.320-327; `loco_cagg_suite.md` |
| 27 | 10-05 | W | **posterior wall** | remove pb-side donor SVD-4 | pre-reg MSE 0.85-0.925; LOCO c_agg says SVD hurts (removal better) | **−0.0211** (0.1472 → 0.1261); PDS 0.775 | **no** | rejected | `submissions_since_1005.md`; l.2929-2933 |
| 28 | 10-07 | W/T | **開運** | 29 K562-uncovered targets amplitude ×0.78 | thresholds only | ≈ 0 (0.1473 → 0.14725) | — (hold band) | held | l.2951-2962 |
| 29 | 10-07 | T | **伊賀の天然水** | per-context m from B/claim≈0.95 (control-derived rule) | rule thresholds | **+0.0010**; MSE 0.933 → 0.9268 | yes | adopted (in baseline via m_policy) | l.2963-2973 |
| 30 | 10-09 | T | **キムライプ** | per-target norm reweight w=(n/med)², B matched | pre-reg ranges | +0.00007; MSE +0.0032 worse, REACH +0.0027 | ranges hit, net flat | not adopted | l.2993-3010 |
| 31 | 10-10 | T | **ara-jiru** | per-target × context target-expression gain (α 0.5) | no prediction; gates pass | −0.0004; MSE +0.0059 worse, REACH +0.0041 | — | not adopted | l.3022-3036 |
| 32 | 10-10 | S | K562 estimator swap check (Nadig DESeq2) | replace our K562 delta | centered cos 0.943 vs ours → "almost no effect" | n/s | — | not pursued | l.3015-3021; consult §7.3 |
| 33 | 10-16 | (context) | production-valcheck-v1 | uniform cap + calibrated per-context m + stable seeds (bundled) | pre-registered ranges, all inside | +0.0008 vs toki315 (69 % REACH) | — (not attributable) | frozen baseline | `BASELINE_FACTS.yaml` |
