# A3 "Transfer Biologist": Round 1 analyst report (read-only, independent)

Date: 2026-10-16. Output file: this one only. No downloads, no code, no builds, no git, no existing file edited.

Labels used on every claim:
- **VERIFIED**: I read it today in the cited file, or it is plain arithmetic on verified numbers.
- **UNVERIFIED**: nobody here has checked it (this includes every KOLF claim that needs the data or the paper).
- **ESTIMATE**: my own biological or statistical reasoning. When it rests on outside literature rather than project files, it is marked "general knowledge".

---

## 1. Scope and method

**What I read**
- Round brief: `reports/multi_agent/round1/ROUND1_BRIEF.md` (L1-65).
- KOLF audit:
  - `kolf_metadata_audit/KOLF_METADATA_AUDIT.md` (L1-50) and `coverage_validation_panel.json`.
  - In `raw_metadata/`: `figshare_article_27261219.json` (description and file list), `github_README.md`, `github_repo_tree.json` (115 paths), `github_docs_data_panel_all_meta.json` (keys and first genes), `github_docs_data_perts_index.json` (keys) and `github_gene_ids.txt` (head).
- Baseline evidence pack (`evidence_pack/production-valcheck-v1/`): `BASELINE_FACTS.yaml`, `README.md`, `result/leaderboard_status_raw.json` and `calibration/calibration_D.result.json`.
- Project docs under `/home/user/vcc/`:
  - `docs/chatgpt_consult_2026-10-13.md` (all 355 lines), `docs/current_base_recipe.md` and `docs/production_schedule.md`.
  - `docs/dataset_notes/kolf2_1j.md`, `docs/dataset_notes/marson_cd4t.md` (L45-90), plus a grep of the orion, replogle, vcc2025 and nadig notes.
  - `CLAUDE.md` and `configs/cell_lines.yaml`.
- Reports under `/home/user/vcc/reports/`: `loco_benchmark.md`, `loco_cagg_suite.md`, `loco_mse_proxy.md`, `context_identification.md`, `context_response_profiles.md`, `p53_gating_experiment.md`, `p53_targets_in_panel.md`, `transfer_hit_rate.md`, `delta_transfer_snr_check.md`, `h1_sign_acc_check.md`, `h1_harness_validation.md`, `h1_transfer_verification_recovered.md`, `pb_cd4_source_gate_check.md`, `marson_source_sweep.csv`, `expr_gain_diag.md` and `submissions_since_1005.md`.
- Memory notes (`/home/user/.claude/projects/-home-user-vcc/memory/`): `MEMORY.md`, kolf2-1j-blocked-access, gse314342-cd4t-source, asym-ridge-k562-donor-rejected, vcc2025-h1-full-ingestion, k562-gwps-vote-underweighted, kaipengm2-repo-review, svd-source-deflation-rejected, centered-delta-transform-evaluation, promoter-neighbour-corepression, npred-harness-vs-production-gap, reach-ordering-dead-end and production-final-pipeline-state.
- Production code, read-only (`/home/user/vcc_mock_rehearsal/`): `configs/production.yaml`, `src/vcc2026/production/preflight.py` L25-45, `src/vcc2026/qc/checks.py` L55-110, and a grep of `scripts/build_vcc_submission_v11_topline.py`.

**Light read-only commands I ran**
- Printed the 300 validation targets from `/home/user/vcc/data/external/vcc_2026_controls/pert_counts.csv` and read `manifest.json`.
- Ran two regex counts over the target symbols.
- Ran `df -h` and `free -g`.
- Read `git log` (commit messages only).

**Method**
1. Extract what the project's own cross-line evidence (LOCO, harness, LB ledger, H1/CD4 trials) says about which parts of a CRISPRi response transfer between cell lines.
2. Classify the validation panel's targets into lineage-general versus lineage-specific response classes, using general biology.
3. Map candidates A, B and C onto (1) and (2), and list the gates that can be checked before any heavy step.

**Disagreements with the Coordinator's reading**
- **Candidate A:** "additional source" covers two uses with different biological priors, and they should be separated. One is a *coverage filler* for targets that K562-GWPS lacks. The other is a *co-equal vote* on every covered target.
- **Candidate C:** production already applies a control-derived, per-context gain: the B/claim-calibrated `m` (VERIFIED, V3 below). So "context-conditioned gain" must mean something other than a uniform pseudobulk scalar, or it is a no-op.

---

## 2. VERIFIED facts used

### Baseline, scoring, production

| # | fact | evidence |
|---|---|---|
| V1 | Baseline Overall 0.149434. Raw scores: PDS 0.818242, MSE 0.919140, NMAE 0.953395, FID 0.504858, REACH 0.136674, JAC 0.030873. | `evidence_pack/production-valcheck-v1/BASELINE_FACTS.yaml` |
| V2 | The leaderboard status returns only aggregate metrics across the 3 contexts; there are no per-context fields. | `evidence_pack/.../result/leaderboard_status_raw.json` |
| V3 | Production already uses a per-context amplitude derived from controls and calibration: m = D 1.535 / E 1.591 / F 1.660. The rule is m = calibration_m·sqrt(0.95 / (B/claim)), accepted range 0.94-0.96, m_cap 1.7. | `BASELINE_FACTS.yaml` derived_m; `configs/production.yaml` render.m_policy; `calibration/calibration_D.result.json` |
| V4 | Source vote weights are K562-GWPS:HCT116:HEK293T = 3:1:1. CPM side uses pc 1e5; pseudobulk side uses pc 3e5 with vote-agreement shrink 0.5. | `configs/production.yaml` dmat |
| V5 | The target's own gene is excluded from all metrics, and PDS excludes all 300 target genes. DE-testable genes are those with control mean > 5 CPM. | consult §3.1-3.2 |
| V6 | NMAE uses only targets with ≥ 10 real significant genes (209-261 of 300). | consult §3.2 |
| V7 | Cost of one experiment: D rebuild about 5 h 45 min, render about 1 h, prep 15-47 min, upload about 12 min. Limit is 2 submissions per day. | consult §0, §9; brief |
| V8 | Local prep is resource-intensive (61 GiB estimate). The mock D/E/F prep needed a one-time operator exception, and its 3rd attempt ended YELLOW_PASS. | memory production-final-pipeline-state.md |
| V9 | Grep finds no `kd_quality` filter in `scripts/build_vcc_submission_v11_topline.py`. The preflight counts an Orion target as covered when kd_quality is pass **or** fail. | grep; `src/vcc2026/production/preflight.py` L33-39 |
| V10 | Machine today: 475 GB disk free, 25 GB RAM, 48 GB swap. | `df -h`, `free -g` |

### Contexts and lines

| # | fact | evidence |
|---|---|---|
| V11 | Context identities: A = Jurkat (high confidence), B = RPE-1 (high), C = unidentified male basal/squamous-like epithelium. Pluripotency markers are about 0 in all three: POU5F1 0.08 / 2.3 / 6.0, NANOG ≤ 0.06. Control CDKN1A is A 1.9 / B 145.2 / C 31.3. | `reports/context_identification.md` §2, §5 |
| V12 | Same line (K562) measured on different assays correlates only 0.22-0.31 in baseline expression. H1 ranks high against A/B/C, but the project attributes this to a shared 10x Flex assay (a project judgement, worded "likely"). | `context_identification.md` §0-1 |
| V13 | p53 status in the config: RPE1 wt, HCT116 wt, H1 wt, Jurkat mutant, K562 null, HEK293T unknown (SV40 LT suspected). | `configs/cell_lines.yaml` |
| V14 | RPL/RPS knockdown drives the p53 module strongly in RPE1 (median log2fc CDKN1A 3.29, MDM2 2.56) and about 0 in Jurkat and K562. HEK293T is partial (CDKN1A proxy 0.90). | `context_response_profiles.md` §4 |
| V15 | Response size differs by line on essential-screen targets (not the VCC panel): median n_real is 71 in Jurkat vs 425 in RPE1, and median ‖δ‖ is 40.6 vs 67.8. | `context_response_profiles.md` §2-3 |

### Validation-panel composition

| # | fact | evidence |
|---|---|---|
| V16 | A regex over core-machinery families (RPL/RPS/MRPL/MRPS/PSM/POLR/SF3/SNRP/EIF/NUP/MED/CDK/SMC/CCT/EEF/DDX/PRPF/LSM/EXOSC/NOP/UTP/WDR/TP53/MDM/ATP5/NDUF/COX/UQCR/SDH) hits only CDK8, EEF1A2, MED13, MED15, MED25, NUP37 and PSMB9. | `pert_counts.csv` + my regex |
| V17 | 43/300 symbols carry a zinc-finger-family prefix (ZNF/ZKSCAN/ZBTB/ZFP/ZC3H/ZC2HC/ZHX/ZRANB). This is a symbol-prefix count, not a curated KRAB-ZFP annotation. | `pert_counts.csv` + my regex |
| V18 | The panel contains, among others: EZH2, PHF19, RNF2, PCGF1, PCGF6, HDAC1, SIN3B, SAP30L, CHD3, MTA1, SMARCA5, SMARCC2, KMT2A, KDM5A, PHF8, BRD1, BRPF1, EPC2, GLI3, TEAD4, FZD2, DVL3, IFNAR2, IFNGR2, IL10RB, MYD88, STAT6, BCL6, PIM2, VIM, S100A11, ZBTB41. Classifying them by function is general knowledge (ESTIMATE). | `pert_counts.csv` |
| V19 | The panel has no spliceosome or DNA-replication targets; its only proteasome target is PSMB9 (immunoproteasome). 20/300 targets show HCT116 p53-module induction > 0.2 with dependency > 0.5. | `p53_targets_in_panel.md` |
| V20 | The p53 gate (HCT116 values for p53 genes) produced identical metrics with the gate ON and OFF on the RPE1 harness. | `p53_gating_experiment.md` |
| V21 | Targets with control CPM < 20: A 32, B 72, C 70. Below 1 CPM: S100A11 in A, KIF21B and PSMB9 in B. 64 targets differ ≥ 5× across contexts. | `expr_gain_diag.md` §1; consult §7.5 |

### Cross-line transfer evidence

| # | fact | evidence |
|---|---|---|
| V22 | LOCO with 3 sources (median centered cosine / sign accuracy on each target's top 200 genes): held-out K562 0.049 / 0.555, HCT116 0.0155 / 0.500, HEK293T 0.0155 / 0.500, H1 0.069 / 0.525. For held-out K562, the strongest quartile (Q4) reaches 0.134 / 0.685 vs Q1 0.030 / 0.505. Quartiles are by the held-out line's own ‖z‖. | `loco_benchmark.md`; `scripts/loco_benchmark.py` L35-36, L195 |
| V23 | Held-out c_agg: K562 0.1508, HCT116 0.0420, HEK293T 0.0343, **H1 0.0814**. Predicting the pluripotent line from somatic sources is no harder than predicting the Orion lines. | `loco_cagg_suite.md` |
| V24 | Held-out CD4 T (5-source LOCO): centered cosine 0.0077, sign accuracy 0.505. | `loco_benchmark.md` |
| V25 | LOCO reached the opposite conclusion to the leaderboard twice (agreement allocation, donor SVD). | consult §6 |
| V26 | Same-target cosine between K562-GWPS and Orion HCT116 is about 0 (centered 0.002 on strong targets; raw mean 0.0036). Yet K562 is internally consistent (ribosome-complex cosine 0.49). | consult §7.3; memory asym-ridge-k562-donor-rejected, k562-gwps-vote-underweighted |
| V27 | Solo sign accuracy vs real DE (Jurkat / RPE1): K562 0.65 / 0.64, Orion merged 0.68 / 0.64, 3-source equal vote 0.61 / 0.60. **H1 (pluripotent) solo: 0.576 / 0.652, on only 7/11 targets.** | memory k562-gwps-vote-underweighted, kaipengm2-repo-review |
| V28 | Source reliability derived from disagreements (K562:Orion) is 45:55 on Jurkat and 44:56 on RPE1, i.e. about the same across lines. | memory k562-gwps-vote-underweighted |
| V29 | Somatic 3-source prediction of H1 (render-free) has sign accuracy 0.550. | `h1_sign_acc_check.md` |
| V30 | CD4 T (lineage-matched to A) as a 4th vote on the harness: Jurkat avg 0.1740 → 0.1696, sign_acc_modelsig 0.7036 → 0.6956; RPE1 0.1080 → 0.1082. The idea is parked. | `marson_source_sweep.csv`; `MEMORY.md` |
| V31 | CD4 as a pseudobulk-only source on the harness: PDS Jurkat +0.0013, **RPE1 −0.0256**. | `pb_cd4_source_gate_check.md` |
| V32 | houji-cha (CD4 source, context A only, simplified build) moved the LB 0.1398 → 0.1326 and PDS 0.815 → 0.795. The build was confounded. | consult §5-6 |
| V33 | A public top-team repo (0.1545 when reviewed) weights H1 hESC equal to K562 (2:1:1:2). H1 covers only 25 of our 300 validation targets. | memory kaipengm2-repo-review, vcc2025-h1-full-ingestion |
| V34 | Target-delta norm rank tracks SE rank (Spearman 0.966), and SE rank tracks cell count (−0.995). SE-based shrinkage was no better than uniform scaling. | consult §7.3-7.4 |
| V35 | Reliability/amplitude reallocations already scored on the LB: 開運 (λ 0.78 on the 29 uncovered targets) 0.14725 vs otafuku 0.1473; キムライプ (norm²) 0.14870 (MSE +0.003, REACH +0.003 vs toki315); ara-jiru (target CPM^0.5) 0.148236 (MSE +0.0059, REACH +0.0041); potato gratin (agreement amplitude) listed as "did not work". | `submissions_since_1005.md`; consult §5-6; commit message 377e3c5 |
| V36 | Uniform CPM amplitude 0.6 → 1.2 (cpm1.2): 0.1362 → 0.1245, and the CPM amplitude search concluded near 0.6. Pushing pseudobulk amplitude past B/claim = 1 (komugiko) made things worse. | `MEMORY.md`; consult §6 |
| V37 | A positive scalar applied per gene or per target cannot change sign agreement. | memory centered-delta-transform-evaluation |
| V38 | CRISPRi co-represses promoter neighbours (TSS ≤ 2 kb, median about −1.4). It is driven by genome coordinates and is already in production. | memory promoter-neighbour-corepression; consult §4 |

### KOLF (metadata only)

| # | fact | evidence |
|---|---|---|
| V39 | Audit facts V1-V10: CC BY 4.0; 11,739 genes; > 2.5 M cells; strong subset 46.72 GB (1,655 targets + NTC); full set 189.39 GB; 282/300 validation coverage (273/300 in the viewer); downloads blocked by WAF. | `KOLF_METADATA_AUDIT.md` |
| V40 | The description calls it an "**expressed** genome-scale" / "expressed genome-wide" screen. It highlights ZBTB41 (a validation target, V18) and RNF7 as metabolic / pluripotency regulators discovered in the atlas. | `raw_metadata/figshare_article_27261219.json` |
| V41 | The repo contains `Comparison_to_Replogle_K562.ipynb`, `NTC_Benchmarking.ipynb`, `DepmapVSKOLF2-2025.csv`, `D6-D14-Fitness-Z-Scores.xlsx`, `pan_genome_feature_reference.csv`, `NTC_sgRNA_whitelist.txt` and the viewer build scripts (`build_panel_all_perts.py`, `build_perts_topk.py`). | `raw_metadata/github_repo_tree.json` |
| V42 | Viewer axis: 38,606 genes, starting DDX11L2, MIR1302-2HG, FAM138A; int8 values at scale 0.04. The perts index carries k = 50 and histogram bin edges from −2.0 in 0.05 steps. | `github_docs_data_panel_all_meta.json`, `github_docs_data_perts_index.json` |
| V43 | Strong-subset share: 1,655 / 11,739 = 14.1 % of KOLF targets (arithmetic on V39). | arithmetic |
| V44 | The 18 validation targets KOLF lacks include the immune/receptor genes IFNGR2, IL10RB and PSMB9. | `coverage_validation_panel.json` |
| V45 | The int8 step of 0.04 is about 7 % of our harness |lfc| clip bound (lfc_bound 0.58 Jurkat / 0.59 RPE1). | `marson_source_sweep.csv`; arithmetic |

---

## 3. UNVERIFIED claims and how to verify each

| # | claim | why it matters for transfer | how to verify (cost) |
|---|---|---|---|
| U1 | KOLF median > 5,000 UMI/cell (2026-09-16 note) | Depth sets per-target noise. Our K562 norms are already mostly noise (V34). | `.obs` of a KOLF h5ad, or the paper (needs data or paper) |
| U2 | Knockdown efficiency in KOLF for panel targets | A source row whose knockdown failed is pure noise in the vote. | R3 KD check on the h5ad (needs the download) |
| U3 | What viewer values are (log2FC, z, DESeq2 LFC, clipped ±5.12?) | Decides whether the 392 MB viewer route is usable. If the values are LFC, the 0.04 step erases weak-gene signs (V45). | Read `build_panel_all_perts.py` / `build_perts_topk.py` (small GitHub text files; metadata-level; needs approval) |
| U4 | Overlap of the 1,655 strong targets with the panel | Strong targets are where KOLF has real signal and where cross-line transfer works best (V22 Q4). | `.obs` of the strong file (needs the download) |
| U5 | Gene axis is 10x GRCh38-2024-A (whole transcriptome, not Flex). ESTIMATE: 38,606 genes starting DDX11L2 matches, to my recollection, the 2024-A gene list (general knowledge), the same reference as Orion per CLAUDE.md. | Assay and reference mismatch versus A/B/C (Flex, a project ESTIMATE, V12). | `pan_genome_feature_reference.csv` (small) or `.var` |
| U6 | CRISPRi effector (dCas9-KRAB variant), guide design (single or dual), batches, NTC count, cells per target. ESTIMATE: > 2.5 M / 11,739 ≈ 213 cells per target on average, and lower in practice because the total includes NTC cells. | Noise level and KD-strength comparability. | `.obs`, paper methods |
| U7 | KOLF2.1J is TP53 wild-type. General knowledge, not checked: the iNDI reference-line study chose KOLF2.1J after whole-genome screening, and hPSC cultures are known to acquire dominant-negative TP53 mutations. | Sets whether KOLF's p53 module matches p53-WT contexts (B-like) or misleads p53-mutant ones (A-like). | iNDI genotype data or paper; biologically, the R3 p53 check (RPL/RPS KD → CDKN1A/MDM2/GADD45A/SESN1/ZMAT3 up) on KOLF data |
| U8 | hPSC stress responses resemble somatic lines in direction. General knowledge: hPSCs are hypersensitive to p53 activation (apoptosis, differentiation) and have attenuated interferon responses. | Decides which response arms transfer (see §6 table). | KOLF data: R3 p53 check; responses of IFN-pathway and stress targets |
| U9 | KOLF responses to KZFP, PRC1/2 and pluripotency-network targets are pluripotency-specific (TE derepression, bivalent developmental genes, exit from pluripotency) | This is the main way KOLF could inject wrong-direction signal into somatic contexts. | KOLF data: how strongly panel-target deltas load on POU5F1/NANOG/LIN28A/DNMT3B and differentiation genes; consistency with H1 (vcc2025) for overlapping targets |
| U10 | KOLF coverage of the **final** D/E/F panel (audit U8) | Coverage is A's main concrete benefit. | On 10/22: intersect the final target list with the on-disk `github_gene_ids.txt` and the viewer perts list (minutes) |
| U11 | How many final targets K562-GWPS lacks (the "Orion-only" set; 29/300 on validation) | Defines where KOLF would fill coverage rather than dilute an existing vote. | On 10/22, from the on-disk K562-GWPS table (minutes) |
| U12 | Identities and lineages of D/E/F | If any D/E/F context is pluripotent or iPSC-derived, A's value changes sharply. | On 10/22, `scripts/identify_context.py` on each control file (no hard-coded line names) |
| U13 | Final-panel scores stay invisible until the deadline | If true, nothing aimed at D/E/F can be scored on D/E/F; every decision rests on validation A/B/C. | Official rules (consult §1 lists it under "公式で要確認" / needs official confirmation) |
| U14 | Whether production excludes knockdown-failed source rows from the vote (V9 grep found no filter in the top-level builder) | The most principled reliability rule (candidate B) may already be in place, or missing. | Read the builder's imported source loaders (minutes, read-only) |
| U15 | What top-team "target expression gating" and "learned context-conditioned transfer gain" actually are | C may or may not differ from what we already do. | Not verifiable (consult §8.3) |
| U16 | The authors' own KOLF-vs-K562 similarity | The cheapest honest estimate of hiPSC↔somatic agreement. | Outputs of `Comparison_to_Replogle_K562.ipynb` (GitHub; metadata-level; needs approval) |
| U17 | Journal status of the KOLF paper | Low impact. | Paper or journal site |

---

## 4. External data required

| candidate | item | size | access | approval |
|---|---|---|---|---|
| A | `KOLF_Strong_Perturbations.h5ad` | 46.72 GB (VERIFIED) | figshare download is blocked by WAF; the human must download in a browser and transfer it | required (heavy_download_allowed: false) |
| A | `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB (VERIFIED) | same WAF block. Needed for every panel target outside the strong 14 % (V43). This is close to CLAUDE.md's 200 GB human-judgement line; 475 GB is free (V10). | required |
| A | viewer chunks `docs/data/panel/all/chunk_*.bin` | 392.5 MB (VERIFIED) | GitHub raw | required; useless until U3 is settled |
| A | small repo text files: viewer build scripts, `pan_genome_feature_reference.csv`, `Comparison_to_Replogle_K562.ipynb`, `NTC_Benchmarking.ipynb`, `DepmapVSKOLF2-2025.csv`, `D6-D14-Fitness-Z-Scores.xlsx` | unknown (not in the audit) | GitHub raw | metadata-level; approval needed to fetch |
| A | paper methods (bioRxiv 10.1101/2024.11.03.621734) | text | web | approval |
| B | none, if B is restricted to the current sources and the QC already on disk (kd_quality, CD4 SE). DepMap essentiality is optional: never obtained (`context_identification.md` §4) and unusable for an unidentified context such as C. | n/a | n/a | needed only if DepMap is wanted |
| C | none beyond the official D/E/F controls (10/22) and source NTC rows already on disk | n/a | official release | n/a |

---

## 5. Hard vetoes

### Candidate A (KOLF2.1J)

- **A-V1.** The data file is not on disk through a human-approved transfer. No workaround around the WAF is acceptable.
- **A-V2.** R1 (CLAUDE.md): no adapter or source use before `inspect_dataset.py` has run on the real file and `docs/dataset_notes/kolf2_1j.md` records the actual `.obs` and `.var`.
- **A-V3.** R3 fails:
  - the KD check (median on-target log2FC not strongly negative), or
  - the NTC split check (many significant genes).
  
  Either one stops A (CLAUDE.md human-judgement item 4).
- **A-V4.** The pluripotency module dominates the responses. Specifically: KOLF deltas for covered final targets load substantially on pluripotency or differentiation genes (POU5F1, NANOG, LIN28A, DNMT3B are about 0 in A/B/C controls, V11), and masking those genes removes most of the signal. In that case, stop.
- **A-V5.** Coverage gate on 10/22, with the threshold pre-registered by the human; I do not invent one. Stop if both hold:
  - KOLF adds measured responses for few of the final targets that K562-GWPS lacks (U10/U11), and
  - the strong-subset overlap is small.
  
  Then the only effect left is diluting a vote that already exists.
- **A-V6.** Adoption evidence is only harness/LOCO improvement or local-PDS-only improvement. That is not admissible (standing rule; V25). A local PDS drop rejects. Similarity checks must use centered metrics (V37 note).
- **A-V7.** A validation-tested KOLF build and a D/E/F build cannot both be finished before the 11/2 freeze. Then A is out of the final and becomes post-final only.
- **A-V8.** Bundling: adding KOLF and changing the other sources' weights in one submission breaks the one-variable rule. The KOLF weight rule must be fixed before the build and count as part of the single variable.

### Candidate B (reliability-weighted integration)

- **B-V1.** Weights fitted to validation A/B/C leaderboard results: veto for the final (validation-tuned values, and the leaderboard is aggregate-only, V2).
- **B-V2.** Weights justified only by LOCO or c_agg: not sufficient (V25).
- **B-V3.** Another per-target amplitude reallocation at constant B with no new mechanism: veto. Two leaderboard tests already gave MSE worse, REACH better, Overall flat (V35).
- **B-V4.** No new source has passed the reliability gates (R3 plus A-V4/A-V5): B stays on HOLD. With the current three sources, reliability is about the same across lines (V28).
- **B-V5.** Changing the source set and the weights in the same submission: veto.

### Candidate C (context-conditioned transfer gain)

- **C-V1.** Any per-context gain fitted on validation contexts: veto. There are only 3 aggregate-only points (V2), and D/E/F are new cells.
- **C-V2.** A uniform per-context gain on the pseudobulk side: veto as a no-op or a hazard. The B/claim ≈ 0.95 m calibration (V3) re-scales it away (ESTIMATE from the m formula). Pushing past B/claim = 1 was harmful (V36).
- **C-V3.** A gain mapping fitted across source lines with mixed assays (3' v3, Flex, bulk reconstructions) and no assay adjustment: veto. The gain would learn assay or depth, not biology (V12).
- **C-V4.** Any use of D/E/F perturbed-cell information: not available, and outside the rules. Only controls are allowed.

---

## 6. Estimated transfer value for D/E/F per candidate

### 6.0 Which response components transfer from hiPSC to somatic contexts (biological map)

| response component | panel exposure | transfers hiPSC → somatic? | basis |
|---|---|---|---|
| CRISPRi cis effects (promoter-neighbour co-repression) | 66 pairs on validation | lineage-general, but already handled by genome coordinates; KOLF adds nothing | VERIFIED (V38) |
| Core machinery / conserved stress programs (ISR/ATF4 after mitochondrial or ER perturbation, UPR, HSF1 after HSP90AB1 KD, SREBP after LDLR KD, translocon STT3A/SSR4, TIMM50/TIMM17B, NUP37, CSNK2A1) | small: V16 hits only 7 core-family symbols; a handful of others by function | **mostly yes in direction**; magnitude depends on context | ESTIMATE (general knowledge). Project data: transfer is concentrated in the strongest quartile (V22 Q4) and complexes are internally consistent (V26). |
| p53 module (nucleolar or DNA-damage stress → CDKN1A, MDM2, ZMAT3, SESN1, …) | 20/300 with a p53 response in HCT116 (V19); the gate had no measurable effect (V20) | **conditional**: hiPSC is probably p53-competent (U7). That fits p53-WT contexts (B-like; V11 CDKN1A 145) and misleads p53-mutant ones (A-like; Jurkat). It is complementary to our p53-poor source set (K562 null, HEK293T attenuated, V13). | ESTIMATE; panel exposure VERIFIED to be small |
| Cell-cycle / E2F (E2F1, E2F4, DBF4B, CDK8, …) | a few | direction likely shared among proliferating lines (hPSCs have a short G1); magnitude context-dependent | ESTIMATE (general knowledge) |
| KRAB-ZFP / ZNF targets | 43/300 by symbol prefix (V17) | **probably not**. In pluripotent cells KZFPs silence transposable elements, and the transcripts they derepress are cell-type-specific; many ZNFs also have weak effects everywhere | ESTIMATE (general knowledge), UNVERIFIED for KOLF (U9) |
| PRC1/PRC2 and other chromatin regulators (EZH2, PHF19, RNF2, PCGF1, PCGF6, HDAC1, MTA1, …) | ≥ 18 symbols (V18) | **probably not**. In hPSCs the target sets are bivalent developmental and germline genes, which differ from somatic repressed sets | ESTIMATE (general knowledge) |
| Pluripotency-network targets (KD causes exit from pluripotency) | unknown; ZBTB41 is in the panel and the atlas highlights it (V40) | **no**: the response is a differentiation signature that has no somatic counterpart. Mask or exclude. | ESTIMATE; U9 |
| Immune and signalling receptors (IFNAR2, IFNGR2, IL10RB, MYD88, STAT6, BCL6, PIM2, PSMB9) | ~8 | **no**. Pathway activity is context-specific, and IFNGR2, IL10RB and PSMB9 are not even targeted in KOLF (V44), consistent with the "expressed-genome" design (V40) | VERIFIED absence; ESTIMATE otherwise |
| Developmental signalling (GLI3, TEAD4, FZD2, DVL3) | ~4 | **unclear to unlikely**: Hippo, Wnt and Hedgehog wiring differs between hPSC and somatic epithelium or T cells | ESTIMATE |
| Lineage-restricted structural genes (VIM, S100A11, FXYD5, …) | several, with ≥ 5× expression variation across contexts (V21) | **no**: the hiPSC response depends on hiPSC expression levels | ESTIMATE |

**Bottom line of the map (ESTIMATE)**
- The validation panel is TF/chromatin-heavy and almost free of core-essential machinery (V16-V19).
- So the part of any source's signal that transfers across lineages is a minority of targets. If the final panel is built the same way, which is plausible but UNVERIFIED, that holds for D/E/F too.
- Inside that minority, KOLF is no worse a donor than a somatic line:
  - a pluripotent line was as predictable from somatic sources as the Orion lines were (V23);
  - H1 as a solo source matched K562 on RPE1, though on only 7/11 targets (V27).
- Outside that minority, KOLF's pluripotency-specific programs are a real wrong-direction risk.

### 6.1 Candidate A: KOLF2.1J as an additional source

**Direction: unknown. My prior is two-sided and depends on how KOLF is used.**

- **Co-equal vote on all covered targets: slightly negative prior (ESTIMATE).** Analogues:
  - the lineage-matched CD4 4th vote lowered Jurkat sign accuracy on the harness (V30);
  - a lineage-*mismatched* CD4 pseudobulk source cost 0.026 PDS on the RPE1 harness (V31);
  - the only leaderboard source addition fell by −0.0072, though that build was confounded (V32).
  
  For D/E/F, KOLF is lineage-mismatched unless a context turns out pluripotent.
- **Restricted use: neutral to slightly positive prior (ESTIMATE).** The restrictions are:
  - (i) coverage filler only for final targets without a K562-GWPS measurement, where today only the two correlated Orion lines vote (V35 context: 29 such targets on validation);
  - (ii) only KOLF strong-subset rows that pass the KD check;
  - (iii) pluripotency/differentiation genes masked.
  
  In standard weighted-vote theory, a weaker voter helps only with a weight that matches its log-odds of being right; equal weighting of a weaker source hurt here before (V27: the 3-source equal vote was below either source alone). The weight must therefore come from a held-out sign-accuracy estimate, not be set equal.

**Magnitude: unknown.**
- VERIFIED anchors: single source or weight changes have moved Overall between −0.0072 (houji-cha, V32) and +0.0014 (sukiyaki, bundled; memory k562-gwps-vote-underweighted). Amplitude reallocations moved it within about ±0.0006 (V35).
- ESTIMATE, low confidence: a restricted KOLF use lands in that same 10⁻³ band. It is not a route to the roughly 0.1 gap to the top team, whose gap is mainly MSE direction alignment (consult §8.1).

**Conditional upside, size unknown.** If 10/22 context identification shows a pluripotent or iPSC-derived context in D/E/F (U12), KOLF becomes a lineage-matched source with about 94 % validation-panel coverage (V39), and the value could be materially larger.

**Confidence: low.**

**Assumptions**
- D/E/F are somatic.
- The final panel has a validation-like class mix.
- KOLF knockdown is efficient (U2).
- KOLF depth and cells per target are adequate (U1, U6).
- Viewer or h5ad semantics are standard (U3).
- The assay difference (3' vs Flex) costs no more than it already does for Orion (U5).

### 6.2 Candidate B: reliability-weighted integration

**With the current three sources: near-neutral expected (ESTIMATE, moderate confidence).**
- Measured source reliability barely changes across lines (45:55 vs 44:56, V28).
- Target-norm differences are mostly noise (V34).
- Four amplitude or coverage reallocations moved Overall by about 10⁻⁴ to 10⁻³ (V35).
- Direction unknown; magnitude at most of that order (ESTIMATE).

**Where B could matter biologically.** Only once a source exists whose reliability really depends on the context: KOLF for a pluripotent context, CD4 for a T-like one, or a p53-competent source for p53-WT contexts (ESTIMATE).

**What makes a source reliable for a (target, context) pair, and which signals are allowed for D/E/F**

| reliability factor | biology | available without D/E/F perturbed cells? |
|---|---|---|
| On-target knockdown in the **source** (self_log2fc / kd_quality) | a failed knockdown gives a noise "response" | **yes**, source-side (the `kd_quality` column exists; whether production uses it is U14) |
| Cells per target, guide concordance, SE in the source | noise level (norm ≈ SE, V34) | **yes**, source-side. SE shrinkage alone gave nothing beyond uniform scaling (V34). |
| Target expressed in the **context** (control CPM, detection rate) | CRISPRi cannot lower an unexpressed gene, so only cis-neighbour effects remain (V38) | **yes**, from controls. Validation exposure is tiny: 1-2 targets per context below 1 CPM (V21). As a continuous amplitude weight it already failed on MSE (ara-jiru, V35); a hard gate near zero CPM is a different and untested rule. |
| Target expressed in the source vs in the context | low source expression means a weak or absent knockdown phenotype in the source | **yes** (source NTC rows plus controls) |
| Response genes expressed in the context | a downregulation cannot be called on an unexpressed gene | **yes**: the > 5 CPM DE gate already comes from controls (V5) |
| p53 competence match (source vs context) | the p53 arm only fires in p53-WT cells (V14) | **yes**, roughly: basal CDKN1A/MDM2 in controls (V11: A 1.9, B 145, C 31) and source status from the config (V13). Caution: basal CDKN1A also has p53-independent drivers in epithelia (ESTIMATE). Panel exposure is small (V19-V20). |
| Proliferation state (MKI67/TOP2A/E2F-target levels in controls) | drives the size of cell-cycle and essential-gene responses | **yes** (ESTIMATE that it predicts anything) |
| Knockdown efficiency or essentiality **in the context** | true per-context reliability | **no**: needs perturbed cells or external essentiality data, and DepMap cannot be mapped for an unidentified context |

### 6.3 Candidate C: context-conditioned transfer gain

**Pseudobulk side: about 0 by construction (ESTIMATE from the m formula).**
- Production already applies a control-derived per-context gain (m, V3).
- A further uniform per-context scalar is re-normalised by the B/claim = 0.95 calibration.
- Reallocating across targets within a context was tested twice and came out flat (V35).

**CPM side: a per-context gain trades NMAE against REACH (V36).**
- A positive scalar cannot fix sign errors (V37), so FID/REACH direction errors are untouched.
- Risk anchor: a uniform 2× CPM change cost −0.0117 Overall (V36).

**Control-derived features that could predict response size per context (ESTIMATE)**
- p53 competence proxy;
- proliferation index;
- number of testable genes (> 5 CPM);
- control depth (UMI per cell);
- heterogeneity among control cells;
- basal activity of stress programs.

The signal exists in principle: on essential-screen targets RPE1 shows about 6× Jurkat's median n_real (V15). Whether it can be predicted from controls is UNVERIFIED.

**Overfitting risk: high.**
- From the leaderboard: 3 contexts, aggregate-only (V2), so the mapping cannot be identified.
- The only route that is not validation-tuned is LOCO across about 7 source lines (K562, HCT116, HEK293T, H1, CD4, Jurkat, RPE1). Those lines use mixed assays (V12), and LOCO has contradicted the leaderboard twice (V25).

**Direction unknown; magnitude unknown; confidence low.**

---

## 7. Deadline risk per candidate

| candidate | by 10/22 (release, safety net) | by 11/2 (freeze) | by 11/4 (final) | overall |
|---|---|---|---|---|
| A | Download needs a human browser transfer of 46.7 GB, plus 189 GB for targets outside the strong set (V39, V43). Implementation is not allowed in Round 1. 10/22-23 is reserved for the safety-net D/E/F run, and heavy jobs are serial (brief). Running R1 inspect, R3 and a backed-mode pseudobulk build on a 25 GB-RAM box is a multi-hour job (unmeasured). | Needs at least one validation test cycle (D rebuild about 5 h 45 min + render about 1 h + prep 15-47 min + upload, V7) **and** a D/E/F build. Each prep is resource-intensive and has needed approvals (V8). Final scores are probably invisible (U13), so adoption rests on validation A/B/C alone. Feasible only if the data is on disk and R3 passes several days before 11/2 (ESTIMATE; the human sets the cut-off). | A source change alters D, so it must be in the 11/2 frozen tag; a late addition is not possible. | **HIGH** |
| B | Nothing to do without a new source. | If tied to A, it inherits A's timeline and needs a separate single-variable slot. As a rule on current sources (e.g. excluding source rows whose knockdown failed, U14), any D change still costs about a 6 h rebuild plus a validation slot. | Same freeze constraint. | **MEDIUM-HIGH** (with A) / **MEDIUM** (rule-only) |
| C | Descriptive control features of D/E/F can be computed after release in minutes; that is part of the existing context-identification preflight, not candidate C. | A CPM-side gain needs only render + prep (about 1 h + 15-47 min, plus about 12 min upload; V7), but there is no way to validate a per-context mapping before 11/2 (V2, U13). The pseudobulk side is a no-op (§6.3). | Not appropriate for a final with no per-context evidence. | low compute risk, **HIGH methodological risk** |

---

## 8. Verdict recommendation per candidate (each ≤ ceiling)

| candidate | ceiling | my verdict | one-line reason |
|---|---|---|---|
| A: KOLF2.1J source | GO_METADATA_ONLY_PREFLIGHT | **GO_METADATA_ONLY_PREFLIGHT** (equal), limited to zero- or low-cost gates (listed below) | Coverage is excellent (282/300), but the biological prior for hiPSC → somatic transfer on a TF/chromatin-heavy panel is weak and analogue sources (CD4, H1) were neutral to negative, so only cheap gates are justified until D/E/F identities and final coverage are known. |
| B: reliability weighting | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY** (equal) | Source reliability among the current three is about the same across lines and per-target reallocations were flat on the LB; the one cheap biological check (are source rows with failed knockdown excluded? U14) is a code-reading question, not an experiment. |
| C: context-conditioned gain | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | **POST_FINAL** (stricter) | A control-derived per-context gain already exists (m) and absorbs any pseudobulk-side scalar; a scalar cannot fix sign errors; and a per-context mapping cannot be identified from 3 aggregate-only validation contexts before 11/2. |

**Zero- or low-cost gates allowed for candidate A**
- On 10/22, compute final-panel coverage from the on-disk manifest and viewer list, and its overlap with the final targets that K562-GWPS lacks (U10/U11).
- On 10/22, run `identify_context.py` on the D/E/F controls. Escalate A only if a context is pluripotent or iPSC-derived (U12).
- With approval, read the small repo files (U3, U5, U16).
- Fix a weight rule and a pluripotency-gene mask before any build.

---

## 9. Open questions for the human

1. **Is it officially confirmed that D/E/F scores stay hidden until after the deadline (U13)?** If so, every D/E/F change is judged only on validation A/B/C, which has different lineages. That caps how much any lineage-dependent candidate (A, C) can be validated.
2. **Are you willing and able to download KOLF in a browser and transfer it, and by which date?**
   - The strong subset is 46.7 GB.
   - The full set is 189 GB, near the 200 GB judgement line; it is needed for panel targets outside the strong 14 %.
   - Please also set the latest date by which R3 must pass for KOLF to be considered for the 11/2 freeze.
3. **May the Coordinator fetch the small KOLF repo text files** (viewer build scripts, `pan_genome_feature_reference.csv`, `Comparison_to_Replogle_K562.ipynb`)? They would settle U3, U5 and U16 without touching data files.
4. **Pre-commit a rule for 10/22.** If any of D/E/F shows pluripotency markers (POU5F1/NANOG/LIN28A/DNMT3B) in its controls, A is escalated; otherwise A stays a coverage filler at most. Do you agree?
5. **If KOLF is ever used, may it be restricted** to (i) final targets that K562-GWPS lacks, (ii) strong-subset rows that pass KD, and (iii) a masked pluripotency/differentiation gene set, with its weight taken from a held-out sign-accuracy estimate rather than set equal? Each of these is a design choice that should be yours.
6. **Should someone check (read-only) whether production already drops source rows whose knockdown failed (U14)?** If it does not, that exclusion is the most biologically principled reliability rule available. It would still be a D change, so it needs its own single-variable slot.
7. **Prep capacity for any experiment.** Local prep needed operator exceptions during the mock (V8). Is a standing approval for experiment preps possible, given that the backup operator is still unresolved (10/21)?
