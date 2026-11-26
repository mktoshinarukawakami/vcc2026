# Cross-review: A3 (Transfer Biologist) reviews A4 (Integration Architect)

- **Reviewed:** `agent_outputs/A4_integration_architect.md` (286 lines; read in full).
- **Reviewer's own report:** `agent_outputs/A3_transfer_biologist.md`.
- **What I did:** read-only. I re-read the cited code and files, and ran three column-only parquet reads to re-run A4's own checks. No downloads, web access or git, and no edits to existing files. This file is the only output.
- **Labels:** VERIFIED, UNVERIFIED and ESTIMATE, as in the brief.

---

## 1. Spot-checks of A4's VERIFIED claims

I checked 13 claims. All pass on substance; one has a wording error.

| A4 claim | what I checked | result |
|---|---|---|
| **F2**: `git_sha` = HEAD, plus "+dirty" when tracked src/scripts/configs files differ; any commit re-keys everything | `src/vcc2026/production/cache.py` L85-96: `git rev-parse HEAD` + `git diff --quiet HEAD -- src scripts configs` | **PASS** |
| **F4**: `model_config_sha256` hashes the whole `dmat` section | `preflight.py` L61-80: `sub = {"dmat": model_cfg.get("dmat", {})…}` and `model_config_sha256=config_sha(dict(sub, **extra))` | **PASS** |
| **F6**: calibration `params` have no CPM-amplitude field | `scripts/production/render_contexts.py` L351-357: the params are calibration_m, target_ratio, accepted_min/max, m_cap, budget_ts, canonical_output_cells, k_collapse, pool_k, pb_amplitude_abs, pb_reference_shrink, untested_cpm_below | **PASS** |
| **F11**: the ratio parser takes exactly 3 numbers | `scripts/build_vcc_submission_v11_topline.py` L379-382: `rk, rh, re_ = (float(x) for x in ratio.split(":"))`, normalised into the K562/HCT116/HEK293T dict | **PASS** |
| **F14**: a source missing from `weights` silently gets weight 1.0 | `scripts/renderer_pds_topline.py` L297 and L343: `weights.get(s, 1.0)`, then `w_all / w_all.sum()`. Because the 3:1:1 weights are normalised to 0.6/0.2/0.2, an unlisted 4th source would get 1.0/2.0 = **50 %**, as A4 says | **PASS** |
| **F15**: the agreement shrink counts agreeing sources unweighted | `renderer_pds_topline.py` L361-363: `n_agree = agree.sum(axis=0)`, then `np.where(n_agree >= 2, 1.0, shrink_rate)` | **PASS** |
| **F19**: render passes a literal `1.0` as `cpm_amplitude`, which also scales the self-gene log2FC | `render_contexts.py` L114-117 (the literal `1.0`); `build_v11_dualmoment_render.py` L147-151 (`d_row[gi] = self_lfc` before `d_cpm = cpm_amplitude * d_row`) | **PASS** |
| **F20**: m = m0·sqrt(0.95/ratio), no clamp (STOP above m_cap) | `m_policy.py` L85-95 | **PASS on the formula. FAIL on wording**: "one derived m landed at 0.9479 / 0.9451 / 0.9476" quotes the *final B/claim* values (`BASELINE_FACTS.yaml` L88-91), not m. The derived m values are 1.535 / 1.591 / 1.660. Cosmetic; the conclusion that the quadratic rule held to about 0.5 % is unaffected. |
| **F22 / F17**: rehearsal1 stage times; z-ramp ≈ 85 % of dmat time | `/home/user/vcc/reports/rehearsal1_report.md` L48-63 | **PASS** |
| **F23**: mock full prep 1,576 s, 23.7 GiB, 34.9 GiB swap | `reports/mock_def/rehearsal_state.json` (scope line "23.7G memory peak, 34.9G memory swap peak"). The memory note quotes a different measure ("peak RSS 23.1 GiB, swap 35.0"); not a contradiction | **PASS** |
| **F25 (new)**: the KOLF viewer's 38,606 genes match Orion's `gene_metadata.parquet` position by position at 38,584/38,606; mismatches are de-dup suffixes | Re-run: lengths 38,606 / 38,606, **38,584 positional matches**, first mismatches `LINC01115-1`/`LINC01115`, `LSP1P5-1`/`LSP1P5`, `LINC01238-1`/`LINC01238` | **PASS** |
| **F26 / F27**: Orion targets 17,373 (HCT116) / 17,391 (HEK293T); K562-GWPS 9,853; K562 bulk schema `target_gene, n_cells, total_t, cpm_axis` | Column-only reads reproduce every number and the schema | **PASS** |
| **F29 / F30**: 0-byte `data/raw/KOLF/KOLF_data.h5ad`; KOLF absent from `datasets.yaml`; Orion precedent 126 GB / about 3.5 h / about 54 GB RSS on a 314 GB host | `ls -la data/raw/KOLF` (0 bytes, 2026-09-16, plus `wget-log`); `grep -i kolf configs/datasets.yaml` finds nothing; `loco_benchmark.md` L3; `reports/phase_3_5_summary.md` L50-61 | **PASS** |

Two smaller points re-checked:
- **§6 scale anchor**: "single-variable LB changes since 10/5 moved Overall −0.021 to +0.0011". Posterior wall 0.1261 vs doctorpepper 0.1472 = −0.0211; 伊賀 0.14833 vs otafuku 0.1473 = +0.0010. Both match `submissions_since_1005.md`: **PASS**.
- **CD4 −0.0072**: 0.1398 → 0.1326 in consult §5: **PASS**.

---

## 2. Errors, overclaims, unsupported numbers, missing vetoes or caveats

### Errors

1. **F20 wording** (above): B/claim values are labelled "derived m". Minor.

### Overclaims or unsupported numbers

2. **§7.2 day counts are ESTIMATES without a stated basis.** "R1/adapter/R3 ~1-2 days", "integration ~0.5-1 day", "ingestion must finish by about 10/28" and "~1-1.5 P-full per day" have no basis given.
   - The P-full and P-render hours are correctly derived from F22-F23.
   - The engineering-day numbers are labelled ESTIMATE but cite nothing.
   - They are plausible, but should not be read as measured.
3. **U-A13 "about 1.3 h for 46.7 GB and 5.3 h for 189 GB"** scales linearly from the Orion run.
   - That run used a 314 GB-RAM host (F30) and a per-batch download → process → delete loop.
   - On a 25 GB box, a backed-mode pass over one large h5ad has a different I/O and compression profile.
   - A4 does label it ESTIMATE, but the RAM difference makes it a likely **lower bound**, not a central value.
4. **V-B4 "K562-GWPS has no kd_efficiency"** is true for `replogle_k562_gwps_bulk_shrinkable.parquet` (VERIFIED schema). But it understates what exists:
   - an on-target KD summary for K562-GWPS was computed earlier (median −0.90, 100 % negative; memory note `k562-gwps-vote-underweighted.md`);
   - so a symmetric target-level KD feature may be derivable for all three sources, while guide-level features are Orion-only.
   
   A4's veto (do not let feature *availability* masquerade as reliability) remains correct.
   - Side note, UNVERIFIED: the bulk file has one `target_gene` value of `'nan'` and no literal `non-targeting` row. Whether that row is the NTC row should be checked before any K562 self-KD rule is built.

### Missing hard vetoes or caveats (transfer-biology view)

5. **No lineage-specificity veto for A.** A4's A-vetoes are all procedural or engineering: R1, R3, MD5, symlinks, the implicit weight, bundling, deadline, resources.
   - It lacks the biological stop condition from my A-V4: KOLF responses for covered final targets may load on pluripotency or differentiation genes (POU5F1/NANOG/LIN28A/DNMT3B are about 0 in A/B/C controls; `context_identification.md` §2).
   - The validation panel is heavy on transcription factors and chromatin regulators. It has 43/300 zinc-finger-prefix symbols and ≥ 18 PRC/chromatin regulators (my A3 V17-V18). In hiPSCs, the response programs of these targets are likely stem-cell-specific (ESTIMATE, general knowledge).
   - **Without this veto, a KOLF that passes R3 cleanly can still inject wrong-direction signal.** R3 tests data integrity, not transferability.
6. **No caveat that KOLF and Orion may share platform-correlated error.** A4's new F25 shows the KOLF viewer axis is Orion's 10x GRCh38-2024-A gene table, nearly position for position. Combined with F15 (unweighted n_agree ≥ 2), this matters:
   - Agreement between KOLF and one Orion line could keep a gene unshrunk on the pb side even where K562 (60 % of the weight) disagrees.
   - If part of that agreement is shared reference, chemistry or processing rather than biology, it **re-creates the "Orion counted twice" problem** that made the equal 3-way vote worse than either source alone (memory `k562-gwps-vote-underweighted.md`: 0.61/0.60 vs 0.65-0.68).
   - This is ESTIMATE, but F25 raises its prior.
   - It argues for a veto or gate: KOLF's weight must come from a held-out *centered* sign-accuracy estimate, and its pairwise agreement with Orion on shared targets must be inspected before it is allowed to count toward `n_agree`.
7. **"KOLF mostly adds a 4th vote, not new coverage"** (§6 A, ESTIMATE). I agree, and biology strengthens it.
   - KOLF targets only genes expressed in hiPSCs (the figshare description says "expressed genome-scale"), and Orion covers about 17.4k targets per line (F26).
   - A4 does not examine the narrower use I proposed: KOLF as a third, platform-independent voter only on final targets K562-GWPS lacks, where today the two correlated Orion lines decide alone (29/300 on validation).
   - With item 6 in mind, KOLF may not be platform-independent of Orion, which also weakens that restricted use. The Coordinator should treat both uses as unproven.
8. **p53.** A4 lists KOLF2.1J p53 status (U-A11) only as a prerequisite for the R3 p53 check.
   - The transfer consequence is missing. A p53-competent hiPSC source would help p53-WT contexts (RPE-1-like) and mislead p53-mutant ones (Jurkat-like).
   - The validation panel's p53 exposure is small: 20/300 targets, and the p53 gate made no measurable difference (`p53_gating_experiment.md`).
   - This is a minor gap, not a veto.

---

## 3. Agreement with A4's verdicts, and conflicts with my A3 report

| cand. | A4 verdict | my A3 verdict | agree? | comment |
|---|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT, time-boxed (falls to POST_FINAL if the strong file is not on disk and MD5-verified by a pre-registered date; A4 suggests ≤ 10/24 for the final route, ≤ 10/18 for a pre-release validation route) | GO_METADATA_ONLY_PREFLIGHT, limited to cheap gates | **Agree**, including A4's time-box | A4's argument is feasibility: the source contract fits (F28) and the axis maps (F25). Mine is a weak biological prior. Both lead to the same verdict. I would add my lineage veto (item 5) and the Orion-correlation gate (item 6) to A4's list. |
| B | HOLD; POST_FINAL if A does not reach R3 PASS | HOLD | **Agree**, including the stricter branch | A4's V-B4 (asymmetric features) and F14 (silent default weight) are useful additions I did not have. |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY (paper-only research) | POST_FINAL (stricter) | **Agree in substance**; the label differs only | A4 adds that the NTC-bound clip and z-ramp are two more control-calibrated per-context mechanisms (F16) beyond m. I verified the m part and accept that addition, which strengthens the case. A4's "lightweight research" is limited to an identifiability note and a design for recording the gain in the calibration artifact, with no score-affecting use. That is consistent with my POST_FINAL. The Coordinator can take either label. |

**Conflicts or corrections to my own A3 report**

- **(a) The "strong 14 %" wording.** My §4 says the 189 GB file is "needed for every panel target outside the strong 14 % (V43)". That can be read as "14 % of the panel is strong". A4's U-A12 correctly notes that strong-subset membership is selected by effect strength, so 14 % (1,655/11,739 KOLF targets) is **not** an estimate of panel overlap. My sentence should be read as "outside the 14 % of KOLF targets in the strong subset". The panel overlap is unknown (my U4).
- **(b) The "coverage filler" framing.** My A3 §6.1 should be read with item 7: the filler value is relative to K562-GWPS only. It may be smaller than I implied if KOLF's errors correlate with Orion's (item 6).
- **(c) Gene axis.** My U5 (ESTIMATE: KOLF axis = 10x GRCh38-2024-A, the same as Orion) is now **VERIFIED for the viewer axis** by A4's F25, which I re-ran. It remains UNVERIFIED for the h5ad `.var` (A4's U-A10).

---

## 4. Items the Coordinator must resolve or ask the human

1. **Add two biology gates to candidate A's veto list**, alongside A4's engineering vetoes:
   - (i) a pluripotency/differentiation-module mask, with a stop if masking removes most of the signal;
   - (ii) inspection of KOLF↔Orion same-target agreement on centered deltas before KOLF may count toward `n_agree` or receive weight.
   
   Both need the data, so they belong after R3 in the A sequence.
2. **Pin the KOLF weight rule before seeing data** (A4 V-A5, F14; my A3 §6.1). Without an explicit entry, `weights.get(s, 1.0)` gives KOLF 50 %. The human must pre-register a fixed weight, or a rule such as a weight from held-out centered sign accuracy.
3. **Feedback loop** (A4 U-G1/U-G2; my U13). Are D/E/F scores visible before 11/5? Does the validation leaderboard stay open after 10/22? This decides whether A can be validated at all after 10/22.
4. **Dark-launch decision** (A4 §7.1, Q4). The decision is architectural, but it determines whether any render-only C research is affordable. From a biology standpoint I see no reason to dark-launch C, since I recommend POST_FINAL. It should not be adopted for C's sake alone.
5. **Remove or ignore the 0-byte `data/raw/KOLF/KOLF_data.h5ad`** before any resumable downloader runs (A4 F29, Q6). VERIFIED that it exists. This is a human decision under the no-edit rule.
6. **The K562 bulk `'nan'` target row**: confirm read-only whether it is the NTC row, before any symmetric KD-reliability feature for B is designed (item 4 above).
7. **The 10/22 cheap gates** are proposed by both A4 (Q9) and A3. They are KOLF final-panel coverage from the on-disk manifest, plus `identify_context.py` proximity of D/E/F to pluripotent references. They are in agreement and should be pre-registered once.
