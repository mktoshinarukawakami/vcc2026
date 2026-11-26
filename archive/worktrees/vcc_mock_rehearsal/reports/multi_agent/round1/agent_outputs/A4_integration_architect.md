# A4 — Integration Architect (Multi-agent Round 1, read-only, 2026-10-16)

The question I answered: what it would take to evaluate candidates A, B and C inside the existing production pipeline
without touching the frozen Safe baseline, and what each path costs on this machine and calendar.

Labels used: **VERIFIED** (I read it in a file or code, or recomputed it from files on disk; the path is given),
**UNVERIFIED** (a claim nobody has checked), **ESTIMATE** (my own derivation; the basis is stated). No code, builds,
downloads or submissions were made. The only file I wrote is this one.

---

## 1. Scope and method

What I read (all read-only):

- Brief: `reports/multi_agent/round1/ROUND1_BRIEF.md`; KOLF audit: `kolf_metadata_audit/KOLF_METADATA_AUDIT.md`,
  `coverage_validation_panel.json`, `raw_metadata/github_docs_data_panel_all_meta.json`.
- Baseline: `evidence_pack/production-valcheck-v1/BASELINE_FACTS.yaml`, `README.md`, `prep/prep_full_result.json`,
  `result/production_valcheck_v1_result.md`.
- Pipeline (under `/home/user/vcc_mock_rehearsal`):
  - `scripts/production/run_pipeline.py` (stages, key resolution, dmat job, nb50, render argv)
  - `src/vcc2026/production/cache.py` (KEY_FIELDS L27-29, STAGE_CODE L33-48, SOURCE_REGISTRY_FILES L49-55, git_key L92-96)
  - `preflight.py` (stage_components L61-80, source coverage L33-46 and L166-184)
  - `spec.py`, `neighbor_policy.py`, `m_policy.py` (derive_m L85-95, load_and_verify L109-133), `stage_gate.py`, `seeds.py`
  - `adapters/official_final.py`
  - `configs/production.yaml`, `scripts/production/render_contexts.py` (render_one L85-175, calibration body L344-362, render_key L193-201)
  - `scripts/build_v11_dualmoment_render.py` (render_target L130-158)
- D builder: `scripts/build_vcc_submission_v11_topline.py` (all 425 lines), `scripts/build_vcc_submission_v9_3src_gwps.py`
  (build_3source_deltas L68-121), `scripts/renderer_pds_topline.py` (donor_svd L220-236, combine_vote L295-317,
  combine_vote_agreement_shrink L320-371, ctrl_cov_deflate L374-400), `scripts/source_delta.py`,
  `src/vcc2026/production/neighbors.py` (pb_final L173-186), `src/vcc2026/harmonize/genes.py` (resolve_active_axis L69-100),
  `configs/canonical_genes.yaml`.
- Timings: `reports/rehearsal1_report.md` L44-66; `reports/mock_def/rehearsal_state.json` (per-stage seconds and
  memory/swap peaks); the memory note `production-final-pipeline-state.md` (host suspend and sleep events).
- History: `/home/user/vcc/docs/production_schedule.md`, `current_base_recipe.md`, `chatgpt_consult_2026-10-13.md`
  (§0 cost table, §5-§9), `docs/dataset_notes/{kolf2_1j,orion}.md`, `configs/datasets.yaml`,
  `reports/submissions_since_1005.md`, `reports/phase_3_5_summary.md`, `reports/context_identification.md`,
  `reports/loco_benchmark.md` (header), and the memory notes on KOLF, GSE314342 and the K562-GWPS weights.

Light checks I ran myself (metadata or schemas only, seconds each):

- The KOLF viewer's 38,606-gene list against Orion's `gene_metadata.parquet`.
- Target counts in Orion and K562-GWPS (only the `target_gene` / `kd_quality` columns).
- Parquet schemas of the reliability inputs.
- `df` / `free` / `nproc`.

---

## 2. VERIFIED facts used

### 2.1 Cache and key mechanics (what forces a rebuild)

| # | fact | evidence |
|---|---|---|
| F1 | Every stage key (pairs, dmat, prom, nb50) includes `git_sha` and `source_registry_sha256`, along with spec, context, target list, gene axis, control, model-config subset, neighbor policy and table, stage-code SHA and upstream keys. | `cache.py` L27-29; `preflight.py` L73-80 |
| F2 | `git_sha` = HEAD, plus "+dirty" when **tracked** files under src/scripts/configs differ (`git diff --quiet HEAD -- src scripts configs`). **Any commit changes every key.** Untracked files do not dirty the key. | `cache.py` L85-96 |
| F3 | The source registry hashes 8 files: `configs/datasets.yaml`, `configs/canonical_genes.yaml`, `data/processed/orion/pseudobulk.parquet`, three `data/interim/replogle_k562_gwps_bulk_*` files, `reports/pds_topline_weights_official.json`, and the Ensembl GTF. | `cache.py` L49-55 |
| F4 | The dmat key's `model_config_sha256` hashes the **whole** `dmat` config section (common, cpm and pb env together). A pb-only change therefore re-keys the CPM side too. The render config is not in the dmat key. | `preflight.py` L62, L76 |
| F5 | No cache adoption path exists. An artifact is reused only under its exact key. | `cache.py` L11-13 |
| F6 | The render key holds `render_config_sha256`, `git_sha`, the D SHAs, m and the calibration SHA. The calibration artifact `params` record calibration_m, target_ratio, the accepted window, m_cap, budget_ts, cells, k_collapse, pool_k, pb_amplitude_abs, pb_reference_shrink and untested_cpm_below. **There is no CPM-side amplitude field.** | `render_contexts.py` L193-201, L351-357 |
| F7 | In the worktree, `data/interim`, `data/processed` and `data/raw` are **symlinks to the main repo** (`/home/user/vcc/data/...`). Registry data files are physically shared by every worktree. | `ls -la /home/user/vcc_mock_rehearsal/data/` |
| F8 | `official_final_adapter` is a placeholder ("implement it after inspecting the 10/22 release"). The first final build is therefore at a **new commit**, and the mock cache (keyed to git 2745444) cannot be reused for it. | `adapters/official_final.py` L1, L21-31 |
| F9 | Seeds are keyed per (context, target, stage) (`keyed_v1`). A candidate run and a baseline run draw identical control cells for the same target, so paired diffs are well-defined. | `seeds.py` L1-8 |

### 2.2 D builder: where sources, weights, shrink and SVD sit

| # | fact | evidence |
|---|---|---|
| F10 | Exactly 3 delta suppliers are hard-wired: `build_3source_deltas` returns `{HCT116, HEK293T, K562}`. | `build_vcc_submission_v9_3src_gwps.py` L68-121 |
| F11 | The ratio weight parser takes exactly 3 numbers (`rk, rh, re_ = ... split(":")`). A 4-term ratio fails. | `build_vcc_submission_v11_topline.py` L376-384 |
| F12 | Production D env: `V11_WEIGHTS=ratio 3:1:1`, NO_STRUCT, SHRINK 0.6, ZRAMP, LFC_CLIP_MULT 1.0, svds. CPM side pc 1e5; pb side pc 3e5 with `V11_VOTE_AGREEMENT_SHRINK=0.5`. | `configs/production.yaml` L14-28 |
| F13 | Order of the target-list-level part (`shared_vote_D`): sources, then donor SVD-4 per source (skipped if a source covers ≤ k+1 targets), then the weighted sign vote (CPM) or vote + agreement shrink (pb), then self-gene zeroed. Uncovered targets get the panel-mean template. | v11 L270-317; `renderer_pds_topline.py` L220-236, L295-317, L320-371 |
| F14 | `combine_vote*` gives any source missing from `weights` a **silent default weight of 1.0** (`weights.get(s, 1.0)`), then normalizes. | `renderer_pds_topline.py` L297, L343 |
| F15 | The agreement shrink counts agreeing sources **unweighted** (`n_agree >= 2` → keep, else × shrink_rate), then restores row norm. | `renderer_pds_topline.py` L361-367 |
| F16 | Context-level part (`context_D`): ctrl-cov deflate k=20 (on that context's control cells), then clip ±3, ×0.6, z-ramp (n_pred estimated on that context's controls), then clip at 1.0 × the **NTC inter-guide LFC bound computed from that context's controls**. | v11 L320-358 |
| F17 | z-ramp takes about 85 % of dmat time (about 60 min per context per side). | `rehearsal1_report.md` L62 |
| F18 | pb-side render D = anti-share 0.75, rescaled per target to 1.15 × the norm of the anti-shared CPM-side D, then the 2-50 kb cap. pb norms therefore follow the CPM-side vote magnitudes. | `neighbors.py` L173-186 |

### 2.3 Render, m calibration and the baseline

| # | fact | evidence |
|---|---|---|
| F19 | The render calls `render_target(..., d_cpm[i], D_pb[i], n, seeds, 1.0, pb_ratio * m)`. The positional `1.0` is `cpm_amplitude`, a literal. `cpm_amplitude` also multiplies the self-gene log2FC. | `render_contexts.py` L113-117; `build_v11_dualmoment_render.py` L130-151 |
| F20 | m is set per context from rendered B/claim: m = m0·sqrt(0.95 / ratio). It is accepted only inside [0.94, 0.96], with no clamp. In the mock D/E/F run one derived m landed at 0.9479 / 0.9451 / 0.9476, so the quadratic rule held to about 0.5 %. | `m_policy.py` L85-95; `BASELINE_FACTS.yaml` final_b_over_claim |
| F21 | Frozen baseline: Overall 0.149434, entry hJ6rKdMfhVja1qIBo3zH, git 2745444, resolved spec b99746de…. Not attributable to any single change. | `BASELINE_FACTS.yaml` |

### 2.4 Measured wall-clock costs

| # | fact | evidence |
|---|---|---|
| F22 | rehearsal1 (clean, 10/12): pairs 170 s, dmat_cpm 9,596 s, dmat_pb 11,075 s, prom 3 s, nb50 47 s, render 3,680 s. About 6 h 50 m of compute; about 7.5-8 h with prep (21-47 min) and upload (10-13 min). | `rehearsal1_report.md` L49-60 |
| F23 | Mock D/E/F (10/15-16): pairs 33 s, calibrate 1,253 s, render 1,394 s, validate 108 s, prep dry-run 420 s, full prep 1,576 s (23.7 GiB RSS, 34.9 GiB swap). | `reports/mock_def/rehearsal_state.json` |
| F23a | In the same run, dmat_cpm took 12,712 s of wall time (6,909 s monotonic, because of host suspends) and dmat_pb 19,017 s of wall time, including host sleep from 19:40 to 22:33. | same file; memory note `production-final-pipeline-state.md` |
| F23b | The production-valcheck-v1 prep took 1,300 s (24 GiB RSS, 35.5 GiB swap). | `prep/prep_full_result.json` |

### 2.5 KOLF and source data

| # | fact | evidence |
|---|---|---|
| F24 | KOLF facts V1-V10 from the audit: CC BY 4.0; 46.72 GB strong subset (1,655 perturbations); 189.39 GB full file; publisher MD5s; validation coverage 282/300 (manifest) and 273/300 (viewer); viewer matrix 10,167 × 38,606, int8, scale 0.04. | `KOLF_METADATA_AUDIT.md` |
| F25 | **New:** the viewer's 38,606 gene columns match Orion's `gene_metadata.parquet` `gene_name` order **position by position at 38,584/38,606**. The 22 mismatches are de-duplication suffixes (e.g. `LINC01115` vs `LINC01115-1`). The active 18,533 axis resolves symbols through this same Orion table. | my check of `raw_metadata/github_docs_data_panel_all_meta.json` vs `/home/user/vcc/data/raw/orion/metadata/gene_metadata.parquet`; `configs/canonical_genes.yaml`; `genes.py` L69-100 |
| F26 | Orion covers 17,373 (HCT116) and 17,391 (HEK293T) targets (pass + fail). K562-GWPS covers 9,853. KOLF's manifest lists 11,693. | my column-only read of `data/processed/orion/pseudobulk.parquet` and `data/interim/replogle_k562_gwps_bulk_shrinkable.parquet`; audit V7 |
| F27 | Reliability inputs that already exist: Orion pseudobulk has `n_cells, total_umi, median_umi_per_cell, self_log2fc, kd_quality`; Orion guide_level has `n_cells, sum_sq_counts, kd_efficiency`. K562-GWPS bulk has only `target_gene, n_cells, total_t, cpm_axis` (no guide-level data, no kd_efficiency). | parquet schemas |
| F28 | The source-delta contract needs **counts + total_umi + kd_quality + an NTC row** per (dataset, line, context). pc shrinkage blends the target CPM toward the NTC CPM by absolute pseudo-counts scaled by `total_umi`. | `source_delta.py` L38-67 |
| F29 | KOLF is **not** in `configs/datasets.yaml`. A **0-byte placeholder** exists at `data/raw/KOLF/KOLF_data.h5ad` (from the failed 09-16 wget). LOCO excluded KOLF for this reason. | grep of datasets.yaml; `ls data/raw/KOLF`; `loco_benchmark.md` L3 |
| F30 | Orion ingestion precedent: 126 GB streamed in about 3.5 h, on a host with **314 GB** RAM at the time. The finalize step reached about 54 GB RSS. | `reports/phase_3_5_summary.md` L50-61 |

### 2.6 Machine, contexts and history

| # | fact | evidence |
|---|---|---|
| F31 | Machine now: 25 GB RAM, 48 GB swap, 16 cores, 475 GB free of 1,007 GB. | `free -g`, `df -h`, `nproc` |
| F32 | Validation contexts are A = Jurkat, B = RPE-1 and C = an unidentified basal-airway-epithelial-like line. `scripts/identify_context.py` works from control cells only, hard-codes no line names, and can be reused on the D/E/F controls. | `reports/context_identification.md` L3-10 |
| F33 | Leaderboard precedents: per-context m (伊賀の天然水) +0.0011 vs otafuku (0.14833 vs 0.1473); CD4 4th source (houji-cha) 0.1326 vs mugi-cha 0.1398, a confounded build; 2:1:1 → 3:1:1 reweight bundled with the promoter gate, 0.1217 → 0.1231; cpm1.2 0.1362 → 0.1245; GSE314342 as a 4th source PARKED (sign accuracy flat to down). | `submissions_since_1005.md`; `chatgpt_consult_2026-10-13.md` §5-6; memory notes `k562-gwps-vote-underweighted.md`, `MEMORY.md` |
| F34 | The project consult doc states "本番の得点は締め切り前に見えない" (final scores are not visible before the deadline). This verifies that the doc says it, not that the rule exists (see U-G1). | `docs/chatgpt_consult_2026-10-13.md` L67 |

---

## 3. UNVERIFIED claims and how each could be verified

| # | claim | how to verify |
|---|---|---|
| U-G1 | Final-panel (D/E/F) scores are hidden until after 11/5, so 10/24-11/1 "experiments on the final panel" get no score feedback. | Official rules or a `vcc status --json` field on the first final submission (10/23). Decisive for every candidate. |
| U-G2 | The validation leaderboard (A/B/C) stays open after 10/22, and its quota is separate from the final quota. | Official rules or the CLI on 10/22. If it closes, any candidate validation number must exist **before 10/22**. |
| U-G3 | A rebuild at another commit reproduces D byte-for-byte. rehearsal1 showed only ≤1.2e-14 max diff, "not byte-identical", against older intermediates. | Rebuild with flags off at the new commit and compare `d_pb_hashes.json`. Until then, a candidate-vs-baseline diff may carry float noise in D SHAs and seeds-identical renders. |
| U-G4 | A per-context gain on the pb-side D is cancelled by m recalibration (m' ≈ m/g). This follows from the quadratic rule (F20), not from a run. | One calibrate-only run at g ≠ 1 (about 21 min per context), which needs code. |
| U-A1 to U-A9 | KOLF claims U1-U9 in the audit: UMI depth, KD efficiency, viewer value semantics, strong-subset overlap, gene axis, batch/guide/NTC structure, journal status, **final-panel coverage**, D/E/F transfer. | as listed in the audit |
| U-A10 | The KOLF h5ad `.var` uses the same 10x GRCh38-2024-A 38,606-feature order as the viewer, and therefore as Orion. Inferred from F25. | R1 `inspect_dataset.py` in backed mode on the file. |
| U-A11 | KOLF2.1J p53 status, needed for the R3 p53-module check. Not in `configs/cell_lines.yaml`. | Literature, then a `cell_lines.yaml` entry (a human decision). |
| U-A12 | How much of the final 300 the strong subset (1,655 perturbations) covers. If membership were random it would be about 14 % of 11.7k targets, but selection is by strength, so that is not a valid estimate. | `.obs` of the 46.7 GB file, or a published strong-perturbation list. |
| U-A13 | Backed-mode pseudobulk time on the 25 GB box. Linear scaling from Orion (F30) gives about 1.3 h for 46.7 GB and 5.3 h for 189 GB (ESTIMATE); h5ad compression and chunking are unknown. | A timed chunk sample after download. |
| U-B1 | Source-internal reliability (SE from n_cells, kd_efficiency) predicts which source is right where sources disagree. A prior result: SE-based gene-wise shrinkage was no better than a uniform amplitude cut (consult §7.4). | Held-out check on Jurkat/RPE1 real DE, read on **centered** metrics (standing rule), then one validation submission. |
| U-C1 | A control-derived per-context gain adds anything beyond the three per-context control-calibrated mechanisms already in place: m (pb), the NTC-bound clip (CPM) and z-ramp (CPM). | One render-only validation run with pre-registered g. |
| U-C2 | Top-team memo 1's "learned context-conditioned transfer gain" is learned on local perturbation folds, so it is not control-derived. | Memo text (consult §8.2) says "学習した", i.e. learned. Its exact definition is unknown. |

---

## 4. External data required (size, access, approval)

| item | size | access | approval |
|---|---|---|---|
| `KOLF_Strong_Perturbations.h5ad` | 46.72 GB (decimal), MD5 28bcfff0… | figshare+ behind an AWS WAF browser challenge. The user must download in a browser and transfer it into a **new** directory, not `data/raw/KOLF/` (see 0-byte hazard F29), or supply a minutes-scale presigned URL. | Human: heavy_download_allowed is currently false. CLAUDE.md R5 (resumable, checksum-verified) applies. |
| `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB, MD5 afd30fde… | same | Human, plus CLAUDE.md trigger #6 (">200 GB disk"): this file plus processing outputs approaches that line. Free disk is 475 GB, and prep needs ≥80 GB free (`configs/production.yaml` L66). |
| Viewer int8 matrix (`docs/data/panel/all/chunk_*.bin`) | 392.5 MB | GitHub raw | Human. Its meaning is unverified (U3), and it cannot satisfy R1 as written (no `.obs`/`.var`; see V-A1). |
| `configs/datasets.yaml` + `configs/cell_lines.yaml` entries for KOLF | — | local edit | Changes the source registry SHA (F3), so every key changes: a full rebuild. |
| B and C | **none** | — | B and C need no external data. Their inputs exist (F27, the spec's control files). |

---

## 5. Hard vetoes

### Candidate A (KOLF as a 4th source)

- **V-A1 (R1):** No adapter, and no use as a vote source, until `inspect_dataset.py` has run in backed mode on the actual
  h5ad and `docs/dataset_notes/kolf2_1j.md` records the real `.obs`/`.var`. The viewer matrix has no `.obs`/`.var`, so
  using it as a source needs an explicit human ruling. Without that ruling the viewer route is vetoed.
- **V-A2 (R3):** Stop if the KD check fails, i.e. the median self-gene log2FC is not strongly negative. Also stop if the NTC
  two-way split yields more than a handful of significant genes. These checks need counts; viewer values cannot do the
  NTC split.
- **V-A3:** Stop on an MD5 mismatch against the publisher checksum (F24).
- **V-A4 (Safe baseline protection):** Ingestion must never write to any registry path or into existing `data/processed/*`
  or `data/interim/replogle_*` files. These are shared through symlinks by every worktree (F3, F7). Doing so would make
  the Safe baseline's inputs stale. The cache would fail closed, but the safety net's inputs would have changed.
- **V-A5:** No integration that leaves KOLF's weight implicit. `weights.get(s, 1.0)` (F14) would silently give KOLF 1.0
  against 0.6/0.2/0.2, which is about 50 % after normalization. The weight must be pre-registered and fail-closed.
- **V-A6:** A must not be bundled with B, or with any weight change for the existing 3 sources, in one submission. That
  violates the single-variable rule.
- **V-A7 (deadline):** Stop if a validation-panel run and a final-panel full build cannot both finish before the 11/2
  freeze (cost in §7).
- **V-A8 (resources):** Never run ingestion concurrently with any production heavy stage (25 GB RAM; dmat about 18 GiB peak,
  render about 20 GiB, prep about 24 GiB + 35 GiB swap, F23).

### Candidate B (reliability-weighted integration)

- **V-B1:** No weights fitted on validation perturbation outcomes (leaderboard-tuned, or leave-one-out on A/B/C DE such as
  `pds_topline_weights_official.json`) may be carried to D/E/F (brief rule).
- **V-B2:** No bundling with A (same rule as V-A6).
- **V-B3:** With the flag off, the new vote function must reproduce `combine_vote` / `combine_vote_agreement_shrink` exactly
  on stored inputs. Otherwise stop.
- **V-B4:** Do not use asymmetric reliability features as if they were symmetric. K562-GWPS has no guide-level data or
  kd_efficiency (F27), so a feature available for Orion only re-weights by data availability rather than reliability.

### Candidate C (context-conditioned transfer gain)

- **V-C1:** No gain learned on validation perturbation outcomes (V-B1 analogue). It must be a pre-registered function of
  control cells only.
- **V-C2:** No pb-side gain. It is absorbed by m recalibration (F20, U-G4), so it spends a slot on a near no-op.
- **V-C3:** Stop if the gain is not recorded in the calibration artifact `params`, `m_policy.load_and_verify` and the render
  key. F6 shows this hole: a calibration made at another gain would otherwise verify.
- **V-C4:** No change to the across-context mean CPM amplitude. That line is closed: the amplitude search concluded at
  CPM ≈ 0.6, and cpm1.2 regressed (F33). C may only redistribute the gain between contexts, e.g. with the geometric mean
  over contexts fixed at 1.
- **V-C5:** The gain must exclude the self gene, since `cpm_amplitude` also scales the self log2FC (F19). Otherwise C is
  bundled with a knockdown-depth change.

---

## 6. Estimated transfer value for D/E/F

I give no point estimates; the honest magnitude for every candidate is **unknown**. To give a sense of scale only (these
are not predictions), every single-variable leaderboard change since 10/5 moved Overall by −0.021 to +0.0011, and the
recent ones mostly by ±0.001 (VERIFIED, `submissions_since_1005.md`). D/E/F scores may not be observable before the
deadline (U-G1), so any value can only be inferred from A/B/C.

| cand. | direction | magnitude (Overall) | confidence | assumptions and reasoning |
|---|---|---|---|---|
| A | unknown | unknown | very low | Breadth is real: 282/300 on validation (VERIFIED). It does not mean D/E/F coverage (U-A8) or transfer. Orion already covers about 17.4k targets per line (F26), so KOLF mostly adds a **4th vote**, not new coverage (ESTIMATE: few final targets lack all 3 current sources). Cross-line transfer is weak in this project (K562 vs Orion centered cosine ≈ 0; consult §7.3). Earlier 4th-source attempts were negative or neutral (houji-cha −0.0072, confounded; GSE314342 parked; F33). A 4th source also changes unweighted agreement counts on the pb side (F15) and, through the 1.15 × CPM norm rule, pb norms (F18). Its effect is not one mechanism. The upside is plausible only if a D/E/F context is pluripotent-like. That can be checked from controls alone on 10/22 with `identify_context.py` (F32), without any KOLF download. |
| B | unknown, near zero likely | unknown. The only leaderboard-observed weight change was 2:1:1 → 3:1:1, bundled: +0.0014. | low | With 3 sources, B is another re-weighting of a line already swept, where local and leaderboard results disagreed (memory: the NMAE-transfer rule broke). Per-target SE weights rest on a prior that failed: SE shrinkage ≈ uniform shrink (U-B1). Features for K562 are thinner than for Orion (F27, V-B4). Value is higher only if A arrives and B is how its weight is set. |
| C | unknown | unknown. The closest precedent, per-context m (a control/B-calibrated gain), gave +0.0011 (F33). | low | The pipeline already has three per-context control-calibrated amplitude mechanisms: m (pb), the NTC-bound clip (CPM) and z-ramp (CPM) (F16, F20). A pb-side C is absorbed (U-G4). A D-level CPM C is partly undone by clip and z-ramp. Only a render-time CPM C (F19) survives intact, and that sits on the concluded CPM-amplitude line, where NMAE and REACH move in opposite directions (F33). Without D/E/F perturbation data, no ground truth exists to fit the gain formula against. |

---

## 7. Deadline risk

### 7.1 What any change costs (ESTIMATES from F22-F23)

| path | trigger | rebuilt | compute | end to end (+ dry-run, prep, upload) |
|---|---|---|---|---|
| P-full | any commit (F2); any registry file or list change (F3); any change to the `dmat` config section (F4); new spec / release | pairs, dmat_cpm, dmat_pb, prom, nb50, calibrate, render | dmat 4.3-5.7 h + calib/render/validate 0.77-1.0 h | **≈ 5.8-7.9 h** (one overnight) |
| P-render | only the render config changes, with the code **already in the commit** that built D | calibrate, render, validate | 0.77-1.0 h | **≈ 1.5-2.1 h** |

Each run also needs one resource-intensive prep (about 24 GiB + 35 GiB swap; on 10/15-16 each prep needed an explicit
operator approval) and about 25 min of scoring wait (valcheck 16:49 → about 17:15).

A key consequence of F2: **even a render-only candidate costs a full P-full** unless its code is in the same commit as the
D it reuses. The mock cache (git 2745444) is already unusable for any new commit, and for the final spec anyway (F8).

The one way to make render-only candidates cheap needs a human decision, because it puts flag-off candidate code into
the Safe build's commit. I call it "dark launch":

1. Commit the candidate hooks (flags off and provably no-op) in the **same commit X** as the `official_final` adapter,
   before the 10/22 safety-net build.
2. Put candidate settings only in separate config files: committed in X, or kept untracked (F2).
3. Run each candidate in its own worktree, `--run-id` and `--cache-root`.

### 7.2 Calendar mapping (`production_schedule.md`)

| window | machine state (ESTIMATE) | A | B | C |
|---|---|---|---|---|
| 10/17-10/21 (validation leaderboard open, 2/day; Round 2 code status unknown; backup operator deadline 10/21) | free apart from Round 2 work | Only if the 46.7 GB file is on disk and MD5-verified by about **10/18**: R1, adapter and R3 checks (~1-2 days), integration and flags-off equivalence (~0.5-1 day), then one validation P-full. That gives a number around 10/21 at the earliest. **HIGH risk.** | Needs code (~0.5-1 day) + 1 validation P-full. Feasible on machine time, but the ceiling is HOLD (tied to A). | Needs code (~0.5 day) + 1 validation P-full; a render-only re-run per variant is cheap only after that first build. Ceiling: research only. |
| 10/22-10/23 (release; adapter; preflight; **safety net**) | fully booked: 1 P-full + adapter coding | must not displace the safety net | same | Dark-launch decision is due here, since the hooks would have to be in commit X. |
| 10/24-11/1 (9 days; ~2 P-full per day is a ceiling, realistically ~1-1.5 per day) | D-level runs are machine-bound, render-only runs quota-bound | A needs **2 × P-full**: a validation run (only if the validation leaderboard is still open, U-G2) and a final-panel build. That is about 1.5-2 machine-days after ingestion, so ingestion must finish by about **10/28** to make 11/2. | 2 × P-full | 1 × P-full (validation spec at the new commit) + n × P-render |
| 11/2 freeze, 11/3 clean rebuild (P-full from the tag), 11/4 final | booked | Adopting A puts the KOLF artifact into the frozen registry, so the 11/3 rebuild depends on a new data artifact; this needs a reproducibility check. | — | — |

Overall deadline risk:

- **A HIGH.** Externally gated: transfer timing unknown, plus up to two human approvals (heavy download; 189 GB disk
  trigger). It costs two overnight builds plus 2-3 days of ingestion and engineering.
- **B MEDIUM.** No external data, but two overnight builds per test, and its value is tied to A.
- **C LOW-MEDIUM with dark launch, MEDIUM without.** Its value is the most uncertain.

---

## 8. Verdict recommendations (each ≤ ceiling)

| cand. | ceiling | my verdict | one-line reason |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT | **GO_METADATA_ONLY_PREFLIGHT, time-boxed** (equal; stricter by condition) | Integration is feasible: the counts-based h5ad path fits the existing source contract unchanged (F28), and the gene axis maps through Orion's table (F25). But every route needs a human-gated transfer plus two full rebuilds. If the strong-subset file is not on disk and MD5-verified by a pre-registered date (I suggest ≤ 10/24 for the final-panel route, ≤ 10/18 for a pre-release validation route), A should fall to POST_FINAL. The viewer route is not a substitute for R1. |
| B | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY** (equal); **POST_FINAL if A does not reach R3 PASS** (stricter branch) | With only the 3 current sources, B is another re-weighting of a line already swept, with local/leaderboard disagreement. It costs two full D rebuilds per test, and its useful role (setting a new source's weight from control-only or source-internal reliability) exists only if A passes. |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | **POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY** (equal) | On the pb side it is absorbed by m. At D level it is partly undone by clip and z-ramp. Render-time CPM is the only identifiable placement, and it sits on the concluded amplitude line, with no control-only ground truth for the gain. The lightweight research worth doing is on paper: an identifiability note and the V-C3 artifact-field design. |

---

## 9. Open questions for the human

1. **Feedback loop.** Are D/E/F scores visible before 11/5 (U-G1)? Does the validation leaderboard stay open after 10/22, and
   with a separate quota (U-G2)? If both answers are "no", every candidate must have its validation number **before 10/22**.
2. **KOLF transfer.** Will you download `KOLF_Strong_Perturbations.h5ad` (46.72 GB) in a browser and transfer it, and by
   which date? Is the 189 GB full file in scope, given CLAUDE.md trigger #6?
3. **Viewer route.** Is the int8 viewer matrix (no `.obs`/`.var`, no counts, no NTC, 0.04 quantization) acceptable as a
   source under R1 at all, or only as a screening aid (e.g. a self-column KD-sign check)?
4. **Dark launch.** May flag-off candidate hooks go into the same commit as the `official_final` adapter, so that
   render-only candidates reuse the safety-net D? The alternative is to keep the strict policy (git SHA in every key,
   no adoption) and pay a full rebuild per candidate.
5. **4th-source weight.** If A proceeds, what fixed KOLF weight do you pre-register before data is seen (an example form:
   3:1:1:1)? Do you accept that with 4 sources the pb-side agreement shrink changes behaviour (F15) as part of "adding a
   source"?
6. **Placeholder file.** May the 0-byte `data/raw/KOLF/KOLF_data.h5ad` be removed or ignored before any resumable
   downloader runs, so that a "skip if exists" check is not fooled?
7. **Prep approvals.** Does each candidate prep (about 24 GiB + 35 GiB swap) need a per-run approval as on 10/15-16, or can a
   standing watchdog-guarded approval cover the 10/24-11/1 runs?
8. **Backup operator.** Unresolved, deadline 10/21. Without one, overnight serial runs cap the 10/24-11/1 window at about
   1 full build per day.
9. **Cheap A gates on 10/22.** Should these two metadata/control-only gates be pre-registered: KOLF coverage of the final 300
   from the manifest already on disk (`raw_metadata/github_gene_ids.txt`), and `identify_context.py` proximity of the
   D/E/F controls to a pluripotent reference (H1)? They cost minutes and need no KOLF download.
