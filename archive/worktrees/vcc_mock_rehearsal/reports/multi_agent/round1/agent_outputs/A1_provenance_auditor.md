# A1 — Data Provenance & Access Auditor (Round 1, read-only) — 2026-10-16 JST

Focus: Candidate A (KOLF2.1J genome-scale CRISPRi hiPSC atlas as an additional source). B and C are covered briefly.
Labels: **VERIFIED** (checked today against a cited file or a fetch), **UNVERIFIED** (claimed, not checked), **ESTIMATE** (my arithmetic or judgement; assumptions stated).

---

## 1. Scope and method

**What I read**
- Brief: `reports/multi_agent/round1/ROUND1_BRIEF.md` (all of it).
- Audit under review: `kolf_metadata_audit/KOLF_METADATA_AUDIT.md` (V1–V10, U1–U9, external-data table, constraints).
- The audit's raw files: `kolf_metadata_audit/raw_metadata/*` and `coverage_validation_panel.json`.
- Older notes: `/home/user/vcc/docs/dataset_notes/kolf2_1j.md` and `/home/user/.claude/projects/-home-user-vcc/memory/kolf2-1j-blocked-access.md`.
- Project context:
  - `/home/user/vcc/CLAUDE.md`
  - `configs/production.yaml` and `configs/canonical_genes.yaml`
  - `src/vcc2026/harmonize/genes.py`
  - `scripts/build_vcc_submission_v9_3src_gwps.py` (source-delta format)
  - `/home/user/vcc/reports/loco_benchmark.md`
  - `/home/user/vcc/docs/production_schedule.md`
  - memory notes `production-final-pipeline-state.md` and `gse314342-cd4t-source.md`

**What I fetched**
- Fetched 2026-10-16 21:49–21:55 JST.
- Location: `agent_outputs/A1_fetched/` (4.6 MB total), SHA-256 in `A1_fetched/SHA256SUMS.txt`.
- All text or metadata only, each under 5 MB:
  - GitHub API: commit list and repo record.
  - GitHub raw at the pinned commit `8f84531a784f24b14d7e2c9b80c375d7e78fd46c`:
    - the 4 viewer build scripts under `psp/notebooks/mde_webapp/webapp_build/`
    - `build_mde_webapp.ipynb` (8.6 KB)
    - `docs/js/main.js`, `docs/index.html`, `docs/data/mde.json` (111 KB)
    - `psp/{pp,utils,de,qc}/*.py`
    - `LICENSE`
    - `input_files/pan_genome_feature_reference.csv` (3.9 MB)
    - `NTC_sgRNA_whitelist.txt`
  - bioRxiv API (`details`, `pubs`) and Crossref record for 10.1101/2024.11.03.621734.
  - The preprint's JATS full-text XML (324 KB).
- **No `.h5ad`, no `chunk_*.bin`, no `topk.json` was downloaded.**

**Access probes (no body bytes of any data file were transferred)**
- HEAD on `raw.githubusercontent.com/.../docs/data/panel/all/chunk_{0,4}.bin`.
- GET to `ndownloader.figshare.com/files/64650852` **without following the redirect**. The 302 body is 0 bytes.
- HEAD with redirect following, for files 64650852 and 64650261.

**What I recomputed**
- Recomputed with `python3 -I`; the venv python with `-I` was used only for the project's own Orion parquet.
- Scripts are in the session scratchpad, not in the evidence directories.
- Quantities:
  - panel coverage, by 3 independent routes
  - viewer coverage
  - viewer byte size
  - GB/GiB conversions
  - overlap of the strong set with the panel
  - viewer gene axis vs Orion GRCh38-2024-A and vs the VCC 18,533 axis
  - git-blob SHA-1 of the audit's raw copies vs the commit tree

---

## 2. VERIFIED facts used

### 2a. Audit claims I confirmed

| # | fact | evidence |
|---|---|---|
| F1 | Figshare+ 27261219 v1, DOI 10.25452/figshare.plus.27261219.v1. Published 2026-05-18, modified 2026-06-10. `is_public: true`, `download_disabled: false`, license **CC BY 4.0**. Related material is the bioRxiv preprint 10.1101/2024.11.03.621734 (IsSupplementTo). | `raw_metadata/figshare_article_27261219.json` |
| F2 | Exact file sizes in bytes. Publisher MD5 is present and supplied = computed for every file.<br>• Full file `KOLF_Pan_Genome_QC_Filtered.h5ad` (id 64650261, md5 afd30fde…): 189,393,177,972 B = **189.39 GB = 176.39 GiB**<br>• Strong file `KOLF_Strong_Perturbations.h5ad` (id 64650852, md5 28bcfff0…): 46,718,752,086 B = **46.72 GB = 43.51 GiB**<br>• Chromatin-modifier pilot: 4.64 GB (4.32 GiB); its strong subset 1.53 GB<br>• Metabolic-enzyme pilot: 6.98 GB (6.50 GiB); its strong subset 1.33 GB<br>• Record total 250.59 GB | same (I recomputed it) |
| F3 | All 7 raw GitHub copies in `raw_metadata/` are **byte-identical to commit 8f84531a** (git blob SHA-1 match). That commit is the current HEAD of `main`, last push 2026-06-27. | `raw_metadata/github_repo_tree.json`, `A1_fetched/api_commits.json`, `api_repo.json` |
| F4 | **Validation-panel coverage is 282/300, reproduced 3 ways**, with the same 18 genes missing (CHKB … ZC2HC1A) each time:<br>(a) symbol match against `gene_ids.txt`<br>(b) panel symbol → Ensembl via the project's own rule (Orion `gene_metadata.parquet`, unique symbols; all 300 resolve) → Ensembl in `gene_ids.txt`<br>(c) `target_gene_name` in the guide feature reference | `/home/user/vcc/data/external/vcc_2026_controls/pert_counts.csv`, `raw_metadata/github_gene_ids.txt`, `A1_fetched/gh_..._pan_genome_feature_reference.csv` |
| F5 | **Viewer coverage is 273/300**, with the same 27 missing genes as the audit. Viewer: 10,167 perturbations (no NTC row) × 38,606 genes. 10,167 × 38,606 = **392,507,202 B** = 4 × 96,515,000 + 6,447,202, matching the tree sizes. | `raw_metadata/github_docs_data_panel_all_meta.json`, `github_repo_tree.json` |
| F11 | README: DE uses pseudobulk DESeq2. The authors' notebooks need 32 cores / 256 GB "will suffice"; 64 cores / 1 TB is "recommended, if available" for the full set. | `raw_metadata/github_README.md` |
| F17 | Repo code is **MIT** ("Copyright (c) 2025 y-doctor"; GitHub spdx MIT). | `A1_fetched/gh_LICENSE`, `api_repo.json` |

### 2b. New facts not in the audit

**Manifest and guide counts**

| # | fact | evidence |
|---|---|---|
| F6 | `gene_ids.txt` has 11,693 rows: **11,691 ENSG target genes + 2 control rows ("Non-Targeting", "NTC")**. No duplicate symbols or IDs, no version suffixes. | `raw_metadata/github_gene_ids.txt` |
| F7 | Guide feature reference: 35,989 guides. 11,691 targets (11,670 with 3 guides, 11 with 2, 10 with 1) and **947 "Non-Targeting" guides**. The targets are exactly the `gene_ids.txt` set. The NTC whitelist has 236 entries. | `A1_fetched/gh_..._pan_genome_feature_reference.csv`, `gh_..._NTC_sgRNA_whitelist.txt` |

**What the viewer values are**

| # | fact | evidence |
|---|---|---|
| F8 | **Viewer values are NOT log2FC.** `build_panel_all_perts.py` reads `zscore_filt_log1p.parquet` (genes × perts), drops NTC, and writes `int8 = clip(round(z/0.04), -127, 127)`. The range is therefore **±5.08, not ±5.12** (audit U3). Docstrings and UI labels call the values "mean NTC z" / "NTC z-score". The UI describes the universe as "post-basic-QC universe of all perturbations". | `A1_fetched/gh_..._build_panel_all_perts.py` lines 22–50; `gh_..._build_perts_topk.py` lines 5–8; `gh_docs_js_main.js`; `gh_..._build_cluster_summaries.py` line 23 |
| F9 | The repo's z-normalisation helper `relative_z_normalization` z-scores each gene against the NTC mean and SD **per batch** and clips at ±10. Its use for the viewer parquet is **not** shown (see U-A3). | `A1_fetched/gh_psp_utils_utils.py` lines 215–280 |

**The strong-perturbation list**

| # | fact | evidence |
|---|---|---|
| F10 | `docs/data/mde.json` holds **1,655 perturbations**, which `build_cluster_summaries.py` calls "strong perts". That count matches figshare's "1655 Strong Perturbations". **Only 55/300 validation-panel targets are in it.** Its per-pert `n` (n DEGs) has median 14 and **min 2** over all 1,655; the panel's 55 have median 17. Per-pert `e` is the energy distance vs NTC. | `A1_fetched/gh_docs_data_mde.json`; field meaning from `gh_docs_js_main.js` / `gh_docs_index.html` |

**Preprint statements** (bioRxiv v1 and v2, both dated 2024-11-04; JATS XML)

| # | fact | evidence |
|---|---|---|
| F12 | • 11,739 targeted genes, 3 sgRNAs/gene, **478 NTC sgRNAs**.<br>• **Median >5,000 UMI/cell** (genome-scale); the discussion says "median 5000 UMIs per cell".<br>• The chromatin-modifier pilot is **median >20,000 UMI/cell**.<br>• cellranger v8.0.0 with **GRCh38-2024-A**.<br>• Cells without exactly 1 sgRNA are removed.<br>• 88% of perts have >100 cells; 81% reach >30% mean KD.<br>• KRAB-ZIM3-dCas9; 3 experimental batches. | `A1_fetched/biorxiv_v2_source.xml` |
| F13 | The preprint's downstream filter keeps sgRNAs with ≥30% KD **and keeps only cells more deviant than 75% of core NTC cells from the same batch**. After that it requires ≥25 cells, then runs DESeq2 against core NTCs. "Strong" means ≥10–25 DEGs; the pilot figures say ≥25. This is a **response-based cell selection**. | same |
| F14 | Figshare describes the full file as "basic single QC (dead cell qc; up to Extended Data Fig. 2d)", i.e. **before** the F13 filters. The strong file is a subset of 1,655 strong perts + NTC, with all features and `.var['Feature_Selected']`. | `raw_metadata/figshare_article_27261219.json` |

**Licence and journal status**

| # | fact | evidence |
|---|---|---|
| F15 | **Journal status: none linked as of today.** The bioRxiv `details` API has `published: "NA"` for v1 and v2. The `pubs` API returns "no articles found for published version". Crossref `relation` is `{}`. | `A1_fetched/biorxiv_api_details.json`, `biorxiv_api_pubs.json`, `crossref_preprint.json` |
| F16 | The **preprint text is CC BY-NC-ND 4.0**, which differs from the CC BY 4.0 dataset licence. | `A1_fetched/biorxiv_api_details.json` (`license: cc_by_nc_nd`); JATS licence statement |

**Gene axis**

| # | fact | evidence |
|---|---|---|
| F18 | The **viewer gene axis is positionally identical to Orion's GRCh38-2024-A `gene_metadata.parquet`** (38,606 genes): 38,584 positions match exactly, and the other 22 differ only by `make_unique` suffixes (e.g. `LINC01115-1`). All 12,962 ENSG-named viewer genes are Orion IDs. Consequences: all **18,102/18,102** VCC-axis genes that the project's map resolves to Ensembl are on the viewer axis, and 18,106/18,533 match by exact symbol. The 431 VCC symbols the project cannot resolve are a project-wide limitation, not a KOLF one. | `/home/user/vcc/data/raw/orion/metadata/gene_metadata.parquet`, `configs/canonical_genes.yaml`, `meta.json`, `gene_names.csv` |

**Access state today**

| # | fact | evidence |
|---|---|---|
| F19 | **Access state has changed since 2026-09-16.**<br>• A plain curl GET to `ndownloader.figshare.com/files/64650852` returned **HTTP 302 to a presigned S3 URL (`X-Amz-Expires=10`), with no `x-amzn-waf-action` header**.<br>• HEAD-follow to S3 returned 403. That is expected, because a presigned URL is signed for GET only, so this result is **inconclusive**.<br>• GitHub raw viewer chunks: HTTP 200, `accept-ranges: bytes`, content-length matches the tree. | probe outputs in section 1; reproducible with the commands described there |

**Local state, registries and machine**

| # | fact | evidence |
|---|---|---|
| F20 | `/home/user/vcc/data/raw/KOLF/KOLF_data.h5ad` is a **0-byte file** (2026-09-16 16:06 JST). Next to it, `wget-log` shows an S3 attempt on file **64650852 (strong)** that ended in HTTP 400. The 0-byte state is already recorded in `reports/loco_benchmark.md` line 3 and `reports/self_best_checksums.md` ~line 2557. | `ls`/`stat`; `wget-log` (signature parameters redacted when read) |
| F21 | KOLF has **no entry in `/home/user/vcc/configs/datasets.yaml`**. KOLF2.1J is **not in `configs/cell_lines.yaml`**, so it has no p53 status for R3. | grep over `/home/user/vcc/configs`, `vcc_mock_rehearsal/configs` |
| F22 | Machine: RAM 25 GiB, swap 48 GiB. `/` has 475 GB free of 1007 GB. `/tmp` is a 13 GB tmpfs. | `free -g`, `df -h` |

**Production pipeline facts relevant to A**

| # | fact | evidence |
|---|---|---|
| F23 | Production sources are per-target **CPM log2FC delta vectors with absolute-pseudocount shrinkage toward the source's own NTC CPM** (pseudocounts 1e5 for CPM and 3e5 for the pb pass), which **requires pooled counts**. K562 already enters as a summary-level "bulk reconstruction". | `scripts/build_vcc_submission_v9_3src_gwps.py` lines 68–117; `configs/production.yaml` `dmat` |
| F24 | Costs in `production.yaml` estimates:<br>• dmat_cpm 9,596 s + dmat_pb 11,075 s (≈5.7 h), render 3,680 s<br>• peak RAM: dmat 20 GiB, prep 61 GiB<br>In the 2026-10-15 mock, dmat_cpm peaked at 18.2 GiB RSS + **5.0 GiB swap**, over the 4 GiB STOP rule, with 3 sources. | `configs/production.yaml` `estimates`; memory `production-final-pipeline-state.md` |

**Precedent from earlier source additions**

| # | fact | evidence |
|---|---|---|
| F25 | **LOCO with an added pluripotent source (+H1)** moved held-out cosine by at most 0.0015: K562 0.0490→0.0504, HCT116 0.0155→0.0157, HEK293T 0.0155→0.0156. +CD4 moved it by a similarly small amount. | `/home/user/vcc/reports/loco_benchmark.md` |
| F26 | The **CD4T source (291/300 coverage, MIT, with a DE-stats vehicle) was PARKED**: sign accuracy was flat to down in all 4 cells. | `MEMORY.md` index line; `gse314342-cd4t-source.md` |

---

## 3. UNVERIFIED claims and how to verify each

### 3a. Errors, overclaims and missing caveats in `KOLF_METADATA_AUDIT.md`

| # | audit text | finding | label |
|---|---|---|---|
| E1 | "raw copies + SHA-256 in `raw_metadata/`" | **No SHA-256 file exists** in `raw_metadata/` or `kolf_metadata_audit/`. Provenance can still be pinned via git blob SHA-1 to commit 8f84531a (F3), but the audit never names that commit. | VERIFIED error |
| E2 | "a few hundred KB in total" | `raw_metadata/` totals 1,027,539 B (≈1.0 MB). Minor. | VERIFIED |
| E3 | V7 "11,693 rows (symbol, Ensembl)" | 2 of the rows are control labels, so there are 11,691 targets (F6). The audit does not reconcile this with **11,739** (figshare/preprint), **11,692** (webapp `index.html` text and the old note), **10,167** (viewer) or **1,655** (strong). The NTC guide count also conflicts: 478 in the preprint vs 947 in the feature reference (F7). | VERIFIED counts; reconciliation UNVERIFIED |
| E4 | U3 "clipped ±5.12 at scale 0.04" and "values unknown" | The clip is **±5.08** (F8). The values are **per-perturbation mean NTC z-scores of log1p data**, not log2FC or DESeq2 LFC. U3 is mostly resolved at code level; what remains open is listed as U-A3 below. | VERIFIED |
| E5 | U4 "the strong list is not in the repo" | **Wrong.** `docs/data/mde.json` has 1,655 strong perts (F10). Panel overlap is **55/300**, so the 46.7 GB strong file probably serves only ~18% of the validation panel. That is the most consequential missing finding. | VERIFIED overlap; identity with the figshare subset is UNVERIFIED (see U-A4) |
| E6 | U1 "median >5,000 UMI/cell … needs the h5ad or the paper" | The preprint states it (F12). It is still not measured by us. The missing caveat: at ~5k UMI/cell, KOLF would be **the shallowest source** against the 20k VCC reference depth. CLAUDE.md depth table: Orion 29.6k, Replogle 13.4k, Nadig 10.2k/15.6k. | VERIFIED as an author claim |
| E7 | U5 gene axis "needs `.var`" | At metadata level the viewer axis is GRCh38-2024-A, identical to Orion (F18). For the h5ad files, `.var` still needs R1 inspection. | VERIFIED for the viewer |
| E8 | External-data table: "figshare download is blocked by an AWS WAF browser challenge" | This **repeats the 2026-09-16 observation without re-testing**. Today the ndownloader returned a normal 302 with no WAF header (F19). Whether the S3 GET succeeds is untested. | VERIFIED that the claim is stale |
| E9 | (omissions) | The audit omits all of the following:<br>• the preprint's **response-based cell filtering** (F13), which biases any "filtered" product<br>• the preprint's **CC BY-NC-ND** licence (F16)<br>• the 0-byte local `KOLF_data.h5ad` (F20)<br>• that KOLF is missing from `datasets.yaml` and `cell_lines.yaml` (F21)<br>• that the viewer has **no NTC row** (F8), so the R3 NTC split check is impossible on the viewer route<br>• that the README's data link is a figshare **private share link** (`figshare.com/s/ee85bb…`), not the DOI | VERIFIED |
| E10 | V6 "(1 TB for the full set)" | The README says 1 TB is "recommended, if available" and "256 GB will suffice", and this refers to the authors' **in-memory notebooks**. It says nothing about a backed or chunked pseudobulk pass. | VERIFIED nuance |

### 3b. Discrepancies between the older notes (`kolf2_1j.md`, memory note) and the raw evidence

1. **Sizes are GiB labelled as "GB".**
   - "176 GB / 43.5 GB" are GiB values; the decimal figures are 189.39 / 46.72 GB.
   - The same table then gives the pilots in **decimal** GB (4.6 / 7.0; in GiB they are 4.32 / 6.50), so units are mixed within one table.
   - The memory note repeats "176GB / 43.5GB". VERIFIED (F2).
2. **"Nature Biotechnology 2026" is unsupported.** bioRxiv and Crossref show no published version (F15). The figshare text uses journal-style "Extended Data Fig. 2d", which is a weak hint only. UNVERIFIED.
3. **"11,692 with a resolvable gene_id" is off by one.** There are 11,691 ENSG rows. 11,692 is the `wc -l` count, because the file has no trailing newline, or the `index.html` figure. VERIFIED.
4. **"Full raw file needs ~1TB RAM" overstates the README** (E10).
5. **The presigned-URL file id differs.** The note says `/64650261/` (full). The surviving `wget-log` shows `/64650852/` (strong). Perhaps several attempts were made; only the last log survives. VERIFIED log content.
6. **"Every … endpoint returns an AWS WAF challenge" was not reproduced today** (F19).
7. **"median >5,000 UMI/cell" is confirmed as an author claim** (F12).
8. **Strong-file overlap, "NOT yet checked", is now ~55/300** at metadata level (F10). UNVERIFIED identity.

### 3c. Still-unverified KOLF claims and how to close each

| # | claim | how to verify (cost) |
|---|---|---|
| U-A1 | The S3 GET actually succeeds from this machine (no WAF, no 403). | One approved attempt: `curl -L` with a `Range: bytes=0-1023` header. This transfers h5ad bytes, so it **needs approval**. Alternatively, a browser download by the human. |
| U-A2 | The h5ad `.obs`/`.var` names, X layout (CSR/CSC/dense), layers, cell counts per target, batches, NTC counts. The repo code uses `perturbed`, `batch`, `gene_target` and `n_UMI_counts`, but **R1 forbids relying on code defaults**. | `scripts/inspect_dataset.py` in backed mode on the real file, then `docs/dataset_notes/kolf2_1j.md`. A cheaper but untested option is remote HDF5 header reads over HTTP Range (few MB, approval). |
| U-A3 | Exactly how `zscore_filt_log1p.parquet` was built: which cells (deviance-filtered or not), per-batch or global z, mean over cells, and the selection of the 10,167. | `psp/notebooks/Pan_Expressed_Genome_Analysis/KOLF_Perturbation_Atlas_Data_Analysis.ipynb` (48.7 MB) or `..._Filtering.ipynb` (15.7 MB). Both are text but **over the 5 MB limit**, so fetching them needs approval. |
| U-A4 | `mde.json`'s 1,655 = figshare's 1,655 strong subset. The count matches, but `n` DEGs min = 2 conflicts with the ≥10–25 rule. | `.obs` of the strong file, or the analysis notebook. |
| U-A5 | Per-target KD in KOLF for panel targets (R3 KD check). The aggregate "81% >30%" is an author claim. | Either self-gene z in viewer rows (~10.5 MB Range fetch, approval) or h5ad counts. |
| U-A6 | p53 status of KOLF2.1J (needed for the R3 p53 module check). | Literature or provider datasheet, then `cell_lines.yaml`. Human decision. |
| U-A7 | **Final D/E/F panel coverage and cell types.** | On 10/22, run the same three list joins on data already on disk: `gene_ids.txt`, viewer `meta.json` perts, `mde.json`. This takes minutes. |
| U-A8 | Whether the VCC 2026 rules allow external data, and whether they require disclosure or attribution. | Read the official rules. `production_schedule.md` already lists "check the official rules before 10/22". |

---

## 4. External data required

None of these is approved now. Under the brief, `heavy_download_allowed` and `implementation_allowed` are both false.

**1. Strong subset, `KOLF_Strong_Perturbations.h5ad`**
- Size: 46.72 GB (43.51 GiB).
- Access: Figshare+. A 302 was seen today; the GET is untested (U-A1). Fallback is a browser download plus `rsync`.
- What it gives:
  - Raw single cells for 1,655 strong perts + NTC: counts, NTC, all features.
  - **~55/300** validation coverage (ESTIMATE via `mde.json`).
  - Cells are probably response-filtered (F13; UNVERIFIED for this file).
- Approval and gates: human approval for the download; R1 inspect; R5 resume + MD5.
- Feasibility:
  - Disk is OK (F22).
  - RAM is OK only for a backed, row-chunked pass. This holds **if X is CSR** (UNVERIFIED).
  - A per-target count accumulator over 1,656 × 38,606 int64 is ≈0.51 GB (ESTIMATE, arithmetic).

**2. Full file, `KOLF_Pan_Genome_QC_Filtered.h5ad`**
- Size: 189.39 GB (176.39 GiB).
- Access: same as above.
- What it gives:
  - The only route that is both **pipeline-compatible** (counts → CPM log2FC + pseudocount, F23) and **unfiltered** (F14).
  - 282/300 validation coverage by manifest.
  - Depth ~5k UMI/cell.
- Approval and gates: human approval. CLAUDE.md "human judgment" item 6 (disk over 200 GB) is likely triggered once intermediates are added (ESTIMATE). R1, R5.
- Feasibility:
  - Disk is OK (475 GB free).
  - A chunked pass over 189 GB is I/O-bound, probably hours (ESTIMATE; bandwidth and storage throughput unmeasured).
  - Accumulator: ≈93 MB if restricted to ~300 targets + NTC; ≈3.6 GB for all targets (ESTIMATE, arithmetic).

**3. Viewer matrix, `docs/data/panel/all/chunk_*.bin`**
- Size: 392.5 MB in total. Only **273 rows × 38,606 B ≈ 10.5 MB** are needed, fetched by HTTP Range (VERIFIED `accept-ranges`).
- Access: GitHub raw, HTTP 200.
- What it gives: per-pert mean NTC z (log1p) at a 0.04 step, ±5.08 clip, no NTC row. It is **not convertible to CPM log2FC** without per-gene NTC mean and SD, which are not shipped. It is usable as **sign/direction only** (ESTIMATE). It may be filtered (U-A3).
- Approval: human approval (Round 1 forbids chunks).
- Feasibility: trivial (≈1.6 GB as float32 for the full matrix).

**4. Analysis notebooks (48.7 MB + 15.7 MB)**
- Access: GitHub raw.
- What they give: the definition of `zscore_filt_log1p` and of the 10,167 / 1,655 selections.
- Approval: needed because they exceed the 5 MB limit.
- Feasibility: trivial.

**5. Remote HDF5 header inspection of either h5ad**
- Size: a few MB (ESTIMATE).
- Access: HTTP Range through re-signed redirects. Feasibility is UNVERIFIED given the 10-second expiry.
- What it gives: R1 facts (U-A2) without the full download.
- Approval: needed, because it reads h5ad bytes.

**Licensing and attribution duties**

| item | licence | duties |
|---|---|---|
| Data (figshare) | CC BY 4.0 (VERIFIED) | Credit Doctor, Nourreddine, Mali (2026), DOI 10.25452/figshare.plus.27261219.v1, link the licence, state changes (e.g. "pseudobulked / re-normalised / thinned"). No added restrictions. Record this in `datasets.yaml` and in any write-up. |
| Repo files (gene manifest, feature reference, viewer data) | MIT (VERIFIED) | If copied into our repo, keep the MIT notice. Because the viewer data are derived from the CC BY data, attribute the dataset as well (conservative ESTIMATE). |
| Preprint text | CC BY-NC-ND 4.0 (VERIFIED) | Cite it. Do not redistribute adapted text or figures. My local copy `A1_fetched/biorxiv_v2_source.xml` should **not be committed or published**. |

`data/raw/` stays out of git (R5).

---

## 5. Hard vetoes

**Candidate A**

1. **R1 veto.** No adapter, source-delta code or integration until `inspect_dataset.py` has run on the real file and `docs/dataset_notes/kolf2_1j.md` records the actual `.obs`/`.var`, X format and reference. This also applies to the viewer route: an equivalent recorded inspection of `meta.json` plus row statistics comes first.
2. **R5 veto.** Any download must be resumable and **MD5-verified against the publisher values** (F2). Reads must be backed or chunked, never `sc.read_h5ad` on a whole file. The stale **0-byte `data/raw/KOLF/KOLF_data.h5ad`** must be resolved by a human first. A skip-if-exists downloader would treat it as present, and its name matches no publisher file.
3. **Access veto.** If a WAF or bot challenge reappears, no programmatic circumvention: the browser and human path only. Also stop if access does not match a `datasets.yaml` entry (CLAUDE.md human-judgment item 1, F21).
4. **R3 veto.** Stop if the KD check fails (median self-target response not strongly negative). Stop if the NTC split check fails; this is impossible on the viewer route because there is no NTC (F8), so the viewer route cannot fully pass R3.
5. **Representation veto.** No use of the viewer z-matrix as an **amplitude** source. Conversion to CPM log2FC would need invented per-gene NTC parameters. Sign-only use would be a *different mechanism* from the existing CPM-delta sources, and must be pre-registered as such.
6. **Selection-bias veto.** If the chosen product turns out to be built from deviance-filtered cells (F13), do not mix it with the unfiltered sources without an explicit pre-registered correction.
7. **Resource veto.** Stop if the rebuild with an added source exceeds the existing swap STOP rule. dmat_cpm is already at 5.0 GiB swap with 3 sources (F24).
8. **Disk veto.** Stop if data/ usage would pass 200 GB without human sign-off (CLAUDE.md item 6).
9. **Schedule veto.** Stop if A cannot land as one single-variable experiment before the 11/2 freeze.
10. **Rules veto.** Stop if the VCC 2026 rules forbid external data (U-A8).

**Candidate B**
- Veto while no new source has passed R1/R3 plus a reliability check. That is the ceiling's own condition, and A is nowhere near it.
- Also veto reliability weights tuned on validation A/B/C rather than derived from controls or source-internal statistics (standing rule).

**Candidate C**
- Veto if the per-context gain is fitted on validation A/B/C scores rather than derived from control cells (standing rule).
- Outside my provenance focus; nothing else found.

---

## 6. Estimated transfer value for D/E/F

**Candidate A**
- **Direction: unknown. Magnitude in Overall: unknown. Confidence: low.**
- Points of evidence:
  - (a) Earlier source additions moved LOCO held-out cosine by ≤0.0015, +H1 being the lineage-closest analogue (F25). The high-coverage CD4T source was parked with no sign-accuracy lift (F26). The project also notes that local results have disagreed with the leaderboard.
  - (b) At metadata level, KOLF has a strong response for only **55/300** validation targets (F10). Most panel targets are weak in KOLF.
  - (c) The cells are shallow at ~5k UMI/cell (F12).
  - (d) hiPSC is a distinct lineage, and the D/E/F cell types are unknown until 10/22.
  - (e) The cheap route (viewer) gives sign only and may be biased (F8, F13).
- Assumptions: the final panel looks like the validation panel, and the source enters through the existing vote with one variable changed.
- I do not put a number on it.

**Candidate B**
- Unknown. It depends on a qualified new source. Today none qualifies (A unresolved), so it is unknown and zero-scope for now.

**Candidate C**
- Unknown from my evidence. It does not depend on external data, so it has no provenance risk.

---

## 7. Deadline risk

All of these are ESTIMATES unless cited.

**Candidate A: high**
- Critical path:
  1. Approval.
  2. Download, with bandwidth unmeasured. 46.7 GB is likely tens of minutes to hours; 189 GB is likely hours.
  3. R1 inspection and notes.
  4. Adapter plus R3 tests (pseudobulk, KD, NTC split, p53 status still to be sourced). Days of engineering, not hours.
  5. Source-delta build.
  6. dmat rebuild ≈5.7 h (F24), render ≈1 h, prep 15–47 min, upload ~12 min.
  7. One submission slot.
- The 10/22–23 first final-panel safety-net run occupies the same serial 25 GB box.
- To land as a single-variable experiment before the **11/2 freeze**, the data and adapter would have to be ready by roughly the end of October.
- Starting after 10/22 makes that tight. Starting before 10/22 means building against an unknown panel.
- Memory headroom is already marginal (F24).
- Risk to the **11/4 final: none, as long as A stays out of the frozen baseline.**

**Candidate B: high, chained to A.** No work is possible until a source qualifies.

**Candidate C: low data risk.** Its schedule risk depends on implementation; not assessed by me.

---

## 8. Verdict recommendation per candidate (≤ ceiling)

| candidate | ceiling | my recommendation | one-line reason |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT | **GO_METADATA_ONLY_PREFLIGHT (= ceiling), scoped down.** | The metadata preflight is now essentially complete. The only further metadata step worth doing is the 10/22 three-list coverage join against the final panel (minutes, no download). **Drop the 46.7 GB strong file as a path** (~55/300, likely response-filtered). Any data escalation needs explicit human approval of one named route, and should come after 10/22. |
| B | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY (= ceiling)** | No candidate source has passed R1/R3, and A's realistic routes are either sign-only (viewer) or heavy (189 GB). |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | **POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY (= ceiling)** | Outside my provenance focus; I found nothing that justifies loosening it. |

---

## 9. Open questions for the human

1. **Access re-test.** Today the figshare downloader gave a normal 302 with no WAF challenge (F19). May we run **one** approved minimal test, a `Range: bytes=0-1023` GET, to confirm the S3 leg works? Or do you prefer to keep the browser-and-rsync path?
2. **Which route, if any, after 10/22?**
   - (a) Full 189 GB: pipeline-compatible, unfiltered, heavy, likely trips the 200 GB disk gate.
   - (b) ~10.5 MB Range fetch of the viewer rows for panel targets: sign only, no NTC, possibly filtered. Good for a cheap R3 KD sanity look; not a drop-in source.
   - (c) None.
   The 46.7 GB strong file is not recommended.
3. **Rules.** Do the VCC 2026 rules permit external data for the final, and is disclosure or attribution required? (U-A8)
4. **Local file.** May the stale 0-byte `/home/user/vcc/data/raw/KOLF/KOLF_data.h5ad` (and its `wget-log`) be removed or renamed before any download? I did not touch it.
5. **Registry entries.** Before any download, should KOLF get entries in `configs/datasets.yaml` (DOI, URL, CC BY 4.0, MD5s) and `configs/cell_lines.yaml` (KOLF2.1J; p53 status from which source)?
6. **10/22 decision rule.** Please pre-register a rule now, e.g. "proceed only if final-panel coverage in {manifest, viewer, strong} ≥ X and at least one D/E/F context is pluripotent-like". The thresholds are yours to set; I propose none.
7. **Note corrections.** Should `docs/dataset_notes/kolf2_1j.md` and the memory note be corrected later? Items: GiB/GB units, the "Nature Biotechnology" claim, 11,691 vs 11,692, the WAF status, the strong overlap of ~55/300, the response-filtering caveat, and the preprint's CC BY-NC-ND licence. I made no edits.
8. **Licensed copy in the worktree.** `A1_fetched/biorxiv_v2_source.xml` is a CC BY-NC-ND copy sitting inside a git worktree. Keep it out of any commit or publication, or delete it after Round 1?
