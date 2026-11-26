# KOLF2.1J metadata / provenance audit (Round 1, metadata only) — 2026-10-16

Scope: candidate A initial verdict GO_METADATA_ONLY_PREFLIGHT. Only public metadata was fetched (figshare API record,
GitHub tree/README/indexes, a few hundred KB in total; raw copies + SHA-256 in `raw_metadata/`). **No data file was
downloaded** (no h5ad, no viewer chunk). heavy_download_allowed: false, implementation_allowed: false.

## VERIFIED (fetched today, or recomputed from fetched metadata)

| # | fact | evidence |
|---|---|---|
| V1 | Figshare+ article 27261219, DOI 10.25452/figshare.plus.27261219.v1, "A genome-scale CRISPRi perturbation atlas of human induced pluripotent stem cells", authors Doctor, Nourreddine, Mali; published 2026-05-18, modified 2026-06-10, version 1 | `raw_metadata/figshare_article_27261219.json` |
| V2 | `is_public: true`, `download_disabled: false`; license **CC BY 4.0** | same |
| V3 | Description: CRISPRi Perturb-seq in **KOLF2.1J hiPSC**, **11,739 perturbed genes**, **>2.5 million cells**; references bioRxiv 10.1101/2024.11.03.621734 | same |
| V4 | Files (decimal GB) with publisher MD5: `KOLF_Pan_Genome_QC_Filtered.h5ad` 189.39 (md5 afd30fde…), `KOLF_Strong_Perturbations.h5ad` 46.72 (1655 strong perturbations + NTC, all features, `.var['Feature_Selected']`; md5 28bcfff0…), chromatin-modifier pilot 4.64 / strong 1.53, metabolic-enzyme pilot 6.98 / strong 1.33 | same |
| V5 | Full file = "basic single-cell QC (dead-cell QC)" only; the strong subset is a further selection | same (description) |
| V6 | Analysis repo y-doctor/KOLF2.1J_Perturbation_Cell_Atlas: MIT-licensed code; DE by pseudo-bulk DESeq2; authors recommend 32 cores / 256 GB RAM (1 TB for the full set) | `raw_metadata/github_README.md` |
| V7 | Target manifest `gene_ids.txt`: 11,693 rows (symbol, Ensembl) | `raw_metadata/github_gene_ids.txt` |
| V8 | **Validation-panel coverage 282/300** by symbol and by Ensembl ID (same result both ways); 18 missing: CHKB, DTNBP1, EPHB2, IFNGR2, IL10RB, LENG1, MTM1, PBLD, PSMB9, RSRC1, SNRK, STK3, TBC1D19, TBCK, TESK2, TRIP4, TTBK2, ZC2HC1A — identical to the 2026-09-16 note | `coverage_validation_panel.json` |
| V9 | The repo also ships web-viewer data: `docs/data/panel/all/` = 5 chunks, 392.5 MB total, `meta.json` says **10,167 perturbations × 38,606 genes, 1 byte per value, scale 0.04** (an int8-quantised matrix); `docs/data/perts/topk.json` (22 MB), `genes/topk.json` (79 MB), `clusters/means.bin` (3.6 MB) | `raw_metadata/github_repo_tree.json`, `github_docs_data_panel_all_meta.json`, `github_docs_data_perts_index.json` |
| V10 | Viewer perturbations cover **273/300** of the validation panel (27 missing: the 18 above + BCL6, CARM1, DCAF16, GLI3, NUP37, PHF23, PI4KB, SYVN1, UPF3B) | `coverage_validation_panel.json` |

## UNVERIFIED (claims we cannot check without data or the paper)

| # | claim | why unverified / how to verify |
|---|---|---|
| U1 | "median >5,000 UMI/cell" (2026-09-16 note) | not in the figshare record; needs the h5ad `.obs` or the paper |
| U2 | Knockdown efficiency / on-target repression in KOLF2.1J for our panel targets | needs per-cell target expression (h5ad) — the R3 KD check |
| U3 | What the viewer matrix values are (log2FC? z-score? DESeq2 LFC? clipped ±5.12 at scale 0.04?) and how the 10,167 perturbations were selected | needs the viewer code / `meta.json` semantics or the data; int8 at step 0.04 also limits precision |
| U4 | Overlap of the 1,655 "strong perturbations" with our panel | the strong list is not in the repo (the `k562_strong_perturbations.txt` there is K562's, 1,973 genes); needs the subset's `.obs` |
| U5 | Gene axis / reference genome version of the expression matrix (38,606 features incl. lncRNA/Ensembl-only names) vs the VCC 18,533 axis | needs `.var` (R1 inspect) |
| U6 | Batch / guide structure, NTC count, cells per target | needs `.obs` |
| U7 | Paper status ("Nature Biotechnology 2026" in the 09-16 note) | figshare references only the bioRxiv preprint; journal status unconfirmed |
| U8 | **Coverage of the FINAL D/E/F panel** (300 NEW targets, released 10/22) | unknowable before 10/22; a genome-scale 11,693-gene manifest makes high coverage plausible but this is an estimate, not a fact |
| U9 | Transfer value to D/E/F cell types (unknown until 10/22; hiPSC is a distinct lineage) | needs the final panel + an honest held-out test |

## EXTERNAL DATA REQUIRED (each needs explicit human approval; none approved now)

| item | size | access |
|---|---|---|
| `KOLF_Strong_Perturbations.h5ad` | 46.72 GB | figshare download is blocked by an AWS WAF browser challenge from this machine (2026-09-16); user must download in a browser and transfer, or provide a long-lived presigned URL |
| `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB | same; also exceeds comfortable local RAM/disk processing (R5 backed/chunked mode mandatory) |
| viewer matrix `docs/data/panel/all/chunk_*.bin` | 392.5 MB | GitHub raw (no WAF observed for metadata files); values' meaning unverified (U3); would be a lightweight summary-statistics route if U3 checks out |
| the paper's methods (DE definition, QC) | — | bioRxiv 10.1101/2024.11.03.621734 (text only) |

## Hard constraints observed

- R1 (CLAUDE.md): no adapter before `inspect_dataset.py` on the actual file — impossible until a data file is on disk.
- R5: never full-load; the 46.7/189 GB files need backed/chunked reads on this 25 GB-RAM machine.
- Final panel targets are new: validation-panel coverage (282/300) is evidence of breadth, not of final coverage.

## ERRATA (added 2026-10-16 after A1/A5 review; original text above left unchanged)

| ref | correction | status |
|---|---|---|
| U4 | WRONG: the 1,655 strong perturbations ARE listed in the repo (`docs/data/mde.json`, `points[].g`). Only **55/300** validation targets are in it, so `KOLF_Strong_Perturbations.h5ad` would cover ~55/300, not 282. | VERIFIED by Coordinator from A1_fetched/gh_docs_data_mde.json |
| U3 | The viewer matrix is built from `zscore_filt_log1p.parquet` (per-perturbation NTC z-scores of log1p data, filtered), quantised `clip(round(M/0.04), -127, 127)` -> range +/-5.08 (not +/-5.12), NTC row excluded. Not convertible to production's CPM log2FC deltas; at best a sign-only signal. | VERIFIED by Coordinator from A1_fetched/gh_..._build_panel_all_perts.py |
| access | The "WAF-blocked" status is from 2026-09-16 and was not re-tested here. A1 reports a plain GET to the figshare downloader now returns a normal redirect to S3 (no challenge); the S3 transfer itself is untested (would be a data download, needs approval). | REPORTED by A1, not re-tested by Coordinator |
| filtering | A1 reports the preprint pipeline drops cells without a strong enough knockdown; filtered products may carry inflated effects. | REPORTED by A1 (preprint text), UNVERIFIED by Coordinator |
| V4 / old notes | The 09-16 note's "176 GB / 43.5 GB" are GiB; the figshare record gives 189.39 / 46.72 GB (decimal). "Nature Biotechnology 2026" is not supported by figshare/bioRxiv/Crossref (A1). | VERIFIED (sizes); REPORTED by A1 (journal) |
| hashes | The audit said raw_metadata SHA-256s were saved; the file was missing until 22:0x — now `raw_metadata/SHA256SUMS.txt`. | FIXED |
| licence of fetched text | A1_fetched/biorxiv_v2_source.xml is the preprint text (CC BY-NC-ND, per A1): keep local, never commit/redistribute. | NOTE |
