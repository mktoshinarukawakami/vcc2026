# VIPerturb-seq light third-party export (figshare 33719593) — audit, 2026-10-13

**Verdict: UNVERIFIED — not usable as model input, and not used for any diagnostic. The 449 MB mean matrix was
NOT fetched.**

## What it is

- figshare 10.6084/m9.figshare.33719593 v1, "VIPerturb-seq Stage 7 custodian export: perturbation mean expression
  profiles", single author (Ziran Peng), published 2026-09-14, CC BY 4.0. Not from the dataset's authors.
- Files: `stage7_input_means.f32` (6168 × 19068 float32, 470,445,696 bytes, md5 7f47812563bac1bc32e248aa654e244e),
  `stage7_input_meta.json` (md5 42f78a022353a88bed8ad6c1e24371cc), `run.log` (md5 8a5539b1ed752d804539ef6c89face7c).
- Fetched: meta.json and run.log only (md5 verified). sha256: meta
  `6c807e6dbd9a1174587dbbc19541a671d75623bc362f1f71ff7ab1c9db0a5ff4`, log
  `a9786b2726b3d676a06be734a2a221ab212f1bdaf15b0bd6808b287a1c63551d`.

## Provenance (from run.log and meta.json)

- Input: `genome_wide_filtered.rds`, 3,611,371,127 bytes (= the Zenodo file's size); no hash of the input recorded.
- Seurat object: 326,247 cells, 19,068 features, counts from `layers$counts`; label column `gene` (6,725 values).
- Targets: 6,168 of 6,724 perturbations with ≥ 20 cells; one mean over **20 cells per target**, drawn "by rule
  before any expression value was read" (salt `pertrescue-stage7-v1|vip|`).
- **Control: "cells matching the control pattern: 66" → "using the pre-declared pseudo-control branch: no
  non-targeting cells, drawn from perturbed cells", 2,000 cells.** The Zenodo manifest lists 7,949 `NO-TARGET`
  cells in the filtered object, so the export's control pattern most likely missed the `NO-TARGET` label. Any
  "perturbation − control" difference from this export is relative to an average perturbed cell, not to
  non-targeting cells.
- **Unit not stated.** `scale_median` = 14,818; the control means sum to 5,987 (not 14,818) and peak at 4.36 →
  consistent with means of **log1p(depth-normalised counts)**, not counts or CPM. A mean of logs cannot be put on
  Replogle's CPM + pseudocount axis.
- **Export code not published** (`stage7_custodian_export.R` is referenced in the log but not included).

## Coverage

- 118 of the VCC 300 targets (only targets in the filtered object with ≥ 20 cells); 10 of the 29 targets Replogle
  K562 lacks. 19,068 gene symbols, unique; 18,111 match official symbols directly (95.0% of the source genes),
  570 more via Ensembl.

## Why it is rejected

1. Wrong control (pseudo-control from perturbed cells, although 7,949 non-targeting cells exist).
2. Unit is (most likely) mean log-normalised expression → no exact conversion to our CPM/pseudocount axis.
3. 20-cell means only; the original cell counts are 20–(median 48).
4. Export code missing; only a log.
5. Covers 118/300 VCC targets (the original bins cover 300).

Use the original Zenodo bin objects instead (see vip_manifest_audit.md).
