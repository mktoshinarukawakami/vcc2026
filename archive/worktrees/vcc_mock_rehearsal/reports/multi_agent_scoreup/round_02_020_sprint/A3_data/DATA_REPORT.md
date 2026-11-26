# A3 Data Adapter & Provenance — DATA_REPORT (Round 2, 0.2-sprint, 2026-10-17)

All numbers below are VERIFIED (computed by `build_pb.py` / `analyze_overlap.py` in this directory) unless labelled otherwise.
Machine-readable: `source_registry.yaml`, `build_stats.json`, `shared_targets.json`, `shared_targets_pairwise_all.csv`, `SHA256SUMS.txt`.

## 1. What was built

`pb/<context_id>.npz`, one file per usable context, under the brief's contract. All 8 contexts pass R3 and the exactness checks.

| context_id | dataset (cell line) | n_targets | n_cells≥20 | n_cells≥50 | median n_cells | genes detected /18,533 | NTC cells | R3 median self-lfc (all / ctrl_cpm≥5) | R3 | npz MB |
|---|---|---|---|---|---|---|---|---|---|---|
| K562_essential | replogle (K562) | 2,057 | 2,021 | 1,832 | 121 | 7,795 | 10,691 | -2.37 / -2.37 | PASS | 138 |
| K562_gwps | replogle GWPS bulk (K562) | 9,853 | 9,782 | 9,352 | 183 | 7,541 | 77,484 (estimated, from weights) | -2.37 / -2.37 | PASS | 639 |
| HCT116 | orion | 18,293 | 17,768 | 16,305 | 150 | 18,102 | 165,777 | -0.83 / -1.45 | PASS | 2,166 |
| HEK293T | orion | 18,311 | 17,978 | 17,094 | 200 | 18,102 | 218,838 | -0.60 / -0.87 | PASS (weak) | 2,250 |
| RPE1 | replogle (RPE1 essential) | 2,390 | 2,201 | 1,608 | 72 | 8,116 | 11,485 | -3.11 / -3.11 | PASS | 168 |
| Jurkat | nadig | 2,393 | 2,270 | 1,815 | 83 | 8,125 | 12,013 | -2.65 / -2.65 | PASS | 168 |
| HepG2 | nadig | 2,393 | 2,160 | 1,061 | 45 | 8,866 | 4,976 | -2.80 / -2.80 | PASS | 181 |
| H1 | vcc2025 (H1 hESC, Flex) | 300 | 300 | 298 | 1,071 | 17,681 | 114,528 | -3.79 / -3.80 | PASS | 36 |

Total npz size: 5.4 GB (np.savez_compressed, float32). The two Orion files are about 2.2 GB each. Each one decompresses to about 2.7 GB in RAM (lfc + dcpm), so load only the keys you need.
Exactness checks, all contexts: there are 0 NaN in detected columns and 0 Inf. Every undetected column is all-NaN. Target-symbol collisions: 0. `genes` equals gene_names.csv exactly (checked on RPE1; every file uses the same array).

R3 rule used: a context PASSes when the median `lfc[target, own gene]` < -0.5. This is the project's threshold from `qc.checks.pseudobulk_kd_quality`. It is computed over targets whose own gene is on the axis and detected. Medians on the brief's +1-CPM lfc are less negative than the project's 1e-9 recipe for weakly expressed targets. That is why the HCT116/HEK293T medians in the "all" column are small. HEK293T: only 55% of targets are below -0.5, so treat it as a weak pass. Filter training labels on `kd_self_lfc`.

## 2. Method

- **Inputs.** `data/processed/{replogle,nadig,orion,vcc2025}/pseudobulk.parquet` (CLAUDE.md schema; `counts` is on the 18,102-gene resolved axis). Also `data/interim/replogle_k562_gwps_bulk_shrinkable.parquet` + `..._ntc_cpm_axis.npy`; the GWPS detected panel comes from the `var/gene_id` of `data/raw/replogle/K562_gwps_raw_bulk_01.h5ad`, read with h5py; only var/obs vectors are read. The parquet was streamed with `ParquetFile.iter_batches` (256-row batches, columns `counts` and `detected_mask` only) under `systemd-run MemoryMax=10G`. Peak RSS was 4.9 GB, during the single Orion pass.
- **Gene axis.** `resolve_active_axis()` gives `vcc2026_18533`: 18,102 of the 18,533 gene_names.csv symbols resolve to Ensembl via `load_symbol_to_ensembl_reference()` (Orion gene_metadata, unique symbols only). The order is verified identical to gene_names.csv minus the unresolved symbols, and the mapping is injective. **The 431 unresolved symbols are `detected=False` (NaN) in every context.**
- **Control.** The context's single `non-targeting` pseudobulk row (for H1, the 3 partitions are pooled).
- **CPM** = counts / total_umi × 1e6. This is the project convention (`qc.checks.pseudobulk_kd_quality`, `scripts/source_delta.py`). `lfc = log2((CPM_t+1)/(CPM_ntc+1))`, `dcpm = CPM_t − CPM_ntc`, `ctrl_cpm = CPM_ntc`. These are computed in float32 in 1,024-row blocks.
- **detected (R2).** A gene counts as detected only if it is present in every row's source var panel (AND over rows). Absent genes are NaN, never 0. Two fixes were applied on top of the processed parquet:
  - **Nadig union-mask bug (upstream, VERIFIED).** `src/vcc2026/io/adapters/nadig.py` (~line 264) writes the UNION of the Jurkat and HepG2 var panels as every row's `detected_mask`. In the parquet, 1,803 HepG2-only genes are structural zeros for Jurkat, and 1,062 Jurkat-only genes are structural zeros for HepG2. Here each line's mask is rebuilt from its own raw h5ad `var/gene_id` with the project's `build_column_map`, and those genes are set undetected. Any other consumer of `processed/nadig/pseudobulk.parquet` (Safe included, impact UNVERIFIED) still sees those zeros as measured.
  - **H1:** 151 train-partition rows lack 16 genes that the val/test partitions have (train var gene_id vs the symbol fallback). Those 16 genes are set undetected.
- **targets (symbols).** If the target's Ensembl ID is on the axis, the VCC axis symbol is used; otherwise the Orion reference symbol; otherwise the raw label (Ensembl or symbol). The `target_symbol_source` key records which. NTC rows are excluded. Targets whose own gene is off-axis are kept (they have `kd_self_lfc` = NaN).
- **Depth keys** (required by A4 per the Coordinator's addendum; exact names and dtypes):
  - `total_umi` int64[n_t]: the parquet `total_umi` of each target pseudobulk, i.e. the CPM denominator.
  - `ctrl_total_umi` int64 scalar: the NTC row's `total_umi`.
  - `ctrl_n_cells` int64 scalar.
  - **For K562_gwps these are ESTIMATES, not count sums.** `total_umi` = round(weighted-mean UMI_count_unfiltered × num_cells_unfiltered sum), the `total_t` of the shrinkable parquet. `ctrl_total_umi` / `ctrl_n_cells` are the same weighted products and sums over the 514 core_control rows.
  - Caveat for the CPM bases in §5.1: for replogle/nadig, `total_umi` counts whole-transcriptome UMI, not the sum of `counts` on the axis.
- **Optional extra keys:** `target_ensembl`, `target_symbol_source`, `kd_self_lfc`, `axis_umi_fraction`, `context_id`, `cpm_basis`.

## 3. Shared targets (by symbol; full matrix in `shared_targets_pairwise_all.csv`)

Fold contexts, pairwise (all targets / both n_cells≥20):

| | K562_gwps | HCT116 | HEK293T | RPE1 |
|---|---|---|---|---|
| K562_essential | 2,053 / 2,006 | 2,007 / 1,841 | 2,004 / 1,849 | 2,055 / 1,875 |
| K562_gwps | – | 9,689 / 9,285 | 9,696 / 9,400 | 2,387 / 2,186 |
| HCT116 | | – | 18,285 / 17,699 | 2,330 / 2,026 |
| HEK293T | | | – | 2,327 / 2,035 |

**4-way K562/HCT116/HEK293T/RPE1:**

| K562 used | all targets | n_cells≥20 in all four |
|---|---|---|
| K562_essential | **2,002** | **1,689** |
| K562_gwps | **2,326** | **1,987** |

- 6-way (adding Jurkat and HepG2): 1,989 with K562_essential / 2,311 with K562_gwps. HCT116 ∩ HEK293T ∩ RPE1 (no K562): 2,326.
- Genes detected in all four fold contexts: 6,721 with K562_essential, 6,596 with K562_gwps. HCT116 ∩ HEK293T: all 18,102. All 8 contexts: 6,009.
- **VCC2026 300-panel coverage** (target list only, from pert_counts.csv): HCT116 300, HEK293T 300, K562_gwps 271, H1 25. K562_essential, RPE1, Jurkat and HepG2 have **0**. So the 4-way shared set contains **0 panel targets**: it is essential genes only.

## 4. K562 for the F1 (K562-like) fold: K562_essential

Reasons:
- It is a true single-cell pseudobulk: exact count sums, a real total_umi, and an exact per-row var panel. It uses the same Replogle-2022 construction and CPM basis as RPE1 (F4), and the same basis as Jurkat/HepG2.
- K562_gwps is reconstructed from the authors' condition-level per-cell MEAN counts (CPM = mean/mean, weighted by num_cells_unfiltered). It has documented audit concerns (`reports/gwps_raw_audit_and_replicate_check.md`, `reports/k562_norm_ncells_audit.md`).
- K562_gwps is also the K562 source the frozen Safe uses.
- R3 is the same for both (-2.37).

The cost is 324 fewer 4-way targets (2,002 vs 2,326) and no panel targets. K562_gwps is registered as a training/input context. A4 may choose it as F1 truth if it wants non-essential, panel-like targets in F1, since it shares 9,689 targets with HCT116. **Either way, holding out F1 must remove ALL K562 data from training labels (K562_essential and K562_gwps share 2,053 targets and the same cell line), and the Safe-analog for F1 must drop its K562-GWPS vote.**

## 5. What a modeller must know

1. **The CPM basis differs by dataset** (registry `cpm_basis`; `axis_umi_fraction` = share of NTC UMI on detected axis genes). It is about 0.68–0.74 for replogle/nadig/orion/gwps and 1.0 for H1, because H1's total is the axis sum. So `dcpm` and `ctrl_cpm` are not on the same absolute scale across contexts. Rescale by `axis_umi_fraction`, or use lfc. The scale also differs from the VCC normalisation (cell-eval, 18,533-gene total).
2. **Detected coverage ranges from 7.5k to 18.1k genes.** Replogle/Nadig/GWPS measure only about 8k expressed genes. Mask the loss with `detected`; never treat NaN as 0.
3. **Weak KD in Orion.** About 42% of HCT116 and 45% of HEK293T targets have self-lfc ≥ -0.5, and the parquet's `kd_quality` flags 6,407 Orion fails. All targets are kept; filter with `kd_self_lfc` or `n_cells`.
4. **Low-n targets** are kept (the RPE1 median is 72 cells and HepG2 has 45). `n_cells` is provided; X=20 was used for the counts above. For K562_gwps, `n_cells` is the rounded sum of num_cells_unfiltered, which are the CPM weights (median 183; the filtered median is 178).
5. **Shared sgRNA library.** K562_essential, RPE1, Jurkat and HepG2 all use the Replogle dual-sgRNA design, so "no guide leakage" across these contexts needs A4's ruling. Orion and H1 use different libraries.
6. **H1 is 10x Flex** (probe-based, about 53k UMI/cell). The chemistry differs from all other contexts. Its licence is UNVERIFIED (the GCS bucket has no statement), and Nadig's licence is also UNVERIFIED in configs/datasets.yaml. Orion is CC-BY-NC-SA-4.0 (human-approved 2026-08-23). Replogle is CC BY 4.0.

## 6. Excluded (details and reasons in `source_registry.yaml` → `excluded`)

- **jiang (30 stimulated contexts).** Not on the brief's allowed list. Formal R3 was run only for TGFB1. There is no "none" context, only 45–62 targets each, and 2.8–7.1k UMI/cell. Its K562 contexts would also leak into F1.
- **Forbidden and not read:** marson_cd4t, vip_k562*, KOLF, and VCC2026 hidden truth. From `vcc_2026_controls/` only gene_names.csv and pert_counts.csv (the target list) were read.
- **Nadig DE summary (K562 GW/Essential LFC+SE).** An allowed source, but it has no counts, so it cannot meet the CPM contract. It remains available as an auxiliary K562 label set.
- **Not in scope:** `data/raw/lincs`, and the K562 GWPS raw single-cell file (not downloaded).
- **Input hashes:** sha256 for every file ≤ 2 GB. The raw single-cell h5ad files over 2 GB are recorded by size + mtime only.
