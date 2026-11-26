# K562 GWPS bulk-file (374MB) investigation: can it substitute for the 65.8GB singlecell file?

Shape: 11258 conditions x 8248 genes. 514 core_control (NTC) rows.

## X scale check

corr(column-mean(X), var['mean']) = 0.999994 (near 1.0 confirms X's rows are already on the same per-gene scale var['mean'] was computed on -- i.e. X is mean-per-cell raw counts, matching the 'raw_bulk' filename, not CPM-normalized -- 'normalized_bulk' is a separate sibling file we did NOT download).

## Target parsing

0 unparsed gene_transcript strings (sample: []), 585 explicit 'non-targeting' rows (vs 514 core_control=True -- MISMATCH, needs a look), 9853 unique target ENSG IDs parsed from gene_transcript (datasets.yaml claims 9,866 for the full k562_genomewide subset -- multiple guide-pair rows per gene explain 11258 conditions > 9853 targets).

## Official 300-panel coverage

**271/300** official targets have >=1 guide-pair row in this GWPS bulk file.

## Gene axis mapping

8248 genes in this file's var, 7541/8248 (91.4%) map onto our 18102-gene canonical axis.

## Delta reconstruction

Built log2FC delta for 9853/9853 targets (rest had zero non-control weight). NTC baseline pooled from 514 core_control rows, cell-count-weighted mean CPM (CPM approximated as mean-per-cell-count / per-condition mean-UMI * 1e6).

## KD sanity spot-check (self log2FC, should be strongly negative)

POLR2A (ENSG00000181222) self-KD log2FC = -0.801 (n_cells=231)
EIF4A3 (ENSG00000141543) self-KD log2FC = -0.238 (n_cells=24)


Saved reconstructed delta table: `data/interim/replogle_k562_gwps_bulk_delta.parquet` (9853 targets x 18102-gene canonical axis).
