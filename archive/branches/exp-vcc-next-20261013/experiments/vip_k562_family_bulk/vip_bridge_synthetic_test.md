# VIP bridge exporter — synthetic test

verdict: **PASS**

Objects: scripts/vip_bridge_synthetic_make.R (seed 20261014). References use an independent route (LayerData + Matrix::summary triplets + write.csv); the exporter uses slots / LogMaps only.

| case | expectation | stage exit | final dir | tmp left | result |
|---|---|---|---|---|---|
| S1 | export + exact match | 0 | True | 0 | PASS |
| S2 | export + exact match | 0 | True | 0 | PASS |
| S1_chunk7 | export + exact match | 0 | True | 0 | PASS |
| S2_chunk7 | export + exact match | 0 | True | 0 | PASS |
| N1 | must fail, no final dir | 1 | False | 1 | PASS |
| N2_S1_cap100M | must fail, no final dir | 1 | False | 1 | PASS |

## S1 comparisons
exported_set=ok, skipped_rna_set=ok, RNA__counts_shape=ok, RNA__counts_p=ok, RNA__counts_i=ok, RNA__counts_x=ok, RNA__counts_features=ok, RNA__counts_cells=ok, GDO__counts_shape=ok, GDO__counts_p=ok, GDO__counts_i=ok, GDO__counts_x=ok, GDO__counts_features=ok, GDO__counts_cells=ok, meta_rownames=ok, meta_nCount_RNA=ok, meta_nFeature_RNA=ok, meta_gene=ok, meta_guide=ok, meta_sample=ok, no_target_count=ok, audit_verdict_pass=ok, audit_all_cells_match_RNA=ok, audit_empty_columns_match_reference=ok

## S2 comparisons
exported_set=ok, skipped_rna_set=ok, RNA__counts.A_shape=ok, RNA__counts.A_p=ok, RNA__counts.A_i=ok, RNA__counts.A_x=ok, RNA__counts.A_features=ok, RNA__counts.A_cells=ok, RNA__counts.B_shape=ok, RNA__counts.B_p=ok, RNA__counts.B_i=ok, RNA__counts.B_x=ok, RNA__counts.B_features=ok, RNA__counts.B_cells=ok, GDO__counts_shape=ok, GDO__counts_p=ok, GDO__counts_i=ok, GDO__counts_x=ok, GDO__counts_features=ok, GDO__counts_cells=ok, meta_rownames=ok, meta_nCount_RNA=ok, meta_nFeature_RNA=ok, meta_gene=ok, meta_guide=ok, meta_sample=ok, no_target_count=ok, audit_verdict_pass=ok, audit_all_cells_match_RNA=ok, audit_empty_columns_match_reference=ok

## S1_chunk7 comparisons
exported_set=ok, skipped_rna_set=ok, RNA__counts_shape=ok, RNA__counts_p=ok, RNA__counts_i=ok, RNA__counts_x=ok, RNA__counts_features=ok, RNA__counts_cells=ok, GDO__counts_shape=ok, GDO__counts_p=ok, GDO__counts_i=ok, GDO__counts_x=ok, GDO__counts_features=ok, GDO__counts_cells=ok, meta_rownames=ok, meta_nCount_RNA=ok, meta_nFeature_RNA=ok, meta_gene=ok, meta_guide=ok, meta_sample=ok, no_target_count=ok, bytes_identical_to_single_chunk_export=ok, audit_multi_chunk_matches_single_chunk=ok, audit_verdict_pass=ok, audit_all_cells_match_RNA=ok, audit_empty_columns_match_reference=ok

## S2_chunk7 comparisons
exported_set=ok, skipped_rna_set=ok, RNA__counts.A_shape=ok, RNA__counts.A_p=ok, RNA__counts.A_i=ok, RNA__counts.A_x=ok, RNA__counts.A_features=ok, RNA__counts.A_cells=ok, RNA__counts.B_shape=ok, RNA__counts.B_p=ok, RNA__counts.B_i=ok, RNA__counts.B_x=ok, RNA__counts.B_features=ok, RNA__counts.B_cells=ok, GDO__counts_shape=ok, GDO__counts_p=ok, GDO__counts_i=ok, GDO__counts_x=ok, GDO__counts_features=ok, GDO__counts_cells=ok, meta_rownames=ok, meta_nCount_RNA=ok, meta_nFeature_RNA=ok, meta_gene=ok, meta_guide=ok, meta_sample=ok, no_target_count=ok, bytes_identical_to_single_chunk_export=ok, audit_multi_chunk_matches_single_chunk=ok, audit_verdict_pass=ok, audit_all_cells_match_RNA=ok, audit_empty_columns_match_reference=ok

chunk7 variants: exporter chunk = 7 entries (VIP_BRIDGE_CHUNK) and audit chunk = 37 entries, so every chunk boundary path runs; their files must be byte-identical to the default single-chunk export.
N1 = RNA counts layer stored as dgTMatrix (exporter must stop without converting); N2 = S1 under MemoryMax=100M (must be killed; partial tmp never renamed).
