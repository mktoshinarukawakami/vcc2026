# Output validation: PASS

- prediction `/home/user/vcc_mock_rehearsal/data/interim/production_runs/mock_def_full/prediction.h5ad` sha256 `e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72`
- spec `5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab`; semantic `13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b`; shape [360000, 18533]; blocks 900
- cells per context {'D': 120000, 'E': 120000, 'F': 120000}; targets per context {'D': 300, 'E': 300, 'F': 300}
- stored entries 2397716529 (limit 4750000000); max counts per cell 52169 (limit 1000000); dtype int32
- negative 0, non-integer 0, NaN 0, Inf 0
- total counts per context {'D': 2535852662, 'E': 2400545624, 'F': 2538317399}; final B/claim {'D': 0.9478641658273895, 'E': 0.9450651045828847, 'F': 0.9476243533886219}

## Checks

- PASS shape: True
- PASS contexts_exact: True
- PASS cells_per_context: {'D': True, 'E': True, 'F': True}
- PASS targets_per_context: {'D': True, 'E': True, 'F': True}
- PASS block_order_and_cells_equal_spec: True
- PASS no_duplicate_blocks: True
- PASS no_missing_or_extra_targets: True
- PASS obs_index_deterministic: True
- PASS var_names_equal_gene_axis: True
- PASS integer_dtype: True
- PASS integer_values: True
- PASS nonnegative: True
- PASS no_nan: True
- PASS no_inf: True
- PASS max_counts_per_cell_within_limit: True
- PASS stored_entries_within_limit: True
- PASS final_b_over_claim_in_window: {'D': True, 'E': True, 'F': True}
