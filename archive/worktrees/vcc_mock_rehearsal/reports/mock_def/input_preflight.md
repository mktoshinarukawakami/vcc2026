# Mock D/E/F input preflight

state: **READY_FOR_DMAT**

spec `5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab`; HEAD 2745444872fc8f68910bd55a35364b4f925f84bf
mapping {'D': 'A', 'E': 'B', 'F': 'C'}

- PASS contexts_DEF
- PASS context_count_3
- PASS targets_300_each
- PASS cells_400_each
- PASS genes_18533
- PASS no_structural_problems
- PASS no_duplicate_contexts
- PASS no_duplicate_targets
- PASS no_duplicate_genes
- PASS targets_equal_frozen_validation
- PASS gene_axis_equal_frozen_validation
- PASS control_hashes_match
- PASS source_registry_matches_lock
- PASS neighbor_policy_uniform
- PASS legacy_not_used
- PASS no_explicit_m
- PASS mock_only_true
- PASS submit_allowed_false
- PASS peak_ram_within_cap
- PASS disk_sufficient
- PASS no_other_heavy_process
- PASS frozen_inputs_unchanged

gate reasons: ['D not built / not verified for D: pairs not built (key unresolved)', 'D not built / not verified for E: pairs not built (key unresolved)', 'D not built / not verified for F: pairs not built (key unresolved)', 'm unresolved (expected before calibration)']
