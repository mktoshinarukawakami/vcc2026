# Official final D/E/F input preflight

state: **READY_FOR_DMAT**

spec `c78f9ee58f4c5b97c33de918dfde85196b968f41dfabd0c3b68ed9c22ccfc279`; HEAD 94b1b61cf380237d57a5d6806793ae15c4047c41
release data/external/vcc_2026_controls_final

- PASS contexts_expected
- PASS context_count
- PASS targets_expected_each
- PASS same_official_target_set_all_contexts
- PASS cells_expected_each
- PASS genes_expected
- PASS no_structural_problems
- PASS no_duplicate_contexts
- PASS no_duplicate_targets
- PASS no_duplicate_genes
- PASS gene_axis_equal_validation
- PASS no_validation_context_ids
- PASS no_validation_control_carryover
- PASS control_hashes_match
- PASS partition_test
- PASS source_registry_matches_lock
- PASS neighbor_policy_uniform
- PASS legacy_not_used
- PASS no_explicit_m
- PASS peak_ram_within_cap
- PASS disk_sufficient
- PASS no_other_heavy_process
- PASS frozen_inputs_unchanged

gate reasons: ['D not built / not verified for D: pairs not built (key unresolved)', 'D not built / not verified for E: pairs not built (key unresolved)', 'D not built / not verified for F: pairs not built (key unresolved)', 'm unresolved (expected before calibration)']
