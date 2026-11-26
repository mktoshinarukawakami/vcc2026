# VIP filtered bridge — metadata-only preflight

verdict: **PASS**

## bridge hashes (vs vip_bridge_matrix_audit.json)
- 36 recorded, 36 on disk, mismatched [], missing [], extra [] -> ALL MATCH

## expected vs observed
| item | expected | observed | match |
|---|---|---|---|
| total_cells | 326247 | 326247 | True |
| samples | 48 | 48 | True |
| no_target_cells | 7949 | 7949 | True |
| ctrl_cells | 66 | 66 | True |
| vcc_exact_targets | 124 | 124 | True |
| vcc_targets_ge20 | 118 | 118 | True |
| vcc_targets_ge40 | 79 | 79 | True |

- matrix: {"dim": [19068, 326247], "p_len": 326248, "nnz": 1697140332, "cells_in_matrix_order_eq_meta": true, "all_meta_cells_in_matrix": true}
- missingness (gene / guide / sample): {'gene': 0, 'guide': 0, 'sample': 0}
- NO-TARGET identification: {"label": "NO-TARGET", "cells": 7949, "guides": 471, "guides_all_prefixed": true, "cells_of_other_labels_using_ntc_guides": 0, "non_ntc_cells_with_ntc_prefixed_guide": 0, "ctrl_label": "CTRL", "ctrl_cells": 66, "ctrl_guides": ["CTRLg1", "CTRLg2"], "ctrl_policy": "excluded from control and perturbation", "unique": true}

## sample NO-TARGET coverage
- {"samples": 48, "ntc_cells_min": 36, "ntc_cells_median": 173.5, "ntc_cells_max": 215, "samples_without_ntc": 0, "samples_ntc_lt_20": 0, "target_cells_total": 5970, "target_cells_in_samples_without_ntc": 0, "target_cells_in_low_ntc_samples": 0, "low_ntc_target_cell_frac": 0.0, "ntc_total_nCount_min": 486696.0}

## 124 targets
- {"n": 124, "n_cells": {"min": 8.0, "p25": 33.75, "median": 44.5, "p75": 60.25, "max": 99.0, "sum": 5970.0}, "n_guides": {"min": 1.0, "p25": 3.0, "median": 3.0, "p75": 3.0, "max": 3.0, "sum": 345.0}, "n_usable_guides": {"min": 1.0, "p25": 2.0, "median": 3.0, "p75": 3.0, "max": 3.0, "sum": 315.0}, "n_samples": {"min": 8.0, "p25": 24.0, "median": 29.0, "p75": 33.0, "max": 43.0, "sum": 3483.0}, "guide_balanced_eligible": 118, "split_eligible_all_seeds": 76, "split_eligible_by_seed": {"2026101401": 77, "2026101402": 79, "2026101403": 79, "2026101404": 78, "2026101405": 79}}
- guides: {"n": 345, "usable_ge5": 315, "n_cells": {"min": 1.0, "p25": 8.0, "median": 15.0, "p75": 24.0, "max": 62.0, "sum": 5970.0}}
- NO-TARGET half minimum cells per sample by seed: {2026101401: 15, 2026101402: 18, 2026101403: 15, 2026101404: 15, 2026101405: 15}
- split-half balance (specified rule): {"2026101401": {"target_A": 2985, "target_B": 2985, "ntc_A": 3975, "ntc_B": 3974}, "2026101402": {"target_A": 2985, "target_B": 2985, "ntc_A": 3975, "ntc_B": 3974}, "2026101403": {"target_A": 2985, "target_B": 2985, "ntc_A": 3975, "ntc_B": 3974}, "2026101404": {"target_A": 2985, "target_B": 2985, "ntc_A": 3975, "ntc_B": 3974}, "2026101405": {"target_A": 2985, "target_B": 2985, "ntc_A": 3975, "ntc_B": 3974}}
- strata: {"target_strata": 4601, "target_singletons": 3494, "target_median_size": 1.0, "ntc_strata": 6262, "ntc_singletons": 4895, "ntc_median_size": 1.0}

## Replogle overlap
- {"gwps_targets": 9853, "shared_gwps_all": 114, "shared_gwps_vip_n_ge20": 108, "shared_gwps_vip_n_ge20_and_gwps_n_ge20": 106, "k562_essential_nadig_targets": 2057, "shared_essential_nadig": 0, "shared_essential_nadig_vip_n_ge20": 0, "k562_essential_replogle_targets": 2058, "shared_essential_replogle": 0, "vcc300_not_in_gwps": 29, "uncovered_in_vip_filtered": ["KIF21B", "MLKL", "PHF11", "PSMB9", "RAB11FIP5", "SEMA4F", "SLC44A1", "TAF4", "TESK2", "TMEM79"], "uncovered_in_vip_filtered_n_ge20": ["KIF21B", "MLKL", "PHF11", "PSMB9", "RAB11FIP5", "SEMA4F", "SLC44A1", "TAF4", "TESK2", "TMEM79"]}
- VCC 300 not in K562 GWPS (29): ABCD1, CAPRIN2, EPHB2, HEATR6, HOMEZ, KIF21B, MAPK7, MLKL, NICN1, PARP3, PBLD, PDK3, PHF11, PSMB9, RAB11FIP5, SEMA4F, SLC44A1, SNN, SOCS5, SPATA20, TAF4, TBC1D19, TDRD7, TESK2, TMEM104, TMEM79, TTBK2, TXNDC16, ZC2HC1A

## feature axis
- {"n_source_features": 19068, "n_official": 18533, "categories": {"exact_official_symbol": 18111, "unmapped": 952, "ambiguous": 5, "unique_alias": 0}, "unique_alias_note": "no alias table is available locally; no alias route was used (category empty)", "many_source_to_one_official_features": 0, "many_source_to_one_official_targets": 0, "unique_mapping_yield": 0.9498112020138452, "exact_yield": "0.9498112020", "rounded_yield_3dp": "0.950", "gate_rule": "rounded_yield_3dp = round_half_up(exact_yield, 3); PASS if rounded_yield_3dp >= 0.950 (rule set by the user on 2026-10-14 after the exact value 0.9498112020 was observed)", "gate_pass": true, "internal_axis_coverage_aux": {"measured": 18097, "axis": 18102, "coverage": 0.9997, "role": "auxiliary diagnostic only; the official-axis gate is not replaced"}, "official_measured": 18111, "official_unmeasured_masked": 422, "active_axis_len": 18102, "active_axis_measured": 18097, "policy": "ambiguous and unmapped features are dropped (not auto-adopted); unmeasured official genes are masked (counts 0 + measured=False), never zero-filled as observations; many-to-one sources are summed at the raw-count stage"}

## I/O and memory (projected)
- {"selected_cells": 13919, "selected_target_cells": 5970, "selected_ntc_cells": 7949, "selected_nnz": 72722172, "read_bytes_i": 290888688, "read_bytes_x": 581777376, "read_bytes_total": 872666064, "read_gib": 0.812733605504036, "bridge_rna_bytes": 20365683984, "read_fraction_of_bridge": 0.04284982840181539, "column_runs": 11152, "output_rows": {"targets": 124, "guides": 345, "ntc_samples": 48, "split_per_seed": 344, "split_all_seeds": 1720}, "output_rows_total": 2237, "source_axis": 19068, "official_axis": 18533, "target_output_bytes": 18384736, "guide_output_bytes": 51151080, "ntc_sample_output_bytes": 7116672, "split_half_one_seed_output_bytes": 51002816, "accumulator_bytes_source_axis": 341240928, "accumulator_bytes_official_axis": 331666568, "batch_entries": 10000000, "memberships_per_cell": 7, "batch_buffer_bytes": 490000000, "metadata_bytes": 140947920, "projected_peak_ram_gib": 1.5072787329554558, "projected_temp_disk_gib": 0.3577166870236397}
- selected columns visited in increasing index order: forward-only, 11152 contiguous runs (one slice per run), no full-matrix scan
- outputs (uint64 official-axis counts + small tables) are the only disk writes; the 19.2 GiB bridge is never copied; no selected-cell CSC copy; memmaps are sliced per contiguous run
