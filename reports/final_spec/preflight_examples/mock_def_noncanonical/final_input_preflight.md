# Final input preflight

verdict: **STOP_NONCANONICAL_OUTPUT_CELL_COUNT**  ·  heavy_build_ready: **False**  ·  requires_model_review: True

- spec sha256 `8032685db7ea8d3c86e2713587b1238b8322e12d55dfcce1530c960173967ff3`; adapter mock_final_adapter; contexts ['D', 'E', 'F']; genes 18533
- profile: {"seed_policy": "keyed_v1", "global_seed": 111101, "neighbor_policy_version": "pending_item2", "cpm_neighbor_cap": {}, "m_initial": {}, "compat_baseline": null}

## blockers
- neighbor policy not decided (item 2) -> heavy build blocked
- NONCANONICAL_OUTPUT_CELL_COUNT -> rendering blocked (requires_model_review)

## output cells
- canonical 400; non-canonical context-targets 605; per context {"D": {"384": 300}, "E": {"400": 297}, "F": {"512": 305}}

## controls
- {"context": "D", "control_file": "data/external/vcc_2026_controls/context_A.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "E", "control_file": "data/external/vcc_2026_controls/context_B.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "F", "control_file": "data/external/vcc_2026_controls/context_C.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}

## targets / mapping / source coverage
- mapping status per context: {"D": {"ok": 300}, "E": {"ok": 297}, "F": {"ok": 305}}
- source coverage per context: {"D": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}, "E": {"K562_gwps": 268, "HCT116": 297, "HEK293T": 297, "zero_sources": 0, "n": 297}, "F": {"K562_gwps": 273, "HCT116": 304, "HEK293T": 304, "zero_sources": 0, "n": 305}}
- gene axis mapping: {"n": 18533, "on_active_axis": 18102, "no_unique_ensembl": 431}

## neighbor pairs (counts; Orion sign gates run in the pairs stage)
- {"D": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}, "E": {"promoter_le2kb": 65, "pairs_2_10kb": 55, "pairs_10_50kb": 469}, "F": {"promoter_le2kb": 67, "pairs_2_10kb": 56, "pairs_10_50kb": 474}}

## cache compatibility
- {"missing": 15} (final_cache_compatibility.tsv)

## estimates
- {"total_targets": 902, "runtime_seconds": {"pairs": 120, "dmat_cpm": 9617, "dmat_pb": 11100, "prom": 60, "nb50": 120, "render": 3688}, "runtime_hours_total": 6.86, "peak_ram_gib": {"dmat": 20.0, "render": 20.0, "prep": 61.0}, "disk_gib": 4.95, "free_disk_gib": 543.1, "basis": "rehearsal1 2026-10-12 (production pipeline clean run), linear in total context-targets"}

## model calibration compatibility
- {"canonical_output_cells": 400, "gene_axis_matches_calibrated": true, "seed_policy": "keyed_v1", "neighbor_policy_version": "pending_item2", "neighbor_policy_decided": false, "m_initial_given": {"D": false, "E": false, "F": false}, "m_default": 1.6}
