# Final input preflight

verdict: **PASS**  ·  heavy_build_ready: **True**  ·  requires_model_review: False

- spec sha256 `c78f9ee58f4c5b97c33de918dfde85196b968f41dfabd0c3b68ed9c22ccfc279`; adapter official_final_adapter; contexts ['D', 'E', 'F']; genes 18533
- profile: {"seed_policy": "keyed_v1", "global_seed": 111101, "neighbor_policy": "uniform_cis_cap_v1", "m_initial": {}, "compat_baseline": null}

## output cells
- canonical 400; non-canonical context-targets 0; per context {"D": {"400": 300}, "E": {"400": 300}, "F": {"400": 300}}

## controls
- {"context": "D", "control_file": "data/external/vcc_2026_controls_final/context_D.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "E", "control_file": "data/external/vcc_2026_controls_final/context_E.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "F", "control_file": "data/external/vcc_2026_controls_final/context_F.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}

## targets / mapping / source coverage
- mapping status per context: {"D": {"ok": 300}, "E": {"ok": 300}, "F": {"ok": 300}}
- source coverage per context: {"D": {"K562_gwps": 277, "HCT116": 298, "HEK293T": 298, "zero_sources": 1, "n": 300}, "E": {"K562_gwps": 277, "HCT116": 298, "HEK293T": 298, "zero_sources": 1, "n": 300}, "F": {"K562_gwps": 277, "HCT116": 298, "HEK293T": 298, "zero_sources": 1, "n": 300}}
- gene axis mapping: {"n": 18533, "on_active_axis": 18102, "no_unique_ensembl": 431}

## neighbor pairs (counts; Orion sign gates run in the pairs stage)
- {"D": {"promoter_le2kb": 70, "pairs_2_10kb": 72, "pairs_10_50kb": 470}, "E": {"promoter_le2kb": 70, "pairs_2_10kb": 72, "pairs_10_50kb": 470}, "F": {"promoter_le2kb": 70, "pairs_2_10kb": 72, "pairs_10_50kb": 470}}

## cache compatibility
- {"missing": 15} (final_cache_compatibility.tsv)

## estimates
- {"total_targets": 900, "runtime_seconds": {"pairs": 120, "dmat_cpm": 9596, "dmat_pb": 11075, "prom": 60, "nb50": 120, "render": 3680}, "runtime_hours_total": 6.85, "peak_ram_gib": {"dmat": 20.0, "render": 20.0, "prep": 61.0}, "disk_gib": 4.95, "free_disk_gib": 485.9, "basis": "rehearsal1 2026-10-12 (production pipeline clean run), linear in total context-targets"}

## model calibration compatibility
- {"canonical_output_cells": 400, "gene_axis_matches_calibrated": true, "seed_policy": "keyed_v1", "neighbor_policy": "uniform_cis_cap_v1", "cpm_cap_applies": {"D": true, "E": true, "F": true}, "m_initial_given": {"D": false, "E": false, "F": false}, "m_mode": "calibrate_b_claim", "m_policy": {"mode": "calibrate_b_claim", "target_ratio": 0.95, "accepted_min": 0.94, "accepted_max": 0.96, "calibration_m": 1.0, "m_cap": 1.7}}
