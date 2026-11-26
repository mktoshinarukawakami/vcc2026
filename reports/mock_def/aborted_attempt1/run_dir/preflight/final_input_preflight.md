# Final input preflight

verdict: **PASS**  ·  heavy_build_ready: **True**  ·  requires_model_review: False

- spec sha256 `5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab`; adapter mock_final_adapter; contexts ['D', 'E', 'F']; genes 18533
- profile: {"seed_policy": "keyed_v1", "global_seed": 111101, "neighbor_policy": "uniform_cis_cap_v1", "m_initial": {}, "compat_baseline": null}

## output cells
- canonical 400; non-canonical context-targets 0; per context {"D": {"400": 300}, "E": {"400": 300}, "F": {"400": 300}}

## controls
- {"context": "D", "control_file": "data/external/vcc_2026_controls/context_A.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "E", "control_file": "data/external/vcc_2026_controls/context_B.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "F", "control_file": "data/external/vcc_2026_controls/context_C.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}

## targets / mapping / source coverage
- mapping status per context: {"D": {"ok": 300}, "E": {"ok": 300}, "F": {"ok": 300}}
- source coverage per context: {"D": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}, "E": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}, "F": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}}
- gene axis mapping: {"n": 18533, "on_active_axis": 18102, "no_unique_ensembl": 431}

## neighbor pairs (counts; Orion sign gates run in the pairs stage)
- {"D": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}, "E": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}, "F": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}}

## cache compatibility
- {"missing": 15} (final_cache_compatibility.tsv)

## estimates
- {"total_targets": 900, "runtime_seconds": {"pairs": 120, "dmat_cpm": 9596, "dmat_pb": 11075, "prom": 60, "nb50": 120, "render": 3680}, "runtime_hours_total": 6.85, "peak_ram_gib": {"dmat": 20.0, "render": 20.0, "prep": 61.0}, "disk_gib": 4.95, "free_disk_gib": 539.6, "basis": "rehearsal1 2026-10-12 (production pipeline clean run), linear in total context-targets"}

## model calibration compatibility
- {"canonical_output_cells": 400, "gene_axis_matches_calibrated": true, "seed_policy": "keyed_v1", "neighbor_policy": "uniform_cis_cap_v1", "cpm_cap_applies": {"D": true, "E": true, "F": true}, "m_initial_given": {"D": false, "E": false, "F": false}, "m_mode": "calibrate_b_claim", "m_policy": {"mode": "calibrate_b_claim", "target_ratio": 0.95, "accepted_min": 0.94, "accepted_max": 0.96, "calibration_m": 1.0, "m_cap": 1.7}}
