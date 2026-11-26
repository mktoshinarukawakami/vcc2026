# Final input preflight

verdict: **PASS**  ·  heavy_build_ready: **True**  ·  requires_model_review: False

- spec sha256 `24913fc71bd6e69d49964325d5080a4b73b9e5b8f478b3a8e3208b0a7dd7fc37`; adapter validation_abc_adapter; contexts ['A', 'B', 'C']; genes 18533
- profile: {"seed_policy": "legacy_toki315_v0", "global_seed": 111101, "neighbor_policy_version": "toki315_compat_v0", "cpm_neighbor_cap": {"A": true, "B": false, "C": false}, "m_initial": {"A": 1.54, "B": 1.595, "C": 1.6607}, "neighbor_measured_reference_context": "A", "compat_baseline": "toki315_20261013"}

## warnings
- 9 stale cache entries (will NOT be reused)

## output cells
- canonical 400; non-canonical context-targets 0; per context {"A": {"400": 300}, "B": {"400": 300}, "C": {"400": 300}}

## controls
- {"context": "A", "control_file": "data/external/vcc_2026_controls/context_A.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "B", "control_file": "data/external/vcc_2026_controls/context_B.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}
- {"context": "C", "control_file": "data/external/vcc_2026_controls/context_C.h5ad", "exists": true, "sha256_ok": true, "n_control_cells": 18400, "var_matches_gene_axis": true}

## targets / mapping / source coverage
- mapping status per context: {"A": {"ok": 300}, "B": {"ok": 300}, "C": {"ok": 300}}
- source coverage per context: {"A": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}, "B": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}, "C": {"K562_gwps": 271, "HCT116": 300, "HEK293T": 300, "zero_sources": 0, "n": 300}}
- gene axis mapping: {"n": 18533, "on_active_axis": 18102, "no_unique_ensembl": 431}

## neighbor pairs (counts; Orion sign gates run in the pairs stage)
- {"A": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}, "B": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}, "C": {"promoter_le2kb": 66, "pairs_2_10kb": 55, "pairs_10_50kb": 471}}

## cache compatibility
- {"missing": 3, "reusable": 3, "stale": 9} (final_cache_compatibility.tsv)

## estimates
- {"total_targets": 900, "runtime_seconds": {"pairs": 120, "dmat_cpm": 9596, "dmat_pb": 11075, "prom": 60, "nb50": 120, "render": 3680}, "runtime_hours_total": 6.85, "peak_ram_gib": {"dmat": 20.0, "render": 20.0, "prep": 61.0}, "disk_gib": 4.95, "free_disk_gib": 543.1, "basis": "rehearsal1 2026-10-12 (production pipeline clean run), linear in total context-targets"}

## model calibration compatibility
- {"canonical_output_cells": 400, "gene_axis_matches_calibrated": true, "seed_policy": "legacy_toki315_v0", "neighbor_policy_version": "toki315_compat_v0", "neighbor_policy_decided": true, "m_initial_given": {"A": true, "B": true, "C": true}, "m_default": 1.6}
