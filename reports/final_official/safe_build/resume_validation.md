# Deterministic resume check

verdict: **PASS**; 62930.9 s; command `/home/user/vcc/.venv/bin/python scripts/production/run_pipeline.py --root /home/user/vcc_final_official --spec /home/user/vcc_final_official/reports/final_official/safe_build/normalized_spec.json --config /home/user/vcc_final_official/configs/production.yaml --run-id official_final_safe_v1 --cache-root data/interim/production_cache/official_final_safe_v1 --scoped --stages preflight,pairs,dmat_cpm,dmat_pb,prom,nb50,calibrate,resolve,render,validate`

- files 109 -> 109; artifact files changed: none; run records rewritten: ['run/logs/render.log', 'run/manifest.json', 'run/preflight/final_cache_compatibility.tsv', 'run/preflight/final_context_targets.tsv', 'run/preflight/final_gene_mapping.tsv', 'run/preflight/final_input_preflight.json', 'run/preflight/final_input_preflight.md', 'run/preflight/final_neighbor_pairs.tsv', 'run/preflight/final_normalized_spec.json', 'run/preflight/final_source_coverage.tsv']
- subprocess steps executed: ['render']; reuse counts {'preflight': None, 'pairs': 3, 'dmat_cpm': 3, 'dmat_pb': 3, 'prom': 6, 'nb50': 3, 'calibrate': 3, 'resolve': None, 'render': None, 'validate': True}
- semantic 315e9493b2fb4a8ae13c13986dcc232dd5e0171f31d5f78f551302a539781f87 -> 315e9493b2fb4a8ae13c13986dcc232dd5e0171f31d5f78f551302a539781f87; blocks unchanged True; resolved spec 7d87ae9c70c110ba3cf010d12b374f67e44c23b1f5aa1465e0d34b3acafb7aa5 -> 7d87ae9c70c110ba3cf010d12b374f67e44c23b1f5aa1465e0d34b3acafb7aa5

- PASS rc_0
- PASS no_artifact_changed
- PASS d_stages_not_recomputed
- PASS calibration_not_recreated
- PASS resolved_spec_not_rewritten
- PASS render_not_recreated
- PASS validation_reused
- PASS semantic_hash_unchanged
- PASS block_hashes_unchanged
- PASS no_stale_cache_error
- PASS no_cache_metadata_rewrite
