# Deterministic resume check

verdict: **PASS**; 51.5 s; command `/home/user/vcc/.venv/bin/python scripts/production/run_pipeline.py --root /home/user/vcc_mock_rehearsal --spec /home/user/vcc_mock_rehearsal/reports/mock_def/normalized_spec.json --config /home/user/vcc_mock_rehearsal/configs/production.yaml --run-id mock_def_full --cache-root data/interim/production_cache/mock_def_full --scoped --stages preflight,pairs,dmat_cpm,dmat_pb,prom,nb50,calibrate,resolve,render,validate`

- files 109 -> 109; artifact files changed: none; run records rewritten: ['run/logs/render.log', 'run/manifest.json', 'run/preflight/final_cache_compatibility.tsv', 'run/preflight/final_context_targets.tsv', 'run/preflight/final_gene_mapping.tsv', 'run/preflight/final_input_preflight.json', 'run/preflight/final_input_preflight.md', 'run/preflight/final_neighbor_pairs.tsv', 'run/preflight/final_normalized_spec.json', 'run/preflight/final_source_coverage.tsv']
- subprocess steps executed: ['render']; reuse counts {'preflight': None, 'pairs': 3, 'dmat_cpm': 3, 'dmat_pb': 3, 'prom': 6, 'nb50': 3, 'calibrate': 3, 'resolve': None, 'render': None, 'validate': True}
- semantic 13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b -> 13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b; blocks unchanged True; resolved spec b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141 -> b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141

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
