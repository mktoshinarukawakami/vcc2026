# Evidence Pack — production-valcheck-v1 (FROZEN BASELINE, not a Round 1 candidate result)

Registered 2026-10-16 by the Coordinator on the user's instruction. Read-only after registration (MANIFEST.json holds
the SHA-256 of every file). Baseline facts: BASELINE_FACTS.yaml.

| path | content |
|---|---|
| BASELINE_FACTS.yaml | name, Overall, raw metrics, component scores, classification, diffs vs toki315 / キムライプ, REACH share (~69 %), MSE ~unchanged, no-attribution rule, identity hashes, derived m, final B/claim |
| result/ | production_valcheck_v1_result.{md,json}, raw `vcc status --json` (leaderboard_status_raw.json), submission record (no secrets), pre-registered plan + its SHA-256 |
| relabel/ | context_relabel_audit.json (30/30 PASS), prediction_ABC.semantic.json (labelled + counts-only semantic hashes) |
| block_mapping_audit.{tsv,json} | 900/900 per-block hashes old D/E/F -> new A/B/C (re-scan of the validation copy) |
| prep/ | prep_validation.json (dry-run + full prep, 17/17), resource gate, watchdog TSVs, wrapper results, .vcc record + sha256, validation_metadata.json, prep logs |
| spec/ | normalized (mock) spec, resolved_submission_spec.json |
| calibration/ | calibration_{D,E,F}.json + .result.json (calibrated m artifacts) |
| d_matrices/d_pb_hashes.json | pairs / dmat CPM / dmat PB / prom / nb50 file SHA-256s per context (cache metadata, all reusable) |
| mock_render/ | mock D/E/F output_validation.{json,md}, block_hashes.tsv, prediction.sha256, concat record, seed_map.tsv |

Rules: Safe baseline unchanged; the remaining validation submission of 2026-10-16 is not used; this pack must not be
mixed with new-candidate results; no improvement attribution (three changes at once).
