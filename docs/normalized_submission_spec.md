# NormalizedSubmissionSpec (schema 1.0)

The production pipeline's only description of what to produce. Code: `src/vcc2026/production/spec.py`.
Adapters (`src/vcc2026/production/adapters/`) convert external formats into it; production code never reads
validation or release files directly.

| field | type | meaning |
|---|---|---|
| `schema_version` | str | "1.0" |
| `adapter` | {name, version, ...} | which adapter built the spec (+ adapter provenance, e.g. panel_id) |
| `gene_axis` | {genes, n_genes, sha256} | ordered output gene axis; sha256 = sha256("\n".join(genes)) |
| `contexts[]` | list | output order of contexts |
| `contexts[].context_id` | str | context label as released |
| `contexts[].control_file` | str | control h5ad, relative to the repo root |
| `contexts[].control_sha256` | str | sha256 of that file |
| `contexts[].targets` | [str] | this context's OWN ordered target list (never a union) |
| `contexts[].target_list_sha256` | str | sha256("\n".join(targets)) |
| `contexts[].output_cells` | {target: int} | output cells per context-target (non-canonical values parse; the preflight stops) |
| `contexts[].neighbor_measured_control` | str or null | control used for the 2-50 kb "measured" flag (default: own control) |
| `expected_output` | {path, row_order} | output file name; rows = contexts in order, targets in order, output_cells rows each |
| `source_input_hashes` | {path: sha256} | every external file the adapter read |
| `profile` | dict | run-profile choices made by the adapter: `seed_policy` (keyed_v1 / legacy_toki315_v0), `global_seed`, `neighbor_policy` (legacy_toki315_v0 / uniform_cis_cap_v1), `legacy_cpm_cap_contexts` {context: bool} (legacy only), `m_initial` {context: float}, `compat_baseline` |
| `spec_sha256` | str | sha256 of the canonical JSON (sorted keys, compact) of all fields above |

Profiles:
- validation_abc_adapter -> toki315 compatibility: legacy_toki315_v0 seeds (global 111101), neighbor policy
  legacy_toki315_v0 (CPM 2-50 kb cap on A only), measured flags from context A's controls,
  m = {A 1.54, B 1.595, C 1.6607}. `neighbor_policy="uniform_cis_cap_v1"` gives the same profile with the final
  neighbor policy (item 2a D-level diff).
- mock_final_adapter / official_final_adapter -> keyed_v1 seeds, neighbor policy uniform_cis_cap_v1 (the only
  one a final adapter accepts; legacy_toki315_v0 STOPs in the adapter, the preflight (FAIL NEIGHBOR_POLICY) and
  the pipeline runner (exit 4)).

Amplitude m (`src/vcc2026/production/m_policy.py`, config `render.m_policy`): final adapters use
`calibrate_b_claim` -- per context, a calibration render at m=1 gives B and claim (existing formulas), m =
sqrt(0.95 / (B/claim)); the calibration artifact (control / D / spec hashes, seeds, params, B, claim, m, own SHA)
is written, re-read and verified, the final render must land in 0.94 <= B/claim <= 0.96. A final spec must carry
no explicit m; `render.m_default` must not exist; the mock guess `render.m_initial_guess_for_mock_only` is used
only by --first-n renders. The validation adapter's explicit m (toki315) is the only fixed m. Any unresolved m
is a preflight FAIL (M_POLICY) and a render STOP (exit 5).

Stage states (`src/vcc2026/production/stage_gate.py`, item 2c; every pipeline stage is gated, decisions are
recorded in the run manifest): READY_FOR_DMAT (inputs valid; m unresolved is expected; only pairs / dmat / prom /
nb50) -> READY_FOR_CALIBRATION (every context's CPM + PB render D built and verified; calibrate, resolve) ->
READY_FOR_RENDER (every context has a verified calibration artifact and the immutable
`resolved_submission_spec.json` verifies; render, validate) -> READY_FOR_PREP (output validation PASS for exactly
the current prediction file; prep_dry_run, prep) -> COMPLETE (prep artifact present). FAIL: preflight FAIL,
disallowed neighbor policy, unusable m policy configuration (m_default, missing m_policy, explicit m in a final
spec) or a present-but-invalid calibration / resolved spec. There is no submit stage; COMPLETE never submits, and
`prep_and_submit.sh --submit` refuses a spec marked mock_only / submit_allowed: false.

Neighbor policies (`src/vcc2026/production/neighbor_policy.py`): uniform_cis_cap_v1 applies the existing CPM-side
2-50 kb cap (`neighbors.apply_cap`, unchanged) to every context, with pair tables from each context's own target
list; legacy_toki315_v0 is validation-only and applies it per the validation profile's map. The pb-side D is
capped under both.

Seeds (keyed_v1): sha256(f"keyed_v1|{global}|{context}|{target}|{stage}")[:8] (little endian); stages
`render_cells`, `ipf`, `collapse`, `zramp_npred_before`, `zramp_npred_after`, `zramp_delta`, `zramp_bound` ("*"
target). Every seed handed out is recorded per (context, target, stage) in the run's `seed_map.tsv`.

Cache keys (`src/vcc2026/production/cache.py`): sha256 over spec SHA, context id, target-list SHA, gene-axis SHA,
control SHA, source-registry SHA, stage model-config SHA, neighbor policy version, neighbor table SHA (gated
promoter + 2-50 kb pair tables of the context; prom / nb50 / render), git SHA (HEAD, "+dirty" for uncommitted
src/scripts/configs changes), stage code SHA (sha256 of the code files the stage runs), upstream keys. Artifacts
live under `data/interim/production_cache/<stage>/<key>/`; a mismatch in any component means "not reused".
Artifacts of another neighbor policy are never reused or relabelled, even with identical content.
