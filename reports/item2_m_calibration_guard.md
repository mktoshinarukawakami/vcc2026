# Item 2b: m calibration guard (calibrate_b_claim)

verdict: **PASS**

Config `e62885857a62d2c25a907920b13af3f2875ce188ac0d0a3f04fa2714b039a1e6`: m_default present False, m_rule present False, m_initial_guess_for_mock_only 1.6, m_policy `{"mode": "calibrate_b_claim", "target_ratio": 0.95, "accepted_min": 0.94, "accepted_max": 0.96, "calibration_m": 1.0, "m_cap": 1.7}`.

Code scan (final path): m_default lines {"vcc2026.production.m_policy": ["STOP (MPolicyStop): render.m_default present; a final adapter carrying explicit m; m_policy missing or", "if \"m_default\" in render_cfg:", "raise MPolicyStop(\"STOP: config render.m_default exists; a final m never comes from a default\")", "if \"m_default\" in render_cfg:", "raise MPolicyStop(\"STOP: config render.m_default exists; a final m never comes from a default\")"]}; toki315 m literals {}.

## STOP matrix

| condition | expected | observed |
|---|---|---|
| m unresolved: B NaN | STOP | STOP |
| m unresolved: claim 0 | STOP | STOP |
| m unresolved: B Inf | STOP | STOP |
| m <= 0: B negative | STOP | STOP |
| derived m above m_cap (no clamping) | STOP | STOP |
| calibration artifact missing | STOP | STOP |
| control hash mismatch | STOP | STOP |
| CPM D hash mismatch | STOP | STOP |
| PB D hash mismatch | STOP | STOP |
| spec (input) hash mismatch | STOP | STOP |
| cross-context artifact reference | STOP | STOP |
| artifact edited (SHA mismatch) | STOP | STOP |
| fallback / mock guess as final m (m not from calibration) | STOP | STOP |
| config render.m_default present (fallback source) | STOP | STOP |
| no m_policy -> would need a fallback | STOP | STOP |
| mock initial guess on a full panel | STOP | STOP |
| final spec carrying toki315 A/B/C m | STOP | STOP |
| final B/claim 0.9399 (< accepted_min) | STOP | STOP |
| final B/claim 0.9601 (> accepted_max) | STOP | STOP |
| final B/claim NaN | STOP | STOP |
| render key without calibration SHA | STOP | STOP |
| render key with another calibration SHA | STOP | STOP |

## Mock final with unresolved m (config without m_policy)

- preflight FAIL ['M_POLICY', 'CONTEXT_COUNT'], heavy_build_ready False; final spec carrying A/B/C m: FAIL ['M_POLICY', 'CONTEXT_COUNT']
- runner: rc 2, status `FAILED at preflight`, stages started ['preflight'], dmat job written False
- render_contexts: exit 5 in 0.4 s, parts []; `["M_POLICY STOP: render.m_policy.mode must be 'calibrate_b_claim' (got None)"]`

## calibrate_b_claim on a mock (2 contexts x 30 targets, real frozen D rows, validation controls)

exit 0 in 249.6 s; prediction written True; tail `['[E] render at m=1.5828 (calibrate_b_claim; 30 targets)', '[E] {"m": 1.5828224364222168, "n_targets": 30, "collapse_pb_max_diff": 0.0, "negative_counts": 0, "reuse": "{\'n_ctrl\': 18400, \'total_draws\': 48000, \'cells_used_gt1x\': 13757, \'max_reuse\': 11}", "render_seconds": 37.3, "B": 0.022445321057333815, "claim": 0.023755127165566853, "c_ctrl": 14.674333887742824, "b_over_claim": 0.94486217231741, "diffcos_median": 0.9999871379029704, "diffcos_p10": 0.9998687697069797, "diffcos_min": 0.9995352664668037, "diffcos_n_low": 0, "seconds": 50.3, "phase": "final"}', '[E] wrote part_E.h5ad', 'wrote /home/user/vcc/data/interim/_item2b_guard_tmp_32a7y256/render_cal/prediction.h5ad']`

| context | control | CPM D | PB D | seeds (rows, sha) | B at m=1 | claim at m=1 | ratio | derived m | rendered B | rendered claim | rendered B/claim | artifact SHA | verified | key has SHA | part |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D | `f22e71968487` | `8a15e73e2b43` | `ef35834d2963` | 90, `abcce4be068a` | 0.009454 | 0.023376 | 0.404449 | 1.532604 | 0.022158 | 0.023376 | 0.947892 | `995cda298033` | True | True | True |
| E | `41557555b3fe` | `73d579920416` | `35d1dfe58625` | 90, `939659cc1faf` | 0.009008 | 0.023755 | 0.379192 | 1.582822 | 0.022445 | 0.023755 | 0.944862 | `61c0815bf241` | True | True | True |

Calibration params per context: {"accepted_max": 0.96, "accepted_min": 0.94, "budget_ts": 50000.0, "calibration_m": 1.0, "canonical_output_cells": 400, "k_collapse": 200, "m_cap": 1.7, "pb_amplitude_abs": 0.2, "pb_reference_shrink": 0.6, "pool_k": 4, "target_ratio": 0.95, "untested_cpm_below": 5.0}

## Validation fixed explicit m (toki315 path), first targets per context

exit 0 in 234.6 s
- A: {'rows': 2000, 'differing_entries': 0, 'rows_identical': True, 'm_mode': 'fixed_explicit_validation_only', 'm': 1.54}
- B: {'rows': 2000, 'differing_entries': 0, 'rows_identical': True, 'm_mode': 'fixed_explicit_validation_only', 'm': 1.595}
- C: {'rows': 2000, 'differing_entries': 0, 'rows_identical': True, 'm_mode': 'fixed_explicit_validation_only', 'm': 1.6607}

## Checks

- PASS config_m_default_removed_and_renamed
- PASS config_m_policy_as_specified
- PASS code_m_default_only_in_stop_guard
- PASS code_no_toki315_m_on_final_path
- PASS stop_matrix_all_stop
- PASS mock_unresolved_m_preflight_fail
- PASS mock_unresolved_m_runner_stops_before_dmat
- PASS mock_unresolved_m_render_exit5_no_part
- PASS calibrate_mock_follows_policy
- PASS validation_fixed_m_rows_identical_toki315
