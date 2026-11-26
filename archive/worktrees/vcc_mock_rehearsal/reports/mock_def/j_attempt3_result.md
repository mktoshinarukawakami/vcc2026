# J full prep attempt 3 (j-full-prep-attempt3)

**YELLOW_PASS_RESOURCE_INTENSIVE** — mock_def_full_rehearsal: passed_yellow (mock only; never submitted, never uploaded)

- result json `reports/mock_def/j_attempt3_result.json` sha256 `c64628cb553efdfb74008316aeb6c5c3b41c566087396c7d96b4033bf7be3019`
- watchdog `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5` (attempt-2 watchdog, rules and thresholds unchanged)
- dry-run accepted from the previous attempt: log sha256 `658e5c8c7c6fd5e77125ce638399b17798dd556667b72070f0a4a989e719b0aa`, rc 0, targets verified True
- elapsed {'started': '2026-10-16T14:55:22+09:00', 'finished': '2026-10-16T15:23:53+09:00', 'wall_s': 1710.9, 'monotonic_s': 1710.9}
- wrapper rc 0; prep scope [{'step': 'prep', 'unit': 'vcc-mock-def-full-prep-145723', 'rc': 0, 'seconds': 1576.0, 'memory_peak_gib': 23.7, 'swap_peak_gib': 34.9, 'oom': False, 'journal': ['Started vcc-mock-def-full-prep-145723.scope - [systemd-run] /usr/bin/bash scripts/production/prep_and_submit.sh /home/user/vcc_mock_rehearsal/data/interim/production_runs/mock_def_full/prediction.h5ad /home/user/vcc_mock_rehearsal/data/interim/production_runs/mock_def_full/mock_only/prediction.vcc /home/user/vcc_mock_rehearsal/reports/mock_def/normalized_spec.json.', 'vcc-mock-def-full-prep-145723.scope: Consumed 15min 33.177s CPU time over 26min 15.946s wall clock time, 23.7G memory peak, 34.9G memory swap peak.']}]
- watchdog stops []; observed ['SWAP_GT_4GIB', 'MEMAVAILABLE_LT_1GIB']
- memory {'peak_rss_gib': 23.090206146240234, 'peak_cgroup_memory_gib': 23.736793518066406, 'peak_cgroup_swap_gib': 34.957027435302734, 'peak_system_swap_used_gib': 35.817684173583984, 'min_swap_free_gib': 12.182315826416016, 'min_mem_available_gib': 0.5096855163574219, 'mem_available_lt1_seconds': 225.6815533500012, 'psi_peak': {'some_avg10': 55.18, 'some_avg60': 29.09, 'some_avg300': 10.23, 'full_avg10': 55.18, 'full_avg60': 29.09, 'full_avg300': 10.23}, 'psi_full_avg60_ge50_longest_s': 0.0, 'cgroup_cpu_usage_s': 932.975732, 'process_tree': {'rchar': 129821160991, 'wchar': 73299657982, 'read_bytes': 259652550656, 'write_bytes': 73310482432, 'cpu_s': 927.4399999999999}}
- .vcc `/home/user/vcc_mock_rehearsal/data/interim/production_runs/mock_def_full/mock_only/prediction.vcc` 3924049920 bytes, sha256 `ec455ba9e3d023e8761f1a6910bee96a7349d4c32d38b37bb4a174bba98d711d`
- mock metadata {'mock_only': True, 'submission_allowed': False, 'source_context_mapping': {'D': 'A', 'E': 'B', 'F': 'C'}, 'spec_sha256': '5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab', 'resolved_spec_sha256': 'b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141', 'prediction_sha256': 'e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72'}

| check | result |
|---|---|
| wrapper_rc_0 | PASS |
| prep_rc_0 | PASS |
| no_signal | PASS |
| oom_0 | PASS |
| oom_kill_0 | PASS |
| no_watchdog_stop | PASS |
| state_J_PASS | PASS |
| gate_COMPLETE | PASS |
| vcc_exists | PASS |
| vcc_nonzero | PASS |
| sha_file_present | PASS |
| record_present | PASS |
| submit_count_0 | PASS |
| upload_count_0 | PASS |
| vcc_sha_eq_sha_file | PASS |
| vcc_sha_eq_record | PASS |
| vcc_sha_eq_state | PASS |
| vcc_bytes_eq_record | PASS |
| record_input_is_validated_prediction | PASS |
| prep_complete_line | PASS |
| contexts_DEF | PASS |
| targets_300_verified | PASS |
| cells_400_per_target | PASS |
| genes_18533 | PASS |
| mock_only_true | PASS |
| submission_allowed_false | PASS |
| mapping_DA_EB_FC | PASS |
| prep_inputs_unchanged | PASS |
| dry_run_log_unchanged | PASS |
