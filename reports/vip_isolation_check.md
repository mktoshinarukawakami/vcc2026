# VIP resource isolation (production path)

verdict: **PASS**

- scanned 37 tracked production files; VIP / R / MemoryHigh / VIP-memory / VIP env / dotenv references: 0
- modules loaded by the production entry points: 637; from vcc_exp or VIP: none
- this process cgroup `/init.scope` memory.high = max; user manager []
- production resources (configs/production_resources.yaml): `{"launcher": "systemd-run --user --scope", "memory_high": "none", "oom_policy": "continue", "stages": {"dmat": {"memory_max": "23G", "memory_swap_max": "8G"}, "render": {"memory_max": "23G", "memory_swap_max": "8G"}, "prep": {"memory_max": "none", "memory_swap_max": "none"}}}`
- env files: none; VIP_* / R_* variables set: none
- cache keys / source registry / stage code VIP entries: none
- VIP plan status: `closed_rejected_reproducibility`

## Checks

- PASS no_vip_reference_in_production_files
- PASS no_vip_or_vcc_exp_imports
- PASS no_inherited_memory_high
- PASS production_resources_independent
- PASS no_shared_env_files
- PASS no_vip_or_r_env_vars
- PASS no_vip_in_cache_keys_or_registry
- PASS vip_status_closed_rejected_reproducibility
