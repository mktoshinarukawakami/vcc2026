# VIP bridge run 2 — classification

verdict: **GREEN_PASS**

## required (all must hold)
- r_exit_code_zero: ok
- no_signal: ok
- oom_zero: ok
- oom_kill_zero: ok
- swap_peak_zero: ok
- bridge_complete: ok
- scope_settings_verified: ok
- atomic_rename_complete: ok
- csc_audit_pass: ok
- ncount_all_cells_match: ok
- nfeature_all_cells_match: ok
- metadata_cell_order_match: ok

## yellow triggers
- max_events_nonzero: False
- max_rss_gt_green_limit: False
- memory_peak_near_22g: False
- high_events_many: False

## memory
- {"max_rss_gib": 19.862762451171875, "memory_peak_gib": 21.002391815185547, "swap_peak": 0, "events": {"low": 0, "high": 8817, "max": 0, "oom": 0, "oom_kill": 0, "oom_group_kill": 0}, "memory_high": "22548578304", "memory_max": "23622320128", "swap_max": "0", "at_current_peak_gib": {"anon": 19.69931411743164, "file": 1.2221603393554688, "file_dirty": 0.18360519409179688, "file_writeback": 0.0, "kernel": 0.07330703735351562}, "sampled_proc_rss_gib": 19.863101959228516}

## progress
- {"RNA__counts/i": {"chunks_done": 85, "n_chunks": 85, "pct": 100.0}, "RNA__counts/x": {"chunks_done": 85, "n_chunks": 85, "pct": 100.0}, "GDO__counts/i": {"chunks_done": 1, "n_chunks": 1, "pct": 100.0}, "GDO__counts/x": {"chunks_done": 1, "n_chunks": 1, "pct": 100.0}}

- export total 19.217 GiB
- GDO per-cell (informational): {"layers": ["GDO__counts"], "cells_in_layers": 326247, "duplicate_cells_across_layers": 0, "meta_rownames_equal_cells_in_order": true, "meta_rownames_equal_cells_as_set": true, "nCount_GDO_equal_colsum": 326247, "nCount_GDO_max_abs_diff": 0.0, "nFeature_GDO_equal_diff_p": 326247, "nFeature_GDO_max_abs_diff": 0.0, "all_cells_match": true}
