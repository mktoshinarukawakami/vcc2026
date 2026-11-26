# VIP bridge exporter — multi-chunk memory stress test (fixed exporter)

verdict: **PASS**

Definitions: rss: VmRSS after gc() following each chunk (CHUNK lines); rss_diff: median(last 10 chunks) - median(first 10 chunks), i then x in run order; PASS <= 256 MiB; clear_monotone_increase: Spearman rho(chunk no, RSS) >= 0.8 AND linear-fit rise over the run >= 64 MiB; h1_cap: loaded heap (VmRSS at READ_COMPLETE expected ~object.size + 0.25 GiB) + 2.52 GiB, the real run's headroom

| run | chunk | chunks/vector | RSS first10 / last10 median (GiB) | diff (MiB) | rho | rise (MiB) | exit/oom/kill/swap | exact | PASS |
|---|---|---|---|---|---|---|---|---|---|
| T1_small_matrix | 5,000 | {'RNA__counts/i': 156, 'RNA__counts/x': 156} | 0.2460 / 0.2460 | 0.0 | 0.00 | 0.0 | True/True/True/True | True | PASS |
| H1_heap_scaled | 4,000,000 | {'RNA__counts/i': 100, 'RNA__counts/x': 100} | 4.7160 / 4.7160 | 0.0 | 0.00 | 0.0 | True/True/True/True | True | PASS |

## criteria
- T1_small_matrix: exit_0=ok, oom_0=ok, oom_kill_0=ok, swap_peak_0=ok, finalize_pass=ok, output_exact=ok, ge_100_chunks_per_vector=ok, rss_diff_le_256MiB=ok, no_clear_monotone_increase=ok, no_chunk_object_left=ok
- H1_heap_scaled: exit_0=ok, oom_0=ok, oom_kill_0=ok, swap_peak_0=ok, finalize_pass=ok, output_exact=ok, ge_100_chunks_per_vector=ok, rss_diff_le_256MiB=ok, no_clear_monotone_increase=ok, no_chunk_object_left=ok, scope_settings_verified=ok

## memory vs cap (page cache counts toward memory.peak)
- T1_small_matrix: memory.high max, max events 0, high events 0; memory.stat at memory.current peak (GiB) {'anon': 0.231, 'file': 0.018, 'file_dirty': 0.009, 'file_writeback': 0.0, 'kernel': 0.002}
- T1_small_matrix: cap 2G, VmRSS at READ_COMPLETE 0.246 GiB, max RSS 0.246 GiB, memory.peak 0.257 GiB, sampled anon / page-cache peak 0.231 / 0.018 GiB, events {'low': 0, 'high': 0, 'max': 0, 'oom': 0, 'oom_kill': 0, 'oom_group_kill': 0}
- H1_heap_scaled: memory.high 6718226432, max events 0, high events 3698; memory.stat at memory.current peak (GiB) {'anon': 3.636, 'file': 2.609, 'file_dirty': 0.0, 'file_writeback': 0.0, 'kernel': 0.008}
- H1_heap_scaled: cap 7431M, VmRSS at READ_COMPLETE 4.716 GiB, max RSS 4.790 GiB, memory.peak 6.259 GiB, sampled anon / page-cache peak 4.775 / 2.727 GiB, events {'low': 0, 'high': 3698, 'max': 0, 'oom': 0, 'oom_kill': 0, 'oom_group_kill': 0}

## control: run-1 exporter (250777b, no gc) on H1, same cap and chunk
- {"exporter": "250777b (run 1, no gc)", "cap": "7431M", "memory_high": "6407M", "chunk": 4000000, "log": "experiments/vip_k562_family_bulk/run_logs/bridge_stress_control_250777b_20261014-145029_wrapper.log", "anon_growth_after_export_start_mib": 1770.39453125, "events": {}, "signalled": null, "maxrss_gib": 0.0, "sensitivity_demonstrated": true}

Per-chunk table: `vip_bridge_gc_stress_memory.tsv`.
