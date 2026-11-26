# VIP bridge export (real genome_wide_filtered.rds) — FAIL

verdict: **FAIL**: OOM at the 22G cap during the RNA counts export. The final directory was not created;
the partial tmp directory is not a result and is not model input. Per the 2026-10-14 rule:
status `blocked_local_memory`; no cap increase, no swap, no Python RDS parser, no bin attempt, no retry of
the filtered object.

## Run (one real run, code at commit 250777b)

- unit `vip-bridge-real-filtered-20261014-093125.scope`, MemoryMax=22G, MemorySwapMax=0, OOMPolicy=continue
- pre-checks: synthetic test PASS (6/6), input size / MD5 / SHA-256 match, no heavy process, 577 GB free,
  user manager `running`, final directory absent

| step marker | time | VmRSS (GiB) |
|---|---|---|
| READ_START | 09:31:45 | 0.245 |
| READ_COMPLETE | 09:33:44 | 19.477 |
| DIRECT_SLOT_DISCOVERY_COMPLETE | 09:33:44 | 19.477 |
| METADATA_EXPORT_COMPLETE | 09:33:46 | 19.490 |
| RNA_COUNTS_EXPORT_START | 09:33:46 | 19.490 |
| (killed) | 09:34:17 | 21.73 sampled, 21.964 max RSS |

| memory | value |
|---|---|
| /usr/bin/time max RSS | 21.964 GiB (23,030,604 kB) |
| cgroup memory.peak | 22.000 GiB (= cap) |
| sampled peaks | memory.current 22.00, anon 21.72, page cache 0.79 GiB |
| memory.swap.peak | 0 |
| memory.events | max 1047, oom 1, oom_kill 1 |
| exit | SIGKILL, 137 |

## Cause (verified on synthetic data)

Loading, slot discovery and the metadata export used only 0.013 GiB on top of the loaded object. During the
chunked `i.bin` write, process memory rose linearly, 19.48 → 21.72 GiB over 31 s, while 1.2 GB
(300,720,128 of 1,697,140,332 entries, 17.7 %) was written. Each 2e7-entry chunk leaves its subset copy and
the writeBin buffer as garbage. R's GC trigger scales with the heap (~19.5 GiB here), so no collection ran
before the cap.

`scripts/vip_bridge_gc_diag.R`, a synthetic 8 GiB heap with the identical write loop (record in
`run_logs/bridge_gc_diag.txt`):

| loop | VmRSS growth | max RSS |
|---|---|---|
| as in the exporter (no gc) | +1.906 GiB after i, +3.157 GiB after x | 12.25 GiB |
| gc() after every chunk | +0.000 GiB | 8.84 GiB |

So the failure comes from an exporter defect. It is not evidence that the object cannot fit in 22 GiB.
The fully written small files give `Dim` 19,068 × 326,247 and nnz 1,697,140,332 (median 5,316 per cell),
so the dgCMatrix is 18.97 GiB (12 B × nnz). A per-chunk `gc()` export would be expected to peak near
19.5–19.8 GiB. That expectation is NOT tested on the real file (forbidden without a new decision).

## Not obtained

Object manifest, matrix manifests, exported matrices, post-export audit (nCount / nFeature agreement, NTC,
VCC overlap). The partial files were read only for `Dim` / `p` above.

Records: `vip_bridge_memory.txt`, `run_logs/bridge_real_20261014-093125_{precheck.txt,wrapper.log,wrapper.log.timeseries.csv}`,
`run_logs/bridge_real_launcher.out`, `run_logs/bridge_gc_diag.txt`.
