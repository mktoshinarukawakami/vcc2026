# VIP genome_wide_filtered.rds — D1 load-only: FAIL

verdict: **FAIL** (memory: readRDS alone peaked at 19.47 GiB, above the 18 GiB limit; then OOM-killed at the 20 GiB cap)

No `vip_filtered_load_only.json` exists: the process was killed before writing its `.tmp`, so nothing was
published. Per the 2026-10-14 instruction: cap NOT raised, NO retry, D2 NOT run.

## Run

- unit `vip-d1-20261014-084522.scope`, `MemoryMax=20G`, `MemorySwapMax=0`, `OOMPolicy=continue`
- R 4.5.2, Matrix 1.7.6, SeuratObject 5.4.0 (`.r-lib` first in `.libPaths()`)
- input `genome_wide_filtered.rds`: size 3,611,371,127, MD5 ac52c41233fc7a5a5c3810e0a075007f,
  SHA-256 8012b3ac300034bb0ce6b22dfd258b1cc9581699bf93bfe7b0c52a8c4dbd9fe1 (all matched before the run)
- no other heavy process; user manager `running`
- an earlier launch (08:44:17) aborted in pre-checks, before readRDS: the user manager was `degraded` because
  my own earlier cap-test scope (OOMPolicy=stop) had failed. That unit was reset and the launcher re-run. This
  was not a retry after a D1 gate failure.

## Memory

| measure | value |
|---|---|
| readRDS time | 92.7 s |
| VmHWM right after readRDS (in-process) | **19.466 GiB** |
| /usr/bin/time max RSS (whole run) | **19.970 GiB** (20,940,056 kB) |
| cgroup memory.peak | 20.000 GiB (= MemoryMax) |
| sampled 1 s peak anon / page cache | 19.870 GiB / 0.005 GiB |
| memory.swap.peak | 0 |
| memory.events | max 63, **oom 1, oom_kill 1**, oom_group_kill 0 |
| exit | signal 9 (SIGKILL), wrapper exit 137 |
| wall time | 2:27.5 |
| major / minor page faults | 1 / 5,239,578 |

## What failed and where

1. **readRDS itself is over the limit.** The object was fully deserialized (the "readRDS done" line printed),
   but peak RSS at that point was already 19.466 GiB, above the 18 GiB FAIL line and far above 16 GiB GREEN.
   The memory is process memory, not page cache (page cache 0.005 GiB).
2. **Kill after readRDS.** About 55 s after readRDS finished, the process reached the 20 GiB cap and was
   OOM-killed. It was then in the accessor phase (class / version / Assays / Layers / ncol / nrow /
   meta.data column names / `LayerData(counts)`). The log has no per-step markers in that phase, so which
   call allocated the extra ~0.5 GiB cannot be identified. A plausible but unverified candidate is
   `LayerData()`: it attaches dimnames to the returned matrix, which could duplicate part of the object.

Interpretation (unverified): one R session needs ~19.5 GiB just to hold this object. For a dgCMatrix
(12 bytes per stored entry) that means roughly 1.6–1.7e9 non-zeros, i.e. about 5,000 detected genes per cell
across 326,247 cells. The nnz was never measured.

## Not obtained (D1 did not complete)

class/version, assays/layers, counts class/dim/sparsity, metadata columns. The only knowledge of these is the
third-party export log (Seurat, Assay5, single `counts` layer, 19,068 × 326,247 dgCMatrix), which this run
could not confirm.

## Partial log

```
readRDS ...
readRDS done in 92.7 s; VmHWM 19.466 GiB
Command terminated by signal 9
	Maximum resident set size (kbytes): 20940056
memory.max=21474836480 memory.swap.max=0
memory.peak=21474836480 memory.swap.peak=0 memory.current=11390976
sampled_1s_peak anon=21335310336 file=5275648
memory.events: low 0 high 0 max 63 oom 1 oom_kill 1 oom_group_kill 0
EXIT=137
```

Full record: `vip_filtered_load_only_memory.txt`; raw logs: `run_logs/d1_20261014-084522_{precheck.txt,wrapper.log}`.
