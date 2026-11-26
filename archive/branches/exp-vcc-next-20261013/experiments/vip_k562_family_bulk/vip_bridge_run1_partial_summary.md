# VIP bridge run 1 — partial tmp directory (inventory before deletion)

- realpath: `/home/user/vcc/data/interim/vip_k562_filtered_bridge.tmp.148095` (worktree path `data/interim/vip_k562_filtered_bridge.tmp.148095`)
- directory size: 1,333,047,916 bytes (1.241 GiB), 24 files; per-file list: `vip_bridge_run1_partial_inventory.tsv`
- run ID: `20261014-093125` (unit `vip-bridge-real-filtered-20261014-093125.scope`, stage-script pid 148095)
- exporter: git commit `250777bbe23da5fcd04820d2b0a41d803321bb44`, blob `6f7f1376e730e24e97ffc628ccea9a12948f5609`, SHA-256 `95cb1d7bec30e9cce3de84f55c729ccde7bcb35783dfb4a0c0e44ff161c6332e` (scripts/vip_rds_bridge_export.R)
- RNA__counts/i.bin written: 300,720,128 of 1,697,140,332 entries = 17.7 % (x.bin never started)
- not present: object_manifest.json, any matrix_manifest.json, x.bin (export stopped inside the i loop)
- guard file: `experiments/vip_k562_family_bulk/run_logs/bridge_real_ATTEMPTED` (kept)
- failure report: `experiments/vip_k562_family_bulk/vip_bridge_export_report.md` / `.json` (kept, commit 616f178)
- memory report: `experiments/vip_k562_family_bulk/vip_bridge_memory.txt` (kept, commit 616f178)
- SHA-256 computed for every partial file < 100 MiB (metadata, dim.bin, p.bin); not for the 1.2 GB partial i.bin

## kept records (SHA-256 at deletion time)
- `run_logs/bridge_real_ATTEMPTED`: f902189e3f26b0877de8012f7598bc6636094877982cc7a9e816143e0df7a2d9
- `run_logs/bridge_real_20261014-093125_precheck.txt`: 61de623f5738c6f43307a245d5dd06954d3ed864cba895d5bb45dff21b73db79
- `run_logs/bridge_real_20261014-093125_wrapper.log`: a19fd57f132bfeab94d173c679f88a74086363737779bd673f9237cf3fdf478b
- `run_logs/bridge_real_20261014-093125_wrapper.log.timeseries.csv`: 7bd556c0ecdb4e0dc801f0d436d943b5a6b843dbeed19c0e8051cb0052b444c8
- `run_logs/bridge_real_launcher.out`: 1692b48c4ff968453f8d23521071e6b7cf6553bec1bd45edb2405f3dcfc69dae
- `vip_bridge_export_report.md`: d8c2df619284e5beabee760643a8b8b4fdcc20c6d4e149ffc1ed3c246c37dd82
- `vip_bridge_export_report.json`: ac56bd19026871819a428146e66c03b051b06a91a0e5b214515f19f5052ae35e
- `vip_bridge_memory.txt`: 41145ec0c32748bd052bc842bff090b26de696f83815685facc13d60f97ca628

The partial directory was never used as model input. It is deleted after this record (see deletion line below).
- deletion: `/home/user/vcc/data/interim/vip_k562_filtered_bridge.tmp.148095` removed 2026-10-14T11:03:08+09:00 after realpath check (final output directory absent); guard, logs and reports kept
