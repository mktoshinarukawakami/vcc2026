# VIP bridge export report

verdict: **PASS**

- object: Seurat version 5.0.0, project SeuratProject
- R R version 4.5.2 (2025-10-31), Matrix 1.7.6, SeuratObject 5.4.0; readRDS 85.4 s
- memory: time -v max RSS 19.863 GiB, cgroup peak 21.002 GiB, swap peak 0, events {'low': 0, 'high': 8817, 'max': 0, 'oom': 0, 'oom_kill': 0, 'oom_group_kill': 0}
- export total 19.217 GiB in /home/user/vcc_exp/data/interim/vip_k562_filtered_bridge

## assays / layers
- RNA: Assay5; layers {"counts": {"class": "dgCMatrix", "dim": [19068, 326247]}}
- GDO: Assay; layers {"counts": {"class": "dgCMatrix", "dim": [57050, 326247]}, "data": {"class": "dgCMatrix", "dim": [57050, 326247]}, "scale.data": {"class": "matrix", "dim": [0, 0]}}
- skipped (not exported): {"RNA": [], "GDO": []}
- other slots: {"reductions": null, "graphs": null, "neighbors": null, "commands": null, "misc": null, "tools": null, "images": null}

## exported matrices (dgCMatrix; int32 Dim/p/i zero-based, float64 x, little-endian)
- RNA__counts: shape [19068, 326247], nnz 1,697,140,332, 18.968 GiB
- GDO__counts: shape [57050, 326247], nnz 9,300,535, 0.105 GiB

## metadata columns
- 326247 rows; orig.ident (character), nCount_RNA (numeric), nFeature_RNA (integer), nCount_GDO (numeric), guide (character), gene (character), sample (character), nFeature_GDO (integer)

## step markers
- READ_START 2026-10-14T15:00:04 VmRSS 0.245 GiB, VmHWM 0.245 GiB
- READ_COMPLETE 2026-10-14T15:01:29 VmRSS 19.477 GiB, VmHWM 19.477 GiB
- DIRECT_SLOT_DISCOVERY_COMPLETE 2026-10-14T15:01:29 VmRSS 19.477 GiB, VmHWM 19.477 GiB
- METADATA_EXPORT_COMPLETE 2026-10-14T15:01:31 VmRSS 19.484 GiB, VmHWM 19.494 GiB
- RNA_COUNTS_EXPORT_START 2026-10-14T15:01:31 VmRSS 19.484 GiB, VmHWM 19.494 GiB
- RNA_COUNTS_EXPORT_COMPLETE 2026-10-14T15:04:02 VmRSS 19.491 GiB, VmHWM 19.863 GiB
- GUIDE_EXPORT_COMPLETE 2026-10-14T15:04:03 VmRSS 19.491 GiB, VmHWM 19.863 GiB
- MANIFEST_COMPLETE 2026-10-14T15:04:03 VmRSS 19.491 GiB, VmHWM 19.863 GiB
- BRIDGE_COMPLETE 2026-10-14T15:04:04 VmRSS 19.491 GiB, VmHWM 19.863 GiB
