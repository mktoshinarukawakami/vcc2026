"""A3: write source_registry.yaml + SHA256SUMS.txt from build_stats.json, shared_targets.json and input hashes."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import yaml

OUT = Path(__file__).resolve().parent
VCC = "/home/user/vcc/"
stats = {s["context_id"]: s for s in json.loads((OUT / "build_stats.json").read_text())}
shared = json.loads((OUT / "shared_targets.json").read_text())
hashes = {}
for line in Path(sys.argv[1]).read_text().splitlines():
    p, sm, h = line.split("|")
    size, mtime = sm.split(" ", 1)
    hashes[p] = {"path": VCC + p, "bytes": int(size), "mtime": mtime,
                 ("sha256" if "SIZE" not in h else "integrity"): (h if "SIZE" not in h else "size+mtime only (file >2 GB, not hashed)")}

AXIS_INPUTS = [hashes[k] for k in ["data/external/vcc_2026_controls/gene_names.csv",
                                   "data/raw/orion/metadata/gene_metadata.parquet",
                                   "configs/canonical_genes.yaml", "src/vcc2026/harmonize/genes.py"]]

PROV = {
    "replogle": dict(publication="Replogle et al. 2022, Cell (CRISPRi Perturb-seq)", assay="10x Chromium 3' scRNA-seq, CRISPRi dual-sgRNA (dCas9-KRAB)",
                     license="CC BY 4.0 (figshare 20029387; VERIFIED per configs/datasets.yaml)",
                     notes="docs/dataset_notes/replogle.md"),
    "nadig": dict(publication="Nadig et al. 2025, Nature Genetics (TRADE); GEO GSE264667", assay="10x Chromium 3' scRNA-seq, CRISPRi dual-sgRNA (Replogle library design)",
                  license="UNVERIFIED (configs/datasets.yaml: 'VERIFY'; GEO public deposit, bioRxiv version cc_by_nc_nd)",
                  notes="docs/dataset_notes/nadig.md"),
    "orion": dict(publication="X-Atlas/Orion, Huang et al. 2025 (HF Xaira-Therapeutics/X-Atlas-Orion)", assay="FiCS Perturb-seq (10x Chromium), CRISPRi dual-guide, genome-wide",
                  license="cc-by-nc-sa-4.0 (VERIFIED; human decision 2026-08-23: OK to use)",
                  notes="docs/dataset_notes/orion.md; GRCh38 2024-A reference"),
    "vcc2025": dict(publication="Arc Virtual Cell Challenge 2025 H1 hESC data (public GCS gs://arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025/ train+validation+test merged)",
                    assay="10x Flex (probe-based fixed RNA), CRISPRi dual-guide, 300 targets",
                    license="UNVERIFIED (configs/datasets.yaml: GCS bucket carries no licence statement)",
                    notes="docs/dataset_notes/vcc2025.md (2026-09-15: 3 partitions merged, NTC pooled 114,528 cells; val/test lack var gene_id -> symbol fallback)"),
    "replogle_k562_gwps_bulk": dict(publication="Replogle et al. 2022, Cell, K562 genome-wide screen, author condition-level bulk file K562_gwps_raw_bulk_01.h5ad",
                                    assay="10x Chromium 3' scRNA-seq CRISPRi (genome-wide), author per-condition mean counts (not single-cell)",
                                    license="CC BY 4.0 (figshare 20029387)",
                                    notes="reports/replogle_gwps_bulk_investigation.md, reports/gwps_raw_audit_and_replicate_check.md, reports/k562_norm_ncells_audit.md, reports/nadig_k562gw_qc.md"),
}
INPUTS = {
    "replogle": ["data/processed/replogle/pseudobulk.parquet"],
    "nadig": ["data/processed/nadig/pseudobulk.parquet"],
    "orion": ["data/processed/orion/pseudobulk.parquet"],
    "vcc2025": ["data/processed/vcc2025/pseudobulk.parquet"],
    "replogle_k562_gwps_bulk": ["data/interim/replogle_k562_gwps_bulk_shrinkable.parquet",
                                "data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy",
                                "data/raw/replogle/K562_gwps_raw_bulk_01.h5ad",
                                "data/interim/replogle_k562_gwps_bulk_delta.parquet"],
}
UPSTREAM = {
    "K562_essential": ["data/raw/replogle/k562_essential_control_de.h5ad"],
    "RPE1": ["data/raw/replogle/rpe1_essential_raw_singlecell_01.h5ad"],
    "Jurkat": ["data/raw/nadig/jurkat_raw_singlecell_01.h5ad"],
    "HepG2": ["data/raw/nadig/hepg2_raw_singlecell_01.h5ad"],
}
ROLE = {
    "K562_essential": ("training + evaluation", "F1 (K562-like) held-out truth"),
    "K562_gwps": ("training (source/input context); alternative F1 truth only if the Coordinator chooses it", "not the F1 primary"),
    "HCT116": ("training + evaluation", "F2"),
    "HEK293T": ("training + evaluation", "F3"),
    "RPE1": ("training + evaluation", "F4"),
    "Jurkat": ("training (source context)", "none (not a sealed fold in the brief)"),
    "HepG2": ("training (source context)", "none (not a sealed fold in the brief)"),
    "H1": ("training (source context); licence UNVERIFIED -> Coordinator to confirm", "none"),
}
CAVEATS = {
    "K562_essential": ["Same cell line as K562_gwps (different screen). When F1 is held out, K562_gwps (and any K562 data) must also be removed from training labels.",
                       "Source var has 8,563 expressed genes -> 7,795/18,533 detected; the rest NaN.",
                       "Same sgRNA library design as RPE1/Jurkat/HepG2 (guide-level leakage across those contexts is possible; A4 to decide)."],
    "K562_gwps": ["Reconstructed from author condition-level per-cell MEAN counts (CPM = mean/mean), not a true pseudobulk sum; num_cells_unfiltered weights.",
                  "Documented reconstruction concerns: reports/gwps_raw_audit_and_replicate_check.md (near-zero concordance vs Orion with the 1e-9 log recipe), reports/k562_norm_ncells_audit.md (norm vs n_cells rho=-0.96).",
                  "Agrees with Nadig DESeq2 K562-GW LFC (same screen) at per-target cosine ~0.93 (reports/nadig_k562gw_qc.md) - not an independent replicate.",
                  "This is the K562 source the frozen Safe production uses (vote source) -> a Safe-analog for F1 must drop it too.",
                  "total_umi / ctrl_total_umi / ctrl_n_cells are ESTIMATES (weighted mean UMI x num_cells_unfiltered), not count sums."],
    "HCT116": ["Genome-wide (18k targets); CPM basis = total_counts over all 38,606 source genes. R3 median -0.83 (all), -1.45 (ctrl_cpm>=5); 58% of targets below -0.5."],
    "HEK293T": ["Genome-wide (18k targets). R3 PASS but WEAK: median self-lfc -0.60 (all evaluable), -0.87 on targets with ctrl_cpm>=5; only 55% of targets below -0.5. Filter on kd_self_lfc for training labels."],
    "RPE1": ["Essential-gene panel; same library/pipeline as K562_essential."],
    "Jurkat": ["Essential-gene panel (Nadig); lowest depth (median ~10k UMI/cell).",
               "UPSTREAM R2 BUG FIXED HERE: processed/nadig/pseudobulk.parquet stores the UNION of the Jurkat+HepG2 var panels as detected_mask; 1,803 HepG2-only genes are structural zeros in Jurkat and are set undetected (NaN) here using the raw Jurkat h5ad var panel."],
    "HepG2": ["Essential-gene panel (Nadig); fewest NTC cells (4,976).",
              "UPSTREAM R2 BUG FIXED HERE: 1,062 Jurkat-only genes (union mask in processed/nadig/pseudobulk.parquet) set undetected using the raw HepG2 h5ad var panel."],
    "H1": ["10x Flex probe assay (different chemistry); CPM basis = axis sum; only 300 targets (25/300 overlap with the VCC2026 panel per notes).",
           "16 genes detected in validation/test partitions but not train were set undetected (AND mask, R2)."],
}

CPM_BASIS = {
    "orion": "counts / total_umi * 1e6; total_umi = sum of obs total_counts (all 38,606 source genes)",
    "replogle": "counts / total_umi * 1e6; total_umi = sum of author obs UMI_count (whole transcriptome; X holds only the expressed-gene subset)",
    "nadig": "counts / total_umi * 1e6; total_umi = sum of author obs UMI_count (whole transcriptome; X holds only the expressed-gene subset)",
    "vcc2025": "counts / total_umi * 1e6; total_umi = sum of counts on the 18,102-gene resolved axis",
    "replogle_k562_gwps_bulk": "per-condition mean counts / mean UMI_count_unfiltered * 1e6, num_cells_unfiltered-weighted mean over guide-pair rows",
}
contexts = {}
for cid, s in stats.items():
    ds = s["dataset_id"]
    role, fold = ROLE[cid]
    contexts[cid] = {
        "dataset_id": ds, "cell_line": s["cell_line"], "context": "none",
        "assay": PROV[ds]["assay"], "publication_source": PROV[ds]["publication"], "license": PROV[ds]["license"],
        "provenance_notes": PROV[ds]["notes"],
        "inputs": [hashes[p] for p in INPUTS[ds]],
        "upstream_raw": [hashes[p] for p in UPSTREAM.get(cid, [])],
        "output": {"npz": s["npz"], "sha256": s["npz_sha256"], "bytes": s["npz_bytes"]},
        "n_targets": s["n_targets"], f"n_targets_n_cells_ge{shared['X']}": s[f"n_targets_n_cells_ge{shared['X']}"],
        "n_targets_n_cells_ge50": s["n_targets_n_cells_ge50"], "median_n_cells": s["median_n_cells"],
        "n_genes_detected_of_18533": s["n_genes_detected_of_18533"],
        "vcc300_panel_targets_present": shared["per_context"][cid]["vcc300_panel_overlap"],
        "ctrl_n_cells": s["ctrl_n_cells"], "axis_umi_fraction": s["axis_umi_fraction"],
        "cpm_basis": None,
        "qc": {"r3_kd_self_target": s["r3_kd"], "nan_in_detected_columns": s["nan_in_detected_cols"],
               "inf_count": s["inf_count"], "non_nan_in_undetected_columns": s["non_nan_in_undetected_cols"],
               "target_symbol_collisions": len(s["target_symbol_collisions"]),
               "rows_with_differing_detected_mask": s["mask_mismatch_rows"],
               "genes_set_undetected_due_to_mask_disagreement": s.get("n_genes_mask_disagree_set_undetected", 0),
               "status": "PASS" if (s["r3_kd"]["status"] == "PASS" and s["nan_in_detected_cols"] == 0 and s["inf_count"] == 0
                                    and s["non_nan_in_undetected_cols"] == 0) else "FAIL"},
        "allowed_role": role, "sealed_fold": fold, "caveats": CAVEATS[cid],
    }
    contexts[cid]["cpm_basis"] = CPM_BASIS[ds]
    contexts[cid]["qc"]["genes_removed_by_own_var_panel_override"] = s.get("n_genes_removed_by_own_var_panel", 0)

reg = {
    "registry_version": "round_02_020_sprint/A3 v1 (2026-10-17)",
    "producer": "A3 Data Adapter & Provenance; code: A3_data/build_pb.py, analyze_overlap.py, gen_registry.py",
    "contract": "ROUND2_BRIEF.md 'Shared data contract' (targets, genes, lfc, dcpm, ctrl_cpm, detected, n_cells) + Coordinator addendum 2026-10-17 (total_umi int64[n_t], ctrl_total_umi int64, ctrl_n_cells int64; K562_gwps values are estimates); optional extras documented in DATA_REPORT.md",
    "gene_axis": {"genes": "18,533 symbols, exact order of data/external/vcc_2026_controls/gene_names.csv (header dropped)",
                  "resolved_to_ensembl": 18102, "unresolved_always_undetected": 431, "inputs": AXIS_INPUTS},
    "f1_k562_choice": "K562_essential (Replogle 2022 K562 essential, single-cell pseudobulk). K562_gwps is provided as a training/input context.",
    "shared_targets": "A3_data/shared_targets.json, A3_data/shared_targets_pairwise_all.csv (by target symbol)",
    "contexts": contexts,
    "excluded": {
        "jiang (30 contexts: A549/BxPC3/HAP1/HT29/K562/MCF7 x IFNB/IFNG/INS/TGFB1/TNFA)": {
            "input": hashes["data/processed/jiang/pseudobulk.parquet"],
            "reason": ["Not in the ROUND2_BRIEF allowed-source list (needs Coordinator/human approval).",
                       "QC incomplete: formal R3 (per-target Wilcoxon kd_check + NTC split-half) run only for TGFB1 (A549, K562); IFNG/TNFA/IFNB/INS have only the pseudobulk self-log2FC proxy (docs/dataset_notes/jiang.md).",
                       "Stimulated contexts only (no unstimulated 'none'); 45-62 targets per context; median 2.8-7.1k UMI/cell; ~40% of source gene symbols unresolved.",
                       "Its K562 contexts would leak into the F1 (K562) hold-out."]},
        "marson_cd4t (GSE314342 CD4+ T)": {"reason": "FORBIDDEN by ROUND2_BRIEF without new human approval; not read."},
        "vip_k562*": {"reason": "FORBIDDEN by ROUND2_BRIEF without new human approval; not read."},
        "KOLF (KOLF2.1J)": {"reason": "FORBIDDEN by ROUND2_BRIEF (separate track); not read."},
        "VCC2026 hidden perturbation truth": {"reason": "FORBIDDEN; none used. Only gene_names.csv (axis) and pert_counts.csv (panel target list, for coverage counts) were read from data/external/vcc_2026_controls/.",
                                              "inputs": [hashes["data/external/vcc_2026_controls/pert_counts.csv"]]},
        "Nadig DE summary statistics (K562 GenomeWide / Essential LFC + lfcSE, figshare 29498366)": {
            "inputs": [hashes[p] for p in hashes if p.startswith("data/raw/nadig_de/")],
            "reason": "Allowed source but NOT convertible to the npz contract (DESeq2 LFC/SE only; no counts, so no CPM/dcpm/ctrl_cpm). Available as an auxiliary K562 lfc label set / replicate check."},
        "data/raw/lincs": {"reason": "Not in the allowed-source list; not read."},
        "K562 GWPS raw single-cell (K562_gwps_raw_singlecell_01.h5ad, 65.8 GB)": {"reason": "Not downloaded (user hold; no large downloads in this sprint)."},
    },
}
(OUT / "source_registry.yaml").write_text(yaml.safe_dump(reg, sort_keys=False, allow_unicode=True, width=160))

files = sorted([p for p in OUT.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt"])
lines = []
for p in files:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    lines.append(f"{h.hexdigest()}  {p.relative_to(OUT)}")
(OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
