"""Merge VCC2025 (H1 hESC) train + validation + test partitions into one
pseudobulk.parquet (2026-09-15, external repo review item 1).

Diagnosis: `data/processed/vcc2025/pseudobulk.parquet` previously covered
only the TRAINING partition (150 targets) -- by design a train/test split
uses disjoint target sets, so it only overlapped the official VCC2026
300-target panel at 13/300 (checked via scripts/h1_delta_source.py). The
public top-team repo (kaipengm2, LB #82) downloads and evidently pools all
three VCC2025 partitions as its H1_2025 source. We already had validation
(50 targets) and test (100 targets) raw h5ad files on disk (downloaded
2026-08-24, sha256-verified against kaipengm2's sources.json checksums) but
had never adapted them.

`adata_Validation.h5ad`/`adata_Test.h5ad` have NO var/gene_id column (unlike
training) -- src/vcc2026/io/adapters/vcc2025.py `run_adapter` now falls back
to the broad symbol->Ensembl reference for these (verified: identical
18,080-gene panel/order across all three partitions -- see that file's
2026-09-15 comment).

R2: targets are checked for cross-partition collisions before concatenating
(a real train/test split should have none; logged either way, not assumed).

CLI: uv run --no-sync python scripts/merge_vcc2025_partitions.py
Writes data/processed/vcc2025/pseudobulk.parquet (overwrites the
train-only version; the guide_level/noise_model parquets are left as
train-only since H1 is only used here as a delta SOURCE, which only reads
pseudobulk.parquet).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from vcc2026.io.adapters.vcc2025 import run_adapter  # noqa: E402

PARTITIONS = {
    "train": REPO / "data" / "raw" / "vcc2025_real" / "train" / "adata_Training.h5ad",
    "validation": REPO / "data" / "raw" / "vcc2025_real" / "validation" / "adata_Validation.h5ad",
    "test": REPO / "data" / "raw" / "vcc2025_real" / "test" / "adata_Test.h5ad",
}
OUT = REPO / "data" / "processed" / "vcc2025" / "pseudobulk.parquet"


def main() -> None:
    frames = {}
    for name, path in PARTITIONS.items():
        out = run_adapter(h5ad_path=path)
        pb = out.pseudobulk.copy()
        pb["source_partition"] = name
        targets = set(pb.target_gene) - {"non-targeting"}
        print(f"[{name}] {out.n_cells_total} cells, {len(targets)} targets, "
              f"gene_mapping_n_unmatched={out.gene_mapping_n_unmatched}, "
              f"target_unresolved={out.target_symbols_unresolved}", flush=True)
        frames[name] = pb

    all_targets = {}
    for name, pb in frames.items():
        for t in set(pb.target_gene) - {"non-targeting"}:
            all_targets.setdefault(t, []).append(name)
    collisions = {t: ps for t, ps in all_targets.items() if len(ps) > 1}
    print(f"\ncross-partition target collisions: {len(collisions)}", flush=True)
    if collisions:
        print(f"  {collisions}", flush=True)

    # Schema primary key is (dataset_id, cell_line, context, target_gene) --
    # one non-targeting row PER PARTITION would violate that (and break
    # apply_kd_quality.py's one_to_one merge). Pool all 3 partitions' NTC
    # cells into a single combined control row instead of picking one
    # partition or leaving duplicates (a larger pooled NTC is also the more
    # statistically sound reference for downstream CPM/delta computation).
    import numpy as np
    all_ntc = [pb[pb.target_gene == "non-targeting"].iloc[0] for pb in frames.values()]
    pooled_counts = np.sum([np.asarray(r["counts"], dtype=np.int64) for r in all_ntc], axis=0)
    pooled_mask = np.logical_or.reduce([np.asarray(r["detected_mask"], dtype=bool) for r in all_ntc])
    pooled_n_cells = int(sum(r["n_cells"] for r in all_ntc))
    pooled_total_umi = int(sum(r["total_umi"] for r in all_ntc))
    pooled_ntc = all_ntc[0].copy()
    pooled_ntc["counts"] = pooled_counts.tolist()
    pooled_ntc["detected_mask"] = pooled_mask.tolist()
    pooled_ntc["n_cells"] = pooled_n_cells
    pooled_ntc["total_umi"] = pooled_total_umi
    pooled_ntc["median_umi_per_cell"] = pooled_total_umi / pooled_n_cells  # mean approx; no per-cell data to pool an exact median
    pooled_ntc["source_partition"] = "train+validation+test"
    print(f"\npooled non-targeting: {pooled_n_cells} cells (train={all_ntc[0]['n_cells']}, "
          f"validation={all_ntc[1]['n_cells']}, test={all_ntc[2]['n_cells']})", flush=True)

    perturbed = pd.concat([pb[pb.target_gene != "non-targeting"] for pb in frames.values()], ignore_index=True)
    merged = pd.concat([perturbed, pd.DataFrame([pooled_ntc])], ignore_index=True)
    n_unique_perturbed = merged[merged.target_gene != "non-targeting"].target_gene.nunique()
    dup_keys = merged.duplicated(subset=["dataset_id", "cell_line", "context", "target_gene"]).sum()
    print(f"merged: {len(merged)} rows, {n_unique_perturbed} unique perturbed targets, "
          f"1 pooled non-targeting row, {dup_keys} duplicate primary keys", flush=True)
    assert dup_keys == 0, "primary key (dataset_id, cell_line, context, target_gene) is not unique"

    # source_partition was only for this script's own logging/collision-check
    # above -- the committed pseudobulk schema (SCHEMAS["pseudobulk"] in
    # vcc2026.schema, enforced strictly by apply_kd_quality.py) doesn't carry
    # a provenance column, so drop it before writing.
    merged = merged.drop(columns=["source_partition"])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    merged.to_parquet(OUT, index=False)
    print(f"written {OUT}", flush=True)


if __name__ == "__main__":
    main()
