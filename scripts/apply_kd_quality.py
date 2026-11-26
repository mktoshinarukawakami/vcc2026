"""Phase 3.5/4 diagnostic (a): compute per-target kd_quality from each
dataset's already-reduced pseudobulk.parquet (no re-streaming — CLAUDE.md
R5) and merge it back in, in place.

Applied to all 5 datasets uniformly (not just orion) since the technique is
generic and every dataset's pseudobulk table already has what it needs
(`counts`, `total_umi`, an NTC row per (cell_line, context)). orion is the
one that specifically needed this: its per-cell data is already discarded
post-full-ingest, so the standard per-target `kd_check` can no longer run
for it without a full re-download.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from vcc2026.harmonize.genes import resolve_active_axis
from vcc2026.qc.checks import pseudobulk_kd_quality
from vcc2026.schema import SCHEMAS

REPO_ROOT = Path(__file__).resolve().parents[1]
PROCESSED = REPO_ROOT / "data" / "processed"
DATASETS = ["orion", "jiang", "replogle", "nadig", "vcc2025"]


def main() -> None:
    axis = resolve_active_axis()
    print(f"canonical axis: {axis.name} ({len(axis.ensembl_ids)} genes)")

    summary_rows = []
    for dataset_id in DATASETS:
        path = PROCESSED / dataset_id / "pseudobulk.parquet"
        if not path.exists():
            print(f"[{dataset_id}] skip: {path} not found")
            continue
        pb = pd.read_parquet(path)
        if "kd_quality" in pb.columns:
            pb = pb.drop(columns=["kd_quality", "self_log2fc"])

        result = pseudobulk_kd_quality(pb, axis.ensembl_ids)
        merged = pb.merge(
            result.table,
            on=["dataset_id", "cell_line", "context", "target_gene"],
            how="left",
            validate="one_to_one",
        )
        assert len(merged) == len(pb), f"[{dataset_id}] row count changed on merge: {len(pb)} -> {len(merged)}"

        SCHEMAS["pseudobulk"].validate(merged)
        merged.to_parquet(path, index=False)

        n_eval = result.n_pass + result.n_fail
        pass_rate = result.n_pass / n_eval if n_eval else float("nan")
        print(
            f"[{dataset_id}] n_targets={result.n_targets_total} "
            f"pass={result.n_pass} fail={result.n_fail} "
            f"gene_not_on_axis={result.n_gene_not_on_axis} "
            f"ntc_unavailable={result.n_ntc_unavailable} "
            f"pass_rate={pass_rate:.1%}"
        )
        summary_rows.append(
            {
                "dataset_id": dataset_id,
                "n_targets_total": result.n_targets_total,
                "n_pass": result.n_pass,
                "n_fail": result.n_fail,
                "n_gene_not_on_axis": result.n_gene_not_on_axis,
                "n_ntc_unavailable": result.n_ntc_unavailable,
                "pass_rate": pass_rate,
            }
        )

    summary = pd.DataFrame(summary_rows)
    out_path = REPO_ROOT / "reports" / "kd_quality_summary.csv"
    summary.to_csv(out_path, index=False)
    print(f"\nwrote {out_path}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
