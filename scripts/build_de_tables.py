"""Phase 4: generate de_tables/{dataset_id}_{cell_line}_{context}_n{n_cells}_d{depth}_s{seed}.parquet
across the (n_cells x depth) grid (2026-08-24 PLAN.md revision).

Filename change from CLAUDE.md's original `..._d{depth}_s{seed}.parquet`:
n_cells is now a grid axis (not fixed at 400), so it has to be part of the
key. Documented here and in reports/depth_curve.md rather than silently
diverging from the written contract.

Memory-bounded (R5, 32GB peak): a single (n_cells, depth) grid point at
n_cells=400 across a few thousand targets would densify hundreds of
thousands of cells at once (e.g. 1500 targets x 400 cells = 600,000 rows x
18,102 genes ~= 87GB). Targets are processed in batches of `batch_size`
within each grid point instead of all at once.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from vcc2026.de.recompute import compute_de_vcc2026
from vcc2026.reduce.downsample import DEFAULT_DEPTH_GRID, DEFAULT_N_CELLS_GRID, DEFAULT_SEEDS, downsample_slice, reachability

REPO_ROOT = Path(__file__).resolve().parents[1]
DE_TABLES_DIR = REPO_ROOT / "data" / "processed" / "de_tables"


@dataclass
class GroupReachability:
    target_gene: str
    max_n_cells: int
    max_depth: float


def compute_group_reachability(adata: ad.AnnData, target_col: str, targets: list[str]) -> dict[str, GroupReachability]:
    out = {}
    for target in targets:
        sub = adata[adata.obs[target_col] == target]
        r = reachability(sub)
        out[target] = GroupReachability(target_gene=target, max_n_cells=r.max_n_cells, max_depth=r.max_depth)
    return out


def de_table_for_grid_point(
    adata: ad.AnnData,
    *,
    target_col: str,
    control: str,
    reachable_targets: list[str],
    reach: dict[str, GroupReachability],
    n_cells: int,
    depth: int,
    seed: int,
    batch_size: int = 150,
) -> pd.DataFrame:
    """One (n_cells, depth, seed) grid point, batched over targets to bound memory."""
    eligible = [t for t in reachable_targets if reach[t].max_n_cells >= n_cells and reach[t].max_depth >= depth]
    if not eligible:
        return pd.DataFrame(columns=["target_gene", "gene", "log2fc", "pvalue", "padj", "is_significant", "n_real"])

    ntc_adata = adata[adata.obs[target_col] == control]
    ntc_reach = reachability(ntc_adata)
    ntc_n_cells = min(n_cells, ntc_reach.max_n_cells)
    if ntc_reach.max_depth < depth:
        raise ValueError(f"NTC cannot reach depth={depth} (max={ntc_reach.max_depth}) — cannot form a control group")

    parts = []
    for start in range(0, len(eligible), batch_size):
        batch_targets = eligible[start : start + batch_size]
        ntc_sub = downsample_slice(ntc_adata, n_cells=ntc_n_cells, depth=depth, seed=seed)
        target_pieces = {"control": ntc_sub.adata}
        for target in batch_targets:
            t_adata = adata[adata.obs[target_col] == target]
            sub = downsample_slice(t_adata, n_cells=n_cells, depth=depth, seed=seed)
            target_pieces[target] = sub.adata
        combined = ad.concat(target_pieces, label="_group", index_unique="-")
        de = compute_de_vcc2026(combined, groupby="_group", control="control").to_pandas()
        de = de.rename(
            columns={"target": "target_gene", "feature": "gene", "log2_fold_change": "log2fc", "p_value": "pvalue", "p_adj": "padj"}
        )
        de = de[de["target_gene"] != "control"]
        de["is_significant"] = de["padj"] < 0.05
        # n_real (CLAUDE.md): how many genes actually passed the DE recipe's
        # control-mean-CPM>5 filter and were tested for this target — this is
        # what's expected to scale with depth (deeper sequencing pushes more
        # genes over the 5 CPM floor), NOT a per-cell-count value.
        de["n_real"] = de.groupby("target_gene")["gene"].transform("count")
        parts.append(de[["target_gene", "gene", "log2fc", "pvalue", "padj", "is_significant", "n_real"]])

    return pd.concat(parts, ignore_index=True)


def build_de_tables(
    adata: ad.AnnData,
    *,
    dataset_id: str,
    cell_line: str,
    context: str,
    target_col: str,
    control: str,
    targets: list[str],
    n_cells_grid: tuple[int, ...] = DEFAULT_N_CELLS_GRID,
    depth_grid: tuple[int, ...] = DEFAULT_DEPTH_GRID,
    seeds: tuple[int, ...] = DEFAULT_SEEDS,
    out_dir: Path = DE_TABLES_DIR,
) -> pd.DataFrame:
    """Writes one parquet per reachable (n_cells, depth, seed) grid point.

    Returns a summary DataFrame (one row per grid point) for the
    depth_curve report: n_cells, depth, seed, n_targets_included, n_real median.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    reach = compute_group_reachability(adata, target_col, targets)

    summary_rows = []
    for n_cells in n_cells_grid:
        for depth in depth_grid:
            eligible = [t for t in targets if reach[t].max_n_cells >= n_cells and reach[t].max_depth >= depth]
            if not eligible:
                continue
            for seed in seeds:
                de = de_table_for_grid_point(
                    adata,
                    target_col=target_col,
                    control=control,
                    reachable_targets=targets,
                    reach=reach,
                    n_cells=n_cells,
                    depth=depth,
                    seed=seed,
                )
                fname = f"{dataset_id}_{cell_line}_{context}_n{n_cells}_d{depth}_s{seed}.parquet"
                de.to_parquet(out_dir / fname, index=False)
                summary_rows.append(
                    {
                        "n_cells": n_cells,
                        "depth": depth,
                        "seed": seed,
                        "n_targets_included": len(eligible),
                        "median_n_real": float(de["n_real"].median()) if len(de) else 0,
                        "median_n_significant_per_target": float(de.groupby("target_gene")["is_significant"].sum().median())
                        if len(de)
                        else 0,
                    }
                )
                print(f"[{dataset_id}/{cell_line}/{context}] n={n_cells} d={depth} s={seed}: {len(eligible)} targets -> {fname}")

    max_reach_rows = [
        {"target_gene": t, "max_n_cells": r.max_n_cells, "max_depth": r.max_depth} for t, r in reach.items()
    ]
    reach_path = out_dir / f"{dataset_id}_{cell_line}_{context}_reachability.parquet"
    pd.DataFrame(max_reach_rows).to_parquet(reach_path, index=False)

    return pd.DataFrame(summary_rows)
