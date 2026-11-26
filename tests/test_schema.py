"""Phase 0 acceptance tests (PLAN.md).

1. Synthetic data assembled into all four normalized tables passes pandera
   validation (`vcc2026.schema`).
2. DE recomputed via `vcc2026.de.recompute.compute_de_vcc2026` (cell-eval2's
   `vcc2026` preset) recovers the truth injected by
   `tests/fixtures/make_synthetic.py`: seeded knockdowns come out significant
   with the expected sign, and true-null targets sit at ~5% FDR.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pandera.errors

sys.path.insert(0, str(Path(__file__).parent))
from fixtures.make_synthetic import (  # noqa: E402
    CELL_LINE,
    CONTEXT,
    CONTROL_LABEL,
    DATASET_ID,
    make_synthetic,
)

from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402
from vcc2026.qc.checks import pseudobulk_kd_quality  # noqa: E402
from vcc2026.schema import SCHEMAS  # noqa: E402

SEED = 0


def _validate(name: str, df: pd.DataFrame) -> None:
    try:
        SCHEMAS[name].validate(df, lazy=True)
    except pandera.errors.SchemaErrors as exc:  # pragma: no cover - diagnostic path
        raise AssertionError(f"{name} failed schema validation:\n{exc.failure_cases}") from exc


def _build_pseudobulk(adata, genes: list[str]) -> pd.DataFrame:
    rows = []
    obs = adata.obs
    for target, idx in obs.groupby("target_gene", observed=True).groups.items():
        cells = adata[idx].X
        umi_per_cell = np.asarray(cells.sum(axis=1)).ravel()
        rows.append(
            {
                "dataset_id": DATASET_ID,
                "cell_line": CELL_LINE,
                "context": CONTEXT,
                "target_gene": target,
                "n_cells": len(idx),
                "total_umi": int(umi_per_cell.sum()),
                "median_umi_per_cell": float(np.median(umi_per_cell)),
                "counts": np.asarray(cells.sum(axis=0)).ravel().astype(int).tolist(),
                "detected_mask": [True] * len(genes),
            }
        )
    return pd.DataFrame(rows)


def _build_guide_level(adata, genes: list[str]) -> pd.DataFrame:
    gene_index = {g: i for i, g in enumerate(genes)}
    obs = adata.obs
    ntc_mask = obs["target_gene"] == CONTROL_LABEL
    ntc_cpm = _mean_cpm(adata[ntc_mask.to_numpy()].X)

    rows = []
    for guide, idx in obs.groupby("guide_id", observed=True).groups.items():
        cells = adata[idx].X
        target = obs.loc[idx, "target_gene"].iloc[0]
        cells_arr = np.asarray(cells)
        counts = cells_arr.sum(axis=0).astype(int)
        sum_sq_counts = (cells_arr.astype(np.float64) ** 2).sum(axis=0)
        if target == CONTROL_LABEL:
            kd_efficiency = None
        else:
            guide_cpm = _mean_cpm(cells)
            g_idx = gene_index[target]
            kd_efficiency = float(1.0 - guide_cpm[g_idx] / ntc_cpm[g_idx])
        rows.append(
            {
                "dataset_id": DATASET_ID,
                "cell_line": CELL_LINE,
                "context": CONTEXT,
                "guide_id": guide,
                "target_gene": target,
                "n_cells": len(idx),
                "counts": counts.tolist(),
                "sum_sq_counts": sum_sq_counts.tolist(),
                "kd_efficiency": kd_efficiency,
            }
        )
    return pd.DataFrame(rows)


def _mean_cpm(X) -> np.ndarray:
    X = np.asarray(X)
    lib = X.sum(axis=1, keepdims=True)
    cpm = X / lib * 1e6
    return cpm.mean(axis=0)


def _build_de_table(adata) -> pd.DataFrame:
    de = compute_de_vcc2026(adata, groupby="target_gene", control=CONTROL_LABEL)
    df = de.to_pandas().rename(
        columns={
            "target": "target_gene",
            "feature": "gene",
            "log2_fold_change": "log2fc",
            "p_value": "pvalue",
            "p_adj": "padj",
        }
    )
    df["is_significant"] = df["padj"] < 0.05
    df["n_real"] = df.groupby("target_gene")["gene"].transform("size")
    return df[["target_gene", "gene", "log2fc", "pvalue", "padj", "is_significant", "n_real"]]


def _build_noise_model(adata, genes: list[str]) -> pd.DataFrame:
    obs = adata.obs
    ntc_idx = obs.index[obs["target_gene"] == CONTROL_LABEL]
    X = np.asarray(adata[ntc_idx].X)
    lib = X.sum(axis=1, keepdims=True)
    cpm = X / lib * 1e6

    mean_cpm = cpm.mean(axis=0)
    var_cpm = cpm.var(axis=0, ddof=1)
    detection_rate = (X > 0).mean(axis=0)
    # method-of-moments NB dispersion from CPM: Var = mean + alpha * mean^2
    with np.errstate(divide="ignore", invalid="ignore"):
        nb_dispersion = np.where(mean_cpm > 0, (var_cpm - mean_cpm) / (mean_cpm**2), np.nan)

    return pd.DataFrame(
        {
            "dataset_id": DATASET_ID,
            "cell_line": CELL_LINE,
            "context": CONTEXT,
            "gene": genes,
            "mean_cpm": mean_cpm,
            "var_cpm": var_cpm,
            "detection_rate": detection_rate,
            "nb_dispersion": nb_dispersion,
        }
    )


def test_synthetic_tables_pass_schema():
    fx = make_synthetic(seed=SEED)
    pseudobulk_df = _build_pseudobulk(fx.adata, fx.genes)
    guide_level_df = _build_guide_level(fx.adata, fx.genes)
    de_df = _build_de_table(fx.adata)
    noise_df = _build_noise_model(fx.adata, fx.genes)

    # self_log2fc/kd_quality (2026-08-24) are a post-hoc step over the reduced
    # pseudobulk table, not something the table-building helpers above compute.
    kd_result = pseudobulk_kd_quality(pseudobulk_df, fx.genes)
    pseudobulk_df = pseudobulk_df.merge(
        kd_result.table, on=["dataset_id", "cell_line", "context", "target_gene"], how="left", validate="one_to_one"
    )

    _validate("pseudobulk", pseudobulk_df)
    _validate("guide_level", guide_level_df)
    _validate("de_table", de_df)
    _validate("noise_model", noise_df)


def test_de_recovers_seeded_ground_truth():
    fx = make_synthetic(seed=SEED)
    de_df = _build_de_table(fx.adata)

    # Seeded knockdowns: the target's own gene must show a strong, significant
    # negative log2fc (CRISPRi direction) — this is the R3 KD-check logic.
    self_hits = de_df[
        de_df["target_gene"].isin(fx.true_knockdown_targets) & (de_df["gene"] == de_df["target_gene"])
    ]
    assert len(self_hits) == len(fx.true_knockdown_targets), "every seeded target must have a self-DE row"
    assert (self_hits["log2fc"] < -1.0).all(), self_hits[["target_gene", "log2fc", "padj"]]
    assert (self_hits["padj"] < 0.05).all(), self_hits[["target_gene", "log2fc", "padj"]]
    assert self_hits["log2fc"].median() < -1.5

    # True nulls: no gene (including the target's own) had any injected effect,
    # so the empirical significant fraction across all their tested genes should
    # sit near the nominal 5% FDR level.
    null_rows = de_df[de_df["target_gene"].isin(fx.null_targets)]
    assert len(null_rows) > 500, "need enough null (target, gene) pairs for a meaningful FDR check"
    empirical_fdr = null_rows["is_significant"].mean()
    assert empirical_fdr < 0.10, f"empirical FDR under the null too high: {empirical_fdr:.3f}"
