"""Target-set selection for DE table generation (Phase 4, 2026-08-24 PLAN.md
revision item 4): narrows a dataset's full target list down to a bounded
subset, stratified by effect size, so DE-table generation stays tractable
for genome-wide screens like orion (~36,000 targets) instead of generating
de_tables for every group.

Stratifying by `self_log2fc` (computed in `qc.checks.pseudobulk_kd_quality`)
rather than just taking the strongest knockdowns keeps the selected set
representative of the full effect-size range (strong/weak/failed KD) —
picking only the "best" targets would bias any downstream model trained on
these DE tables toward easy cases.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def stratified_target_selection(
    pseudobulk: pd.DataFrame,
    *,
    n_targets: int,
    n_bins: int = 10,
    seed: int = 0,
) -> pd.DataFrame:
    """Select up to `n_targets` (dataset_id, cell_line, context, target_gene)
    rows from `pseudobulk`, stratified into `n_bins` quantile bins of
    `self_log2fc` and sampled roughly proportionally from each bin.

    Rows with `kd_quality` in ("control", "gene_not_on_axis", "ntc_unavailable")
    have no usable `self_log2fc` and are excluded from stratification (R2:
    reported via the returned frame's absence, not silently zero-filled).
    """
    evaluable = pseudobulk[pseudobulk["kd_quality"].isin(["pass", "fail"])].copy()
    if len(evaluable) <= n_targets:
        return evaluable

    evaluable["_bin"] = pd.qcut(evaluable["self_log2fc"], q=n_bins, duplicates="drop")
    rng = np.random.default_rng(seed)
    per_bin = max(1, n_targets // evaluable["_bin"].nunique())

    selected_parts = []
    for _, group in evaluable.groupby("_bin", observed=True):
        take = min(len(group), per_bin)
        idx = rng.choice(group.index.to_numpy(), size=take, replace=False)
        selected_parts.append(group.loc[idx])

    selected = pd.concat(selected_parts)
    # top up to n_targets if bins were uneven and we're short
    if len(selected) < n_targets:
        remaining = evaluable.drop(index=selected.index)
        top_up = min(n_targets - len(selected), len(remaining))
        if top_up > 0:
            idx = rng.choice(remaining.index.to_numpy(), size=top_up, replace=False)
            selected = pd.concat([selected, remaining.loc[idx]])

    return selected.drop(columns="_bin").reset_index(drop=True)
