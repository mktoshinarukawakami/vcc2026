from __future__ import annotations

import numpy as np
import pandas as pd

from vcc2026.reduce.select_targets import stratified_target_selection


def _synthetic_pseudobulk(n=500, seed=0):
    rng = np.random.default_rng(seed)
    log2fc = rng.uniform(-6, 1, size=n)
    kd_quality = np.where(log2fc < -0.5, "pass", "fail")
    return pd.DataFrame(
        {
            "dataset_id": "orion",
            "cell_line": "HCT116",
            "context": "none",
            "target_gene": [f"ENSG{i:05d}" for i in range(n)],
            "self_log2fc": log2fc,
            "kd_quality": kd_quality,
        }
    )


def test_stratified_selection_respects_cap():
    pb = _synthetic_pseudobulk(n=500)
    selected = stratified_target_selection(pb, n_targets=100, seed=0)
    assert len(selected) <= 100
    assert len(selected) > 50  # should get reasonably close to the cap


def test_stratified_selection_covers_effect_size_range():
    pb = _synthetic_pseudobulk(n=1000)
    selected = stratified_target_selection(pb, n_targets=200, seed=0)
    # a naive "take the strongest KD" selection would have max(self_log2fc) near the dataset min;
    # stratification should keep both weak and strong effect sizes represented
    assert selected["self_log2fc"].max() > -1.0
    assert selected["self_log2fc"].min() < -3.0


def test_stratified_selection_deterministic():
    pb = _synthetic_pseudobulk(n=500)
    a = stratified_target_selection(pb, n_targets=100, seed=0)
    b = stratified_target_selection(pb, n_targets=100, seed=0)
    assert sorted(a["target_gene"]) == sorted(b["target_gene"])


def test_stratified_selection_passthrough_when_under_cap():
    pb = _synthetic_pseudobulk(n=50)
    selected = stratified_target_selection(pb, n_targets=200, seed=0)
    assert len(selected) == 50
