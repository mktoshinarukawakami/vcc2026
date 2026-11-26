"""Tests for reduce/pseudobulk.py's streaming accumulators.

2026-08-23 review: guide_level.parquet discards the raw per-cell data after
reduction, so (n_cells, counts, sum_sq_counts) must be a genuine sufficient
statistic for per-gene mean/variance — verified here against numpy's direct
computation on the same synthetic cells.
"""

from __future__ import annotations

import numpy as np

from vcc2026.reduce.pseudobulk import GroupAccumulator


def test_group_accumulator_sum_sq_reconstructs_variance():
    rng = np.random.default_rng(0)
    n_cells, n_genes = 37, 12
    cells = rng.poisson(lam=20.0, size=(n_cells, n_genes)).astype(np.float64)

    acc = GroupAccumulator(n_genes=n_genes)
    for row in cells:
        acc.add(("g1",), row)

    (row,) = acc.rows(("guide_id",))
    counts = np.asarray(row["counts"], dtype=np.float64)
    sum_sq = np.asarray(row["sum_sq_counts"], dtype=np.float64)
    n = row["n_cells"]

    assert n == n_cells
    np.testing.assert_allclose(counts, cells.sum(axis=0))

    reconstructed_var = (sum_sq - counts**2 / n) / (n - 1)
    np.testing.assert_allclose(reconstructed_var, cells.var(axis=0, ddof=1), rtol=1e-8)


def test_group_accumulator_separates_distinct_keys():
    acc = GroupAccumulator(n_genes=3)
    acc.add(("a",), np.array([1.0, 2.0, 3.0]), cell_umi=6.0)
    acc.add(("a",), np.array([4.0, 5.0, 6.0]), cell_umi=15.0)
    acc.add(("b",), np.array([10.0, 0.0, 0.0]), cell_umi=10.0)

    rows = {r["guide_id"]: r for r in acc.rows(("guide_id",))}
    assert rows["a"]["n_cells"] == 2
    assert rows["a"]["counts"] == [5, 7, 9]
    assert rows["a"]["total_umi"] == 21
    assert rows["a"]["median_umi_per_cell"] == 10.5
    assert rows["b"]["n_cells"] == 1
    assert rows["b"]["counts"] == [10, 0, 0]
