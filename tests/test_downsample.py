"""Tests for the 2D (n_cells x depth) downsampling grid (Phase 4, 2026-08-24
PLAN.md revision). No real data needed — synthetic counts matrices only.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest

from vcc2026.reduce.downsample import (
    DEFAULT_DEPTH_GRID,
    DEFAULT_N_CELLS_GRID,
    binomial_thin_matrix,
    downsample_slice,
    reachability,
    reachable_grid_points,
    subsample_cells,
)


def _synthetic_adata(n_cells=500, n_genes=50, lam=5000.0, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.poisson(lam=lam / n_genes, size=(n_cells, n_genes)).astype(np.float64)
    return ad.AnnData(X=X)


def test_reachability_matches_actual_data():
    adata = _synthetic_adata(n_cells=123, lam=8000.0)
    r = reachability(adata)
    assert r.max_n_cells == 123
    umi = adata.X.sum(axis=1)
    assert r.max_depth == pytest.approx(np.median(umi), rel=1e-6)


def test_subsample_cells_never_upsamples():
    adata = _synthetic_adata(n_cells=50)
    with pytest.raises(ValueError):
        subsample_cells(adata, n_cells=51, seed=0)


def test_subsample_cells_deterministic_given_seed():
    adata = _synthetic_adata(n_cells=200)
    a = subsample_cells(adata, n_cells=30, seed=42)
    b = subsample_cells(adata, n_cells=30, seed=42)
    np.testing.assert_array_equal(a.X, b.X)
    c = subsample_cells(adata, n_cells=30, seed=43)
    assert not np.array_equal(a.X, c.X)


def test_binomial_thin_never_increases_counts():
    rng = np.random.default_rng(0)
    counts = rng.poisson(lam=200.0, size=(40, 30)).astype(np.int64)
    thinned = binomial_thin_matrix(counts, target_depth=500.0, seed=0)
    assert (thinned <= counts).all()


def test_binomial_thin_reaches_target_depth_on_average():
    rng = np.random.default_rng(0)
    # every cell well above target depth, so thinning is unconstrained
    counts = rng.poisson(lam=1000.0, size=(300, 100)).astype(np.int64)
    thinned = binomial_thin_matrix(counts, target_depth=20000.0, seed=0)
    achieved = thinned.sum(axis=1)
    assert achieved.mean() == pytest.approx(20000.0, rel=0.05)


def test_binomial_thin_cannot_thin_a_cell_below_its_own_ceiling_upward():
    # a cell already under target_depth must be left untouched, not "boosted"
    counts = np.array([[10, 10, 10]], dtype=np.int64)  # cell UMI = 30
    thinned = binomial_thin_matrix(counts, target_depth=1_000_000.0, seed=0)
    np.testing.assert_array_equal(thinned, counts)


def test_downsample_slice_records_requested_vs_achieved():
    adata = _synthetic_adata(n_cells=500, lam=30000.0)
    result = downsample_slice(adata, n_cells=100, depth=8000.0, seed=0)
    assert result.achieved_n_cells == 100
    assert result.requested_n_cells == 100
    assert result.requested_depth == 8000.0
    assert result.achieved_median_depth == pytest.approx(8000.0, rel=0.1)


def test_downsample_slice_is_deterministic():
    adata = _synthetic_adata(n_cells=500, lam=30000.0)
    a = downsample_slice(adata, n_cells=100, depth=8000.0, seed=7)
    b = downsample_slice(adata, n_cells=100, depth=8000.0, seed=7)
    np.testing.assert_array_equal(a.adata.X, b.adata.X)


def test_reachable_grid_points_never_exceeds_max():
    points = reachable_grid_points(max_n_cells=250, max_depth=9000)
    assert all(n <= 250 for n, _ in points)
    assert all(d <= 9000 for _, d in points)
    assert points  # some points should be reachable given these maxima
    assert (400, 20000) not in points


def test_reachable_grid_points_full_reach():
    points = reachable_grid_points(max_n_cells=10_000, max_depth=100_000)
    assert len(points) == len(DEFAULT_N_CELLS_GRID) * len(DEFAULT_DEPTH_GRID)
