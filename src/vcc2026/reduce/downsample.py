"""2D (n_cells x depth) downsampling grid for DE table generation (Phase 4).

2026-08-24 PLAN.md revision: replaces the earlier "400 cells fixed + depth
grid" design. Cell count and sequencing depth are now both explicit grid
axes, and a group is downsampled to a given grid point ONLY if it can
actually reach it (CLAUDE.md: "カウントは間引けても増やせない" — counts
can be thinned down, never invented upward). `reachability()` records the
true maximum for a group so a downstream model can be told which regions
of the (n_cells, depth) plane are within-sample vs extrapolated.

Both operations are seeded (R4): cell subsampling picks a fixed subset via
`numpy.random.default_rng(seed).choice`, and depth thinning draws from
`numpy.random.default_rng(seed).binomial` — same seed always reproduces
the same downsampled cells and counts.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
from scipy import sparse


@dataclass
class Reachability:
    max_n_cells: int
    max_depth: float  # median UMI/cell actually available in this group, pre-thinning


def reachability(adata: ad.AnnData) -> Reachability:
    """The true ceiling of a group's (n_cells, depth) plane — never exceed this
    without it being an explicit, recorded extrapolation."""
    umi_per_cell = np.asarray(adata.X.sum(axis=1)).ravel()
    return Reachability(max_n_cells=adata.n_obs, max_depth=float(np.median(umi_per_cell)))


def subsample_cells(adata: ad.AnnData, n_cells: int, seed: int) -> ad.AnnData:
    """Random cell subsample WITHOUT replacement. Never upsamples (raises instead)."""
    if n_cells > adata.n_obs:
        raise ValueError(
            f"requested n_cells={n_cells} exceeds available {adata.n_obs} — "
            "no upward interpolation (CLAUDE.md 深度の扱い)"
        )
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(adata.n_obs, size=n_cells, replace=False))
    return adata[idx].copy()


def binomial_thin_matrix(counts: np.ndarray, target_depth: float, seed: int) -> np.ndarray:
    """Per-cell binomial thinning toward `target_depth` UMI/cell.

    Each cell is thinned using ITS OWN current UMI as the binomial `n` — a
    cell already at or below `target_depth` is left untouched (p=1, i.e. a
    no-op binomial draw), since thinning can only remove counts, never add
    them. `counts` must be dense (grid points are capped at a few hundred
    cells at most, so densifying first is cheap and avoids per-row sparse
    overhead).
    """
    rng = np.random.default_rng(seed)
    counts = np.asarray(counts, dtype=np.int64)
    cell_umi = counts.sum(axis=1, keepdims=True).astype(np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.where(cell_umi > 0, np.minimum(1.0, target_depth / cell_umi), 1.0)
    return rng.binomial(counts, p)


@dataclass
class DownsampledSlice:
    adata: ad.AnnData
    requested_n_cells: int
    requested_depth: float
    achieved_n_cells: int
    achieved_median_depth: float
    seed: int


def downsample_slice(adata: ad.AnnData, *, n_cells: int, depth: float, seed: int) -> DownsampledSlice:
    """Subsample to `n_cells` cells, then thin each to `depth` UMI/cell.

    Caller must have already checked `n_cells <= reachability(adata).max_n_cells`
    and `depth <= reachability(adata).max_depth` — this function raises rather
    than silently clamping, so an out-of-range request is a loud bug, not a
    quietly-wrong DE table.
    """
    sub = subsample_cells(adata, n_cells, seed)
    X = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X)
    thinned = binomial_thin_matrix(X, depth, seed)
    sub = sub.copy()
    sub.X = thinned.astype(np.float64)
    achieved_umi = thinned.sum(axis=1)
    return DownsampledSlice(
        adata=sub,
        requested_n_cells=n_cells,
        requested_depth=depth,
        achieved_n_cells=sub.n_obs,
        achieved_median_depth=float(np.median(achieved_umi)),
        seed=seed,
    )


DEFAULT_N_CELLS_GRID = (50, 100, 200, 400)
DEFAULT_DEPTH_GRID = (2000, 4000, 8000, 11000, 16000, 20000)
DEFAULT_SEEDS = (0, 1, 2, 3, 4)


def reachable_grid_points(
    max_n_cells: int,
    max_depth: float,
    n_cells_grid: tuple[int, ...] = DEFAULT_N_CELLS_GRID,
    depth_grid: tuple[int, ...] = DEFAULT_DEPTH_GRID,
) -> list[tuple[int, int]]:
    """(n_cells, depth) grid points a group can actually reach — no point
    exceeding the group's own measured maximum in either axis."""
    return [(n, d) for n in n_cells_grid if n <= max_n_cells for d in depth_grid if d <= max_depth]
