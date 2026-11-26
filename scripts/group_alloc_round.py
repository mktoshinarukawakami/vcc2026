"""Group-level controlled rounding (2026-08-28), per explicit user
instruction as the noise-reduction fix following the CPM-band SNR
verification (reports/snr_expression_band_check.md): independent per-cell
stochastic rounding lets the GROUP MEAN for a gene drift by O(sqrt(n_cells))
purely from rounding randomness, on top of an already-tiny injected signal
at kappa=0.01. This reduces group-level quantization noise to O(1) by fixing
the exact desired GROUP TOTAL per gene first, then allocating it across
cells via the largest-remainder method (each cell's floor + a randomized-tie
top-up for the leftover units, prioritized by fractional remainder) -- this
preserves each cell's relative heterogeneity (a cell with a larger
continuous value is more likely to get a leftover unit) while making the
COLUMN SUM exactly match the target, instead of merely correct in
expectation. Fully vectorized via two argsorts (no per-gene Python loop).
"""

from __future__ import annotations

import numpy as np


def group_alloc_round(M: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """M: (n_cells, n_genes) nonnegative continuous values. Returns an integer
    matrix with column sums exactly round(M.sum(axis=0)) (largest-remainder
    allocation, randomized tie-breaking)."""
    n_cells, n_genes = M.shape
    col_targets = np.round(M.sum(axis=0)).astype(np.int64)
    floor_M = np.floor(M)
    frac_M = M - floor_M
    base_totals = floor_M.sum(axis=0).astype(np.int64)
    remainders = np.clip(col_targets - base_totals, 0, n_cells)

    jitter = rng.random((n_cells, n_genes)) * 1e-9  # randomized tie-break only
    order = np.argsort(-(frac_M + jitter), axis=0)
    rank = np.argsort(order, axis=0)
    bump_mask = rank < remainders[None, :]
    return (floor_M + bump_mask).astype(np.int64)
