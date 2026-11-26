"""Streaming (chunk-safe — R5) accumulators for pseudobulk / guide_level / noise_model.

Every adapter feeds cells through these accumulators one chunk at a time —
`.X` is never fully materialized (R5). Each accumulator only holds
O(n_groups x n_genes) state, not O(n_cells x n_genes).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np


@dataclass
class GroupAccumulator:
    """Sums a canonical-axis gene vector per group key (e.g. one row of pseudobulk/guide_level).

    Also accumulates the per-gene sum of squares, so `(n_cells, sums,
    sum_sq)` together are sufficient statistics to reconstruct each gene's
    mean and variance later — without which the reduction to `guide_level`
    would be irreversible w.r.t. within-group dispersion (2026-08-23 review:
    do this before the costly full-orion ingestion, not after).
    """

    n_genes: int
    sums: dict[tuple, np.ndarray] = field(default_factory=dict)
    sum_sq: dict[tuple, np.ndarray] = field(default_factory=dict)
    n_cells: dict[tuple, int] = field(default_factory=dict)
    total_umi: dict[tuple, float] = field(default_factory=dict)
    umi_per_cell: dict[tuple, list[float]] = field(default_factory=lambda: defaultdict(list))

    def add(self, key: tuple, gene_vector: np.ndarray, cell_umi: float | None = None) -> None:
        if key not in self.sums:
            self.sums[key] = np.zeros(self.n_genes, dtype=np.float64)
            self.sum_sq[key] = np.zeros(self.n_genes, dtype=np.float64)
            self.n_cells[key] = 0
            self.total_umi[key] = 0.0
        self.sums[key] += gene_vector
        self.sum_sq[key] += gene_vector**2
        self.n_cells[key] += 1
        umi = cell_umi if cell_umi is not None else float(gene_vector.sum())
        self.total_umi[key] += umi
        self.umi_per_cell[key].append(umi)

    def rows(self, key_names: tuple[str, ...]) -> list[dict]:
        out = []
        for key, vec in self.sums.items():
            row = dict(zip(key_names, key))
            row["n_cells"] = self.n_cells[key]
            row["total_umi"] = int(self.total_umi[key])
            row["median_umi_per_cell"] = float(np.median(self.umi_per_cell[key]))
            row["counts"] = vec.astype(np.int64).tolist()
            row["sum_sq_counts"] = self.sum_sq[key].tolist()
            out.append(row)
        return out


@dataclass
class NoiseModelAccumulator:
    """Welford's online mean/variance of NTC CPM, per (dataset, cell_line, context, gene).

    Only NTC cells should be fed in — callers filter before calling `.add()`.
    """

    n_genes: int
    count: dict[tuple, int] = field(default_factory=dict)
    mean: dict[tuple, np.ndarray] = field(default_factory=dict)
    m2: dict[tuple, np.ndarray] = field(default_factory=dict)
    n_nonzero: dict[tuple, np.ndarray] = field(default_factory=dict)

    def add(self, key: tuple, cpm_vector: np.ndarray, raw_count_vector: np.ndarray) -> None:
        if key not in self.count:
            self.count[key] = 0
            self.mean[key] = np.zeros(self.n_genes, dtype=np.float64)
            self.m2[key] = np.zeros(self.n_genes, dtype=np.float64)
            self.n_nonzero[key] = np.zeros(self.n_genes, dtype=np.int64)
        self.count[key] += 1
        n = self.count[key]
        delta = cpm_vector - self.mean[key]
        self.mean[key] += delta / n
        delta2 = cpm_vector - self.mean[key]
        self.m2[key] += delta * delta2
        self.n_nonzero[key] += raw_count_vector > 0

    def rows(self, key_names: tuple[str, ...], genes: list[str], detected_mask: np.ndarray) -> list[dict]:
        """`detected_mask` (len == n_genes): genes absent from the source platform are
        skipped entirely (R2) rather than reported as a spurious mean_cpm=0 / var_cpm=0."""
        out = []
        for key in self.count:
            n = self.count[key]
            var = self.m2[key] / (n - 1) if n > 1 else np.full(self.n_genes, np.nan)
            mean_cpm = self.mean[key]
            with np.errstate(divide="ignore", invalid="ignore"):
                nb_dispersion = np.where(mean_cpm > 0, (var - mean_cpm) / (mean_cpm**2), np.nan)
            detection_rate = self.n_nonzero[key] / n
            for i, gene in enumerate(genes):
                if not detected_mask[i]:
                    continue
                row = dict(zip(key_names, key))
                row["gene"] = gene
                row["mean_cpm"] = float(mean_cpm[i])
                row["var_cpm"] = float(var[i]) if not np.isnan(var[i]) else 0.0
                row["detection_rate"] = float(detection_rate[i])
                row["nb_dispersion"] = float(nb_dispersion[i]) if not np.isnan(nb_dispersion[i]) else None
                out.append(row)
        return out
