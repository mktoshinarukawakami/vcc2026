"""Pandera schemas for the four normalized output tables (CLAUDE.md contract).

Primary keys are enforced via `unique=True` on the composite of key columns
where pandera supports it, and via explicit `Check.uniqueness` style checks
where a fully compound uniqueness check is needed.
"""

from __future__ import annotations

import pandera.pandas as pa
from pandera.pandas import Check, Column, DataFrameSchema, Index, MultiIndex

DATASET_IDS = ["orion", "jiang", "replogle", "nadig", "vcc2025"]

pseudobulk_schema = DataFrameSchema(
    columns={
        "dataset_id": Column(str, Check.isin(DATASET_IDS)),
        "cell_line": Column(str, Check.str_length(min_value=1)),
        "context": Column(str, Check.str_length(min_value=1)),
        "target_gene": Column(str, Check.str_length(min_value=1)),
        "n_cells": Column(int, Check.gt(0)),
        "total_umi": Column(int, Check.ge(0)),
        "median_umi_per_cell": Column(float, Check.ge(0)),
        "counts": Column(object),  # list[int], per-cell aggregated gene axis
        "detected_mask": Column(object),  # list[bool], same length as `counts`
        # Per-target KD quality label computed from this table's own counts
        # (qc.checks.pseudobulk_kd_quality) — added 2026-08-24 so per-target
        # KD status survives even after per-cell data is discarded (orion
        # post-full-ingest has no other route to a per-target KD signal).
        # Not part of the original CLAUDE.md pseudobulk contract; documented
        # here and in reports/ per the same precedent as guide_level's
        # sum_sq_counts addition.
        "self_log2fc": Column(float, nullable=True),
        "kd_quality": Column(str, Check.isin(["pass", "fail", "control", "gene_not_on_axis", "ntc_unavailable"])),
    },
    unique=["dataset_id", "cell_line", "context", "target_gene"],
    strict=True,
    coerce=True,
)

guide_level_schema = DataFrameSchema(
    columns={
        "dataset_id": Column(str, Check.isin(DATASET_IDS)),
        "cell_line": Column(str, Check.str_length(min_value=1)),
        "context": Column(str, Check.str_length(min_value=1)),
        "guide_id": Column(str, Check.str_length(min_value=1)),
        "target_gene": Column(str, Check.str_length(min_value=1)),
        "n_cells": Column(int, Check.gt(0)),
        "counts": Column(object),
        # sum of squared per-cell counts, per gene (same axis/order as `counts`).
        # Together with `counts` and `n_cells` this is a sufficient statistic:
        # mean = counts/n_cells, var = (sum_sq_counts - counts**2/n_cells)/(n_cells-1).
        # Added 2026-08-23 — the raw per-cell data behind guide_level is
        # discarded after this reduction, so within-group dispersion must be
        # captured here or it's gone for good.
        "sum_sq_counts": Column(object),
        # kd_efficiency = 1 - (target CPM in guide cells) / (batch NTC CPM);
        # NOT clipped to [-inf, 1] per CLAUDE.md — raw value, filtering is downstream.
        "kd_efficiency": Column(float, nullable=True),
    },
    unique=["dataset_id", "cell_line", "context", "guide_id"],
    strict=True,
    coerce=True,
)

de_table_schema = DataFrameSchema(
    columns={
        "target_gene": Column(str, Check.str_length(min_value=1)),
        "gene": Column(str, Check.str_length(min_value=1)),
        "log2fc": Column(float, nullable=True),
        "pvalue": Column(float, Check.in_range(0.0, 1.0), nullable=True),
        "padj": Column(float, Check.in_range(0.0, 1.0), nullable=True),
        "is_significant": Column(bool),
        "n_real": Column(int, Check.ge(0)),
    },
    unique=["target_gene", "gene"],
    strict=True,
    coerce=True,
)

noise_model_schema = DataFrameSchema(
    columns={
        "dataset_id": Column(str, Check.isin(DATASET_IDS)),
        "cell_line": Column(str, Check.str_length(min_value=1)),
        "context": Column(str, Check.str_length(min_value=1)),
        "gene": Column(str, Check.str_length(min_value=1)),
        "mean_cpm": Column(float, Check.ge(0)),
        "var_cpm": Column(float, Check.ge(0)),
        "detection_rate": Column(float, Check.in_range(0.0, 1.0)),
        "nb_dispersion": Column(float, nullable=True),
    },
    unique=["dataset_id", "cell_line", "context", "gene"],
    strict=True,
    coerce=True,
)


SCHEMAS = {
    "pseudobulk": pseudobulk_schema,
    "guide_level": guide_level_schema,
    "de_table": de_table_schema,
    "noise_model": noise_model_schema,
}
