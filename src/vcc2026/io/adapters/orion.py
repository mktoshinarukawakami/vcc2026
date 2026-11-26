"""orion adapter (X-Atlas/Orion — HCT116 / HEK293T genome-wide CRISPRi).

Structure confirmed in docs/dataset_notes/orion.md: **Parquet, not h5ad** —
one row per cell, non-zero genes stored as a ragged
`gene_token_id`/`gene_expression` pair indexing into `gene_metadata.parquet`'s
38,606-token space. No context column (hardcoded "none"). `gene_target`'s
NTC label is `"Non-Targeting"` (capitalized — normalized here to
CLAUDE.md's `"non-targeting"`). `sample` gives the cell line
(`"HCT116_Batch1"` -> `HCT116`).

`run_adapter` (default: the 2 minimal-subset batches fetched in Phase 1,
~37k cells) is for quick validation. Full-corpus ingestion (332 batches,
~126GB, streamed one at a time — never fully on disk, R6) is
`scripts/orion_full_ingest.py`, which reuses this module's
`new_ingest_state` / `process_batch_file` / `finalize_output` building
blocks directly so the two paths can't drift apart.

Cardinality note: orion cells are NOT gene-panel-sparse — median 6,457/18,102
canonical genes detected per cell (~36% density), so `GroupAccumulator`'s
dense per-group vectors are the right choice despite the large number of
(target, guide) groups; a `{axis_idx: value}` dict per group was tried and
measured slower AND larger (Python dict overhead exceeds a dense float64
array once >~20% of entries are non-zero).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from vcc2026.harmonize.cell_lines import load_registry
from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape
from vcc2026.reduce.pseudobulk import GroupAccumulator, NoiseModelAccumulator

DATASET_ID = "orion"
CONTEXT = "none"
CONTROL_LABEL = "non-targeting"
BATCH_SIZE = 2000  # pyarrow record-batch row count (R5: never load a whole 300MB+ file at once)

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_GENE_METADATA = REPO_ROOT / "data" / "raw" / "orion" / "metadata" / "gene_metadata.parquet"
DEFAULT_BATCH_FILES = [
    REPO_ROOT / "data" / "raw" / "orion" / "data" / "HCT116_Batch1.parquet",
    REPO_ROOT / "data" / "raw" / "orion" / "data" / "HEK293T_Batch1.parquet",
]


@dataclass
class AdapterOutput:
    pseudobulk: pd.DataFrame
    guide_level: pd.DataFrame
    noise_model: pd.DataFrame
    n_cells_total: int
    n_cells_dropped_guide_filter: int  # pass_guide_filter != 1
    n_cells_dropped_construct_shape: int
    n_target_mismatch: int  # guide-pair prefix disagrees with the authors' gene_target
    target_mismatch_examples: list[tuple[str, str]]
    target_symbols_unresolved: list[str]
    cell_lines_unrecognized: list[str]
    batch_files_processed: list[str]


def _cell_line_from_sample(sample: str) -> str:
    """'HCT116_Batch1' -> 'HCT116'."""
    return sample.rsplit("_Batch", 1)[0]


def _load_token_axis() -> list[str]:
    meta = pq.read_table(DEFAULT_GENE_METADATA, columns=["gene_token_id", "ensembl_id"]).to_pandas()
    meta = meta.sort_values("gene_token_id")
    assert (meta["gene_token_id"].to_numpy() == np.arange(len(meta))).all(), "gene_metadata not token-ordered"
    return meta["ensembl_id"].tolist()


def build_cell_level_adata(
    batch_paths: list[Path] = DEFAULT_BATCH_FILES,
    axis: CanonicalAxis | None = None,
    cell_line: str | None = None,
) -> ad.AnnData:
    """Cell-level AnnData on the canonical (detected-only) gene axis, for R3 sanity checks.

    Materializes the given batch(es) fully — appropriate for the bounded
    minimal-subset validation run (~20-40k cells), NOT for orion's full ~8M
    cell corpus (which `run_adapter`'s chunked accumulators handle without
    ever materializing more than one record-batch at a time).
    `cell_line`, if given, restricts to that one cell line (kd_check/
    ntc_split_check compare within a single biological background).
    """
    axis = axis or resolve_active_axis()
    token_ensembl = _load_token_axis()
    cmap = build_column_map(axis, token_ensembl)
    axis_len = len(axis.ensembl_ids)
    detected_idx = np.flatnonzero(cmap.detected_mask)
    symbol_ref = load_symbol_to_ensembl_reference()
    cell_line_registry = load_registry()

    rows: list[np.ndarray] = []
    targets: list[str] = []

    for path in batch_paths:
        pf = pq.ParquetFile(path)
        for record_batch in pf.iter_batches(
            batch_size=BATCH_SIZE,
            columns=["gene_token_id", "gene_expression", "sample", "gene_target", "pass_guide_filter"],
        ):
            df = record_batch.to_pandas()
            keep_filter = df["pass_guide_filter"].to_numpy() == 1
            cell_lines_raw = [_cell_line_from_sample(s) for s in df["sample"].astype(str)]
            gene_target_norm = ["non-targeting" if g == "Non-Targeting" else g for g in df["gene_target"].astype(str)]
            token_ids_col = df["gene_token_id"].tolist()
            expr_col = df["gene_expression"].tolist()

            for i in range(len(df)):
                cl = cell_line_registry.normalize(cell_lines_raw[i])
                if not keep_filter[i] or cl is None or (cell_line is not None and cl != cell_line):
                    continue
                sym = gene_target_norm[i]
                target = sym if sym == CONTROL_LABEL else symbol_ref.get(sym)
                if target is None:
                    continue
                token_ids = np.asarray(token_ids_col[i], dtype=np.int64)
                expr = np.asarray(expr_col[i], dtype=np.float64)
                axis_idx_for_tokens = cmap.col_to_axis[token_ids]
                valid = axis_idx_for_tokens >= 0
                vec = np.zeros(axis_len, dtype=np.float64)
                np.add.at(vec, axis_idx_for_tokens[valid], expr[valid])
                rows.append(vec[detected_idx])
                targets.append(target)

    X = np.vstack(rows).astype(np.float32)
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    obs = pd.DataFrame({"target_gene": targets})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes_detected))


@dataclass
class _IngestState:
    """Mutable accumulation state shared across batch files — one instance
    lives for the whole run (small-scale `run_adapter` or the full-corpus
    ingest script), fed one batch file at a time by `process_batch_file`."""

    axis: CanonicalAxis
    cmap: object  # ColumnMap, from build_column_map(axis, token_ensembl)
    pb_acc: GroupAccumulator
    guide_acc: GroupAccumulator
    noise_acc: NoiseModelAccumulator
    guide_target: dict[tuple, str]
    n_cells_total: int = 0
    n_dropped_filter: int = 0
    n_dropped_shape: int = 0
    n_target_mismatch: int = 0
    target_mismatch_examples: list = None  # type: ignore[assignment]
    target_unresolved: set = None  # type: ignore[assignment]
    cell_lines_unrecognized: set = None  # type: ignore[assignment]

    def __post_init__(self):
        if self.target_mismatch_examples is None:
            self.target_mismatch_examples = []
        if self.target_unresolved is None:
            self.target_unresolved = set()
        if self.cell_lines_unrecognized is None:
            self.cell_lines_unrecognized = set()


def new_ingest_state(axis: CanonicalAxis | None = None) -> _IngestState:
    axis = axis or resolve_active_axis()
    token_ensembl = _load_token_axis()
    cmap = build_column_map(axis, token_ensembl)
    axis_len = len(axis.ensembl_ids)
    return _IngestState(
        axis=axis,
        cmap=cmap,
        pb_acc=GroupAccumulator(n_genes=axis_len),
        guide_acc=GroupAccumulator(n_genes=axis_len),
        noise_acc=NoiseModelAccumulator(n_genes=axis_len),
        guide_target={},
    )


def process_batch_file(
    path: Path,
    state: _IngestState,
    symbol_ref: dict[str, str],
    cell_line_registry,
) -> int:
    """Stream one orion batch parquet file into `state`'s accumulators. Returns n_cells in the file."""
    axis_len = len(state.axis.ensembl_ids)
    cmap = state.cmap
    n_cells_in_file = 0

    pf = pq.ParquetFile(path)
    for record_batch in pf.iter_batches(
        batch_size=BATCH_SIZE,
        columns=[
            "gene_token_id", "gene_expression", "sample", "guide_target",
            "gene_target", "total_counts", "pass_guide_filter",
        ],
    ):
        df = record_batch.to_pandas()
        n_cells_in_file += len(df)
        state.n_cells_total += len(df)

        keep_filter = df["pass_guide_filter"].to_numpy() == 1
        state.n_dropped_filter += int((~keep_filter).sum())

        gene_target_raw = df["gene_target"].astype(str).tolist()
        gene_target_norm = ["non-targeting" if g == "Non-Targeting" else g for g in gene_target_raw]
        guide_target_raw = df["guide_target"].astype(str).tolist()

        shape_report = check_construct_shape(guide_target_raw, gene_target_norm)
        keep_shape = np.array([len(g.split("|")) == 2 for g in guide_target_raw])
        state.n_dropped_shape += int((~keep_shape).sum())
        state.n_target_mismatch += shape_report.n_target_mismatch
        if len(state.target_mismatch_examples) < 10:
            state.target_mismatch_examples.extend(
                shape_report.target_mismatch_examples[: 10 - len(state.target_mismatch_examples)]
            )

        keep = keep_filter & keep_shape

        cell_lines_raw = [_cell_line_from_sample(s) for s in df["sample"].astype(str)]
        cell_lines_norm: list[str | None] = []
        for cl in cell_lines_raw:
            norm = cell_line_registry.normalize(cl)
            if norm is None:
                state.cell_lines_unrecognized.add(cl)
            cell_lines_norm.append(norm)

        target_ensembl: list[str] = []
        for sym in gene_target_norm:
            if sym == CONTROL_LABEL:
                target_ensembl.append(sym)
                continue
            eid = symbol_ref.get(sym)
            if eid is None:
                state.target_unresolved.add(sym)
                target_ensembl.append(sym)
            else:
                target_ensembl.append(eid)

        total_counts = df["total_counts"].to_numpy(dtype=np.float64)
        token_ids_col = df["gene_token_id"].tolist()
        expr_col = df["gene_expression"].tolist()

        for i in range(len(df)):
            if not keep[i] or cell_lines_norm[i] is None:
                continue
            token_ids = np.asarray(token_ids_col[i], dtype=np.int64)
            expr = np.asarray(expr_col[i], dtype=np.float64)
            axis_idx_for_tokens = cmap.col_to_axis[token_ids]
            valid = axis_idx_for_tokens >= 0
            vec = np.zeros(axis_len, dtype=np.float64)
            np.add.at(vec, axis_idx_for_tokens[valid], expr[valid])

            cell_line = cell_lines_norm[i]
            target = target_ensembl[i]
            guide = guide_target_raw[i]
            cell_umi = total_counts[i]

            state.pb_acc.add((DATASET_ID, cell_line, CONTEXT, target), vec, cell_umi)
            state.guide_acc.add((DATASET_ID, cell_line, CONTEXT, guide), vec, cell_umi)
            state.guide_target.setdefault((cell_line, guide), target)
            if target == CONTROL_LABEL:
                cpm = vec / cell_umi * 1e6 if cell_umi > 0 else np.zeros_like(vec)
                state.noise_acc.add((DATASET_ID, cell_line, CONTEXT), cpm, vec)

    return n_cells_in_file


def finalize_output(state: _IngestState, batch_files_processed: list[str]) -> AdapterOutput:
    """Turn accumulated state into the final three tables + summary counters."""
    axis = state.axis
    cmap = state.cmap
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    pseudobulk_rows = state.pb_acc.rows(("dataset_id", "cell_line", "context", "target_gene"))
    for row in pseudobulk_rows:
        row["detected_mask"] = cmap.detected_mask.tolist()
    pseudobulk = pd.DataFrame(pseudobulk_rows)[
        ["dataset_id", "cell_line", "context", "target_gene", "n_cells", "total_umi", "median_umi_per_cell", "counts", "detected_mask"]
    ]

    ntc_cpm_by_group = dict(state.noise_acc.mean)

    guide_rows = state.guide_acc.rows(("dataset_id", "cell_line", "context", "guide_id"))
    for row in guide_rows:
        key = (row["cell_line"], row["guide_id"])
        target = state.guide_target[key]
        row["target_gene"] = target
        axis_idx = axis_pos.get(target)
        group_key = (row["dataset_id"], row["cell_line"], row["context"])
        ntc_mean = ntc_cpm_by_group.get(group_key)
        if target == CONTROL_LABEL or ntc_mean is None or axis_idx is None or ntc_mean[axis_idx] == 0:
            row["kd_efficiency"] = None
        else:
            guide_umi = sum(row["counts"])
            guide_cpm_target = row["counts"][axis_idx] / guide_umi * 1e6 if guide_umi else 0.0
            row["kd_efficiency"] = float(1.0 - guide_cpm_target / ntc_mean[axis_idx])
    guide_level = pd.DataFrame(guide_rows)[
        ["dataset_id", "cell_line", "context", "guide_id", "target_gene", "n_cells", "counts", "sum_sq_counts", "kd_efficiency"]
    ]

    noise_rows = state.noise_acc.rows(("dataset_id", "cell_line", "context"), axis.ensembl_ids, cmap.detected_mask)
    noise_model = pd.DataFrame(noise_rows)

    return AdapterOutput(
        pseudobulk=pseudobulk,
        guide_level=guide_level,
        noise_model=noise_model,
        n_cells_total=state.n_cells_total,
        n_cells_dropped_guide_filter=state.n_dropped_filter,
        n_cells_dropped_construct_shape=state.n_dropped_shape,
        n_target_mismatch=state.n_target_mismatch,
        target_mismatch_examples=state.target_mismatch_examples,
        target_symbols_unresolved=sorted(state.target_unresolved),
        cell_lines_unrecognized=sorted(state.cell_lines_unrecognized),
        batch_files_processed=batch_files_processed,
    )


def run_adapter(
    batch_paths: list[Path] = DEFAULT_BATCH_FILES,
    axis: CanonicalAxis | None = None,
) -> AdapterOutput:
    state = new_ingest_state(axis)
    symbol_ref = load_symbol_to_ensembl_reference()
    cell_line_registry = load_registry()

    for path in batch_paths:
        process_batch_file(path, state, symbol_ref, cell_line_registry)

    return finalize_output(state, [str(p) for p in batch_paths])
