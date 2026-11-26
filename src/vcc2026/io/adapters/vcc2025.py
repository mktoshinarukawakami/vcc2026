"""vcc2025 adapter (H1 hESC).

Structure confirmed in docs/dataset_notes/vcc2025.md: single cell_line (H1,
hardcoded — no obs column), single context ("none", hardcoded — no obs
column). obs: target_gene (symbol, NTC='non-targeting'), guide_id
(pipe-delimited dual-guide pair), batch. var: gene_id (Ensembl, already
versionless).

`DEFAULT_H5AD` is still the cell-eval2 toy sample (600 cells / 1000 genes /
6 targets, used by the fast small-scale tests). `REAL_H5AD` is the actual
registered VCC2025 training set (221,273 cells / 18,080 genes / 150
targets), fetched 2026-08-23 from the (unauthenticated, publicly readable)
GCS bucket `arc-institute-virtual-cell-atlas` — no registration/login was
actually required despite the earlier assumption in
`configs/datasets.yaml` (docs/dataset_notes/vcc2025.md). Same obs/var
schema as the toy sample; `run_adapter(h5ad_path=REAL_H5AD)` needs no code
changes. R3 checks on the real file use
`build_cell_level_adata_subsample` (a capped/seeded sample, R4) rather than
`build_cell_level_adata` (full materialization) — 221k cells x 18k genes is
too large to materialize densely (a first attempt hit ~17GB+ and climbing
before being killed; R5).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape
from vcc2026.io.h5ad_utils import resolve_column
from vcc2026.reduce.pseudobulk import GroupAccumulator, NoiseModelAccumulator

DATASET_ID = "vcc2025"
CELL_LINE = "H1"
CONTEXT = "none"
CONTROL_LABEL = "non-targeting"
CHUNK_SIZE = 200

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_H5AD = REPO_ROOT / "data" / "raw" / "vcc2025" / "H1-VCC-2025-training.h5ad"
REAL_H5AD = REPO_ROOT / "data" / "raw" / "vcc2025_real" / "train" / "adata_Training.h5ad"


@dataclass
class AdapterOutput:
    pseudobulk: pd.DataFrame
    guide_level: pd.DataFrame
    noise_model: pd.DataFrame
    n_cells_total: int
    n_cells_dropped_construct_shape: int
    gene_mapping_n_unmatched: int
    target_symbols_unresolved: list[str]  # target_gene symbols with no Ensembl match anywhere (R2: never silent)


def _iter_row_chunks(x: h5py.Dataset | h5py.Group, chunk_size: int):
    """Yield (start, dense_chunk) over `.X`, sparse (CSR) or dense — never the full matrix."""
    if isinstance(x, h5py.Group):
        indptr = np.asarray(x["indptr"][...])
        n_cells = len(indptr) - 1
        n_genes = x.attrs["shape"][1]
        data_ds, indices_ds = x["data"], x["indices"]
        for start in range(0, n_cells, chunk_size):
            end = min(start + chunk_size, n_cells)
            chunk = np.zeros((end - start, n_genes), dtype=np.float64)
            for i, row in enumerate(range(start, end)):
                s, e = indptr[row], indptr[row + 1]
                chunk[i, indices_ds[s:e]] = data_ds[s:e]
            yield start, chunk
    else:
        n_cells = x.shape[0]
        for start in range(0, n_cells, chunk_size):
            end = min(start + chunk_size, n_cells)
            yield start, np.asarray(x[start:end, :], dtype=np.float64)


def _resolve_target_symbols(obs_target: list[str], var_symbol_to_ensembl: dict[str, str]) -> tuple[list[str], list[str]]:
    """symbol -> Ensembl for the `target_gene` label itself.

    Tries the dataset's OWN var table first (authoritative for this data),
    then falls back to the broad cross-dataset reference — a target's own
    gene need not be in a truncated/toy var panel to still have a known
    Ensembl ID (CLAUDE.md target_gene contract: Ensembl ID, not symbol).
    'non-targeting' passes through unchanged. Unresolved symbols are kept
    as the raw symbol (never silently dropped) and reported separately.
    """
    broad_ref = load_symbol_to_ensembl_reference()
    resolved: list[str] = []
    unresolved: list[str] = []
    for sym in obs_target:
        if sym == CONTROL_LABEL:
            resolved.append(sym)
            continue
        eid = var_symbol_to_ensembl.get(sym) or broad_ref.get(sym)
        if eid is None:
            unresolved.append(sym)
            resolved.append(sym)  # keep the symbol rather than drop the cell
        else:
            resolved.append(eid)
    return resolved, sorted(set(unresolved))


def build_cell_level_adata(h5ad_path: Path = DEFAULT_H5AD, axis: CanonicalAxis | None = None) -> ad.AnnData:
    """Cell-level AnnData on the canonical (detected-only) gene axis, for R3 sanity checks.

    This dataset is 600 cells x 1000 genes (~5MB) — small enough to materialize
    directly rather than build a capped/streamed subsample. Larger adapters
    (orion/replogle/nadig) use a reservoir-sampled chunked builder instead
    (their `.X` is tens of GB, R5).
    """
    axis = axis or resolve_active_axis()
    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        var_symbol = resolve_column(h5["var"], "_index").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        obs_target_symbol = resolve_column(h5["obs"], "target_gene").tolist()
        obs_target, _ = _resolve_target_symbols(obs_target_symbol, var_symbol_to_ensembl)

        cmap = build_column_map(axis, var_gene_id)
        x = h5["X"]
        indptr = np.asarray(x["indptr"][...])
        n_cells = len(indptr) - 1
        n_source_genes = x.attrs["shape"][1]
        dense = np.zeros((n_cells, n_source_genes), dtype=np.float64)
        data_ds, indices_ds = x["data"], x["indices"]
        for row in range(n_cells):
            s, e = indptr[row], indptr[row + 1]
            dense[row, indices_ds[s:e]] = data_ds[s:e]

    mapped = np.zeros((n_cells, len(axis.ensembl_ids)), dtype=np.float64)
    valid_src = cmap.col_to_axis >= 0
    mapped[:, cmap.col_to_axis[valid_src]] = dense[:, valid_src]

    detected_idx = np.flatnonzero(cmap.detected_mask)  # drop always-zero (undetected) columns
    mapped_detected = mapped[:, detected_idx]
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]

    obs = pd.DataFrame({"target_gene": obs_target})
    return ad.AnnData(X=mapped_detected.astype(np.float32), obs=obs, var=pd.DataFrame(index=genes_detected))


def build_cell_level_adata_subsample(
    h5ad_path: Path = REAL_H5AD,
    axis: CanonicalAxis | None = None,
    max_cells_per_target: int = 30,
    max_ntc_cells: int = 2000,
    seed: int = 0,
) -> ad.AnnData:
    """Capped, seeded (R4) subsample for R3 checks on the REAL (221k-cell)
    training set — `build_cell_level_adata` materializes everything densely
    and is only safe for the small toy sample."""
    axis = axis or resolve_active_axis()
    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        var_symbol = resolve_column(h5["var"], "_index").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        obs_target_symbol = resolve_column(h5["obs"], "target_gene").tolist()
        obs_target, _ = _resolve_target_symbols(obs_target_symbol, var_symbol_to_ensembl)

        cmap = build_column_map(axis, var_gene_id)
        axis_len = len(axis.ensembl_ids)
        detected_idx = np.flatnonzero(cmap.detected_mask)
        valid_src = cmap.col_to_axis >= 0

        rng = np.random.default_rng(seed)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            by_target[t].append(i)
        keep_rows: set[int] = set()
        for target, idx_list in by_target.items():
            cap = max_ntc_cells if target == CONTROL_LABEL else max_cells_per_target
            idx_arr = np.asarray(idx_list)
            if len(idx_arr) > cap:
                idx_arr = rng.choice(idx_arr, size=cap, replace=False)
            keep_rows.update(int(i) for i in idx_arr)

        x = h5["X"]
        indptr = np.asarray(x["indptr"][...])
        data_ds, indices_ds = x["data"], x["indices"]

        rows: list[np.ndarray] = []
        targets: list[str] = []
        for row in sorted(keep_rows):
            s, e = indptr[row], indptr[row + 1]
            gene_idx = indices_ds[s:e]
            values = data_ds[s:e]
            keep_mask = valid_src[gene_idx]
            axis_idx = cmap.col_to_axis[gene_idx[keep_mask]]
            vec = np.zeros(axis_len, dtype=np.float64)
            np.add.at(vec, axis_idx, values[keep_mask])
            rows.append(vec[detected_idx])
            targets.append(obs_target[row])

    X = np.vstack(rows).astype(np.float32)
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    obs = pd.DataFrame({"target_gene": targets})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes_detected))


def run_adapter(h5ad_path: Path = DEFAULT_H5AD, axis: CanonicalAxis | None = None) -> AdapterOutput:
    axis = axis or resolve_active_axis()

    with h5py.File(h5ad_path, "r") as h5:
        var_symbol = resolve_column(h5["var"], "_index").tolist()
        try:
            var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        except KeyError:
            # 2026-09-15: adata_Validation.h5ad / adata_Test.h5ad (unlike
            # adata_Training.h5ad) have NO var/gene_id column -- only gene
            # symbols. Verified the 18,080-gene panel and its ORDER are
            # byte-identical across all three VCC2025 partitions, so falling
            # back to the broad cross-dataset symbol->Ensembl reference
            # (same one _resolve_target_symbols already uses for targets) is
            # safe, not a guess. Any unresolved symbol maps to "" here and is
            # then dropped by build_column_map like any other unmatched gene
            # -- logged via gene_mapping_n_unmatched below, never silent.
            broad_ref = load_symbol_to_ensembl_reference()
            var_gene_id = [broad_ref.get(s, "") for s in var_symbol]
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))

        obs_target_symbol = resolve_column(h5["obs"], "target_gene").tolist()
        obs_guide = resolve_column(h5["obs"], "guide_id").tolist()
        n_cells_total = len(obs_target_symbol)

        obs_target, target_unresolved = _resolve_target_symbols(obs_target_symbol, var_symbol_to_ensembl)

        # R2: log, never silently drop. With 0 unexpected shapes and 0 mismatches
        # (verified in Phase 2), this is a no-op filter for this dataset today.
        check_construct_shape(obs_guide, obs_target_symbol)
        keep_mask = np.array([len(g.split("|")) == 2 for g in obs_guide])
        n_dropped = int((~keep_mask).sum())

        cmap = build_column_map(axis, var_gene_id)  # first-wins tie-break; 0 many-to-one observed
        axis_len = len(axis.ensembl_ids)
        axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

        pb_acc = GroupAccumulator(n_genes=axis_len)
        guide_acc = GroupAccumulator(n_genes=axis_len)
        noise_acc = NoiseModelAccumulator(n_genes=axis_len)
        guide_target: dict[str, str] = {}

        x = h5["X"]
        for start, chunk in _iter_row_chunks(x, CHUNK_SIZE):
            mapped = np.zeros((chunk.shape[0], axis_len), dtype=np.float64)
            valid_src = cmap.col_to_axis >= 0
            mapped[:, cmap.col_to_axis[valid_src]] = chunk[:, valid_src]

            cell_umi = mapped.sum(axis=1)
            cpm = np.divide(mapped, cell_umi[:, None], out=np.zeros_like(mapped), where=cell_umi[:, None] > 0) * 1e6

            for i in range(chunk.shape[0]):
                row = start + i
                if not keep_mask[row]:
                    continue
                target = obs_target[row]
                guide = obs_guide[row]
                guide_target.setdefault(guide, target)

                pb_acc.add((DATASET_ID, CELL_LINE, CONTEXT, target), mapped[i], cell_umi[i])
                guide_acc.add((DATASET_ID, CELL_LINE, CONTEXT, guide), mapped[i], cell_umi[i])
                if target == CONTROL_LABEL:
                    noise_acc.add((DATASET_ID, CELL_LINE, CONTEXT), cpm[i], mapped[i])

    pseudobulk_rows = pb_acc.rows(("dataset_id", "cell_line", "context", "target_gene"))
    for row in pseudobulk_rows:
        row["detected_mask"] = cmap.detected_mask.tolist()
    pseudobulk = pd.DataFrame(pseudobulk_rows)[
        ["dataset_id", "cell_line", "context", "target_gene", "n_cells", "total_umi", "median_umi_per_cell", "counts", "detected_mask"]
    ]

    ntc_cpm_by_group: dict[tuple, np.ndarray] = {key: mean_vec for key, mean_vec in noise_acc.mean.items()}

    guide_rows = guide_acc.rows(("dataset_id", "cell_line", "context", "guide_id"))
    for row in guide_rows:
        target = guide_target[row["guide_id"]]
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

    noise_rows = noise_acc.rows(("dataset_id", "cell_line", "context"), axis.ensembl_ids, cmap.detected_mask)
    noise_model = pd.DataFrame(noise_rows)

    return AdapterOutput(
        pseudobulk=pseudobulk,
        guide_level=guide_level,
        noise_model=noise_model,
        n_cells_total=n_cells_total,
        n_cells_dropped_construct_shape=n_dropped,
        gene_mapping_n_unmatched=len(cmap.unmatched_source_ids),
        target_symbols_unresolved=target_unresolved,
    )
