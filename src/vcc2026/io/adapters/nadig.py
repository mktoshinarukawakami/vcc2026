"""nadig adapter (Jurkat / HepG2 essential CRISPRi, Nadig et al. 2025 / GSE264667).

Structure confirmed in docs/dataset_notes/nadig.md: same column layout as
replogle (same library design), with two differences:
- `.obs['gene']` (target symbol) is NOT Ensembl here — unlike replogle's
  `condition` — so it needs the same symbol->Ensembl resolution vcc2025/orion
  use (dataset's own var first, broad cross-dataset reference as fallback).
- one h5ad PER cell line (no single combined file); `run_adapter` takes both
  paths and unions their output, cell_line hardcoded per file (no obs column).

Files are downloaded from GEO (`scripts/download.py`) rather than streamed
remotely: both cell lines' files (~9.4GB + ~5.6GB) would otherwise need at
least two full remote passes each (run_adapter + the QC subsample), and
individual HTTP-range chunk fetches over that connection ran ~3s/2000-row
chunk in testing — local disk is faster and more predictable for a ~15GB
one-time fetch (R6's 200GB cap is nowhere close).

kd_efficiency uses the same same-gem_group-NTC-CPM formula as the replogle
adapter (`_GuideBatchTracker`) — replogle's report is the reference for why
this differs from vcc2025/orion's simpler batch-pooled version.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from vcc2026.harmonize.cell_lines import load_registry
from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape
from vcc2026.io.h5ad_utils import resolve_column
from vcc2026.reduce.pseudobulk import GroupAccumulator, NoiseModelAccumulator

DATASET_ID = "nadig"
CONTEXT = "none"
CONTROL_LABEL = "non-targeting"
CHUNK_SIZE = 4000

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_H5AD_PATHS: dict[str, Path] = {
    "Jurkat": REPO_ROOT / "data" / "raw" / "nadig" / "jurkat_raw_singlecell_01.h5ad",
    "HepG2": REPO_ROOT / "data" / "raw" / "nadig" / "hepg2_raw_singlecell_01.h5ad",
}


@dataclass
class AdapterOutput:
    pseudobulk: pd.DataFrame
    guide_level: pd.DataFrame
    noise_model: pd.DataFrame
    n_cells_total: int
    n_cells_dropped_construct_shape: int
    n_target_mismatch: int
    target_mismatch_examples: list[tuple[str, str]]
    target_symbols_unresolved: list[str]
    n_guides_kd_efficiency_unavailable: int


def _iter_dense_row_chunks(x: h5py.Dataset, chunk_size: int):
    n_cells = x.shape[0]
    for start in range(0, n_cells, chunk_size):
        end = min(start + chunk_size, n_cells)
        yield start, np.asarray(x[start:end, :], dtype=np.float64)


class _GuideBatchTracker:
    """Per-(guide_id, gem_group) target-gene counts + UMI — see replogle adapter."""

    def __init__(self) -> None:
        self.data: dict[tuple[str, int], list[float]] = defaultdict(lambda: [0.0, 0.0, 0])

    def add(self, guide_id: str, gem_group: int, target_count: float, umi: float) -> None:
        entry = self.data[(guide_id, gem_group)]
        entry[0] += target_count
        entry[1] += umi
        entry[2] += 1


def _process_one_file(
    h5ad_path: Path,
    cell_line: str,
    axis: CanonicalAxis,
    symbol_ref: dict[str, str],
    pb_acc: GroupAccumulator,
    guide_acc: GroupAccumulator,
    noise_acc: NoiseModelAccumulator,
    guide_target: dict[str, str],
    guide_batch_tracker: _GuideBatchTracker,
    ntc_batch_acc: dict[str, GroupAccumulator],
) -> tuple[int, int, int, list[tuple[str, str]], set[str]]:
    axis_len = len(axis.ensembl_ids)

    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        var_symbol = resolve_column(h5["var"], "gene_name").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        cmap = build_column_map(axis, var_gene_id)

        obs_target_symbol = resolve_column(h5["obs"], "gene").tolist()
        obs_guide = resolve_column(h5["obs"], "sgID_AB").tolist()
        obs_gem_group = np.asarray(h5["obs"]["gem_group"][...]).tolist()
        obs_umi = np.asarray(h5["obs"]["UMI_count"][...], dtype=np.float64)
        n_cells = len(obs_target_symbol)

        target_unresolved: set[str] = set()
        obs_target: list[str] = []
        for sym in obs_target_symbol:
            if sym == CONTROL_LABEL:
                obs_target.append(sym)
                continue
            eid = var_symbol_to_ensembl.get(sym) or symbol_ref.get(sym)
            if eid is None:
                target_unresolved.add(sym)
                obs_target.append(sym)
            else:
                obs_target.append(eid)

        shape_report = check_construct_shape(obs_guide, obs_target_symbol)
        keep_mask = np.array([len(g.split("|")) == 2 for g in obs_guide])
        n_dropped_shape = int((~keep_mask).sum())

        if cell_line not in ntc_batch_acc:
            ntc_batch_acc[cell_line] = GroupAccumulator(n_genes=axis_len)
        cl_ntc_acc = ntc_batch_acc[cell_line]

        x = h5["X"]
        for start, chunk in _iter_dense_row_chunks(x, CHUNK_SIZE):
            mapped = np.zeros((chunk.shape[0], axis_len), dtype=np.float64)
            valid_src = cmap.col_to_axis >= 0
            mapped[:, cmap.col_to_axis[valid_src]] = chunk[:, valid_src]

            for i in range(chunk.shape[0]):
                row = start + i
                if not keep_mask[row]:
                    continue
                target = obs_target[row]
                guide = obs_guide[row]
                gem_group = obs_gem_group[row]
                cell_umi = obs_umi[row]
                vec = mapped[i]

                pb_acc.add((DATASET_ID, cell_line, CONTEXT, target), vec, cell_umi)
                guide_acc.add((DATASET_ID, cell_line, CONTEXT, guide), vec, cell_umi)
                guide_target.setdefault(f"{cell_line}::{guide}", target)

                if target == CONTROL_LABEL:
                    cl_ntc_acc.add((gem_group,), vec, cell_umi)
                    cpm = vec / cell_umi * 1e6 if cell_umi > 0 else np.zeros_like(vec)
                    noise_acc.add((DATASET_ID, cell_line, CONTEXT), cpm, vec)
                else:
                    axis_idx = axis.ensembl_ids.index(target) if target in axis.ensembl_ids else None
                    if axis_idx is not None:
                        guide_batch_tracker.add(f"{cell_line}::{guide}", gem_group, vec[axis_idx], cell_umi)

    return n_cells, n_dropped_shape, shape_report.n_target_mismatch, shape_report.target_mismatch_examples, target_unresolved


def build_cell_level_adata_subsample(
    cell_line: str,
    h5ad_paths: dict[str, Path] = DEFAULT_H5AD_PATHS,
    axis: CanonicalAxis | None = None,
    max_cells_per_target: int = 30,
    max_ntc_cells: int = 2000,
    seed: int = 0,
) -> ad.AnnData:
    """A capped, seeded random subsample (R4) for R3 sanity checks — see replogle's
    identical-in-spirit helper for why full materialization isn't done here."""
    axis = axis or resolve_active_axis()
    symbol_ref = load_symbol_to_ensembl_reference()
    path = h5ad_paths[cell_line]

    with h5py.File(path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        var_symbol = resolve_column(h5["var"], "gene_name").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        cmap = build_column_map(axis, var_gene_id)
        obs_target_symbol = resolve_column(h5["obs"], "gene").tolist()

        obs_target = []
        for sym in obs_target_symbol:
            if sym == CONTROL_LABEL:
                obs_target.append(sym)
            else:
                obs_target.append(var_symbol_to_ensembl.get(sym) or symbol_ref.get(sym) or sym)

        rng = np.random.default_rng(seed)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            by_target[t].append(i)

        selected: list[np.ndarray] = []
        for target, idx_list in by_target.items():
            cap = max_ntc_cells if target == CONTROL_LABEL else max_cells_per_target
            idx_arr = np.asarray(idx_list)
            if len(idx_arr) > cap:
                idx_arr = rng.choice(idx_arr, size=cap, replace=False)
            selected.append(idx_arr)
        selected_idx = np.sort(np.concatenate(selected))

        detected_idx = np.flatnonzero(cmap.detected_mask)
        x = h5["X"]
        dense = np.asarray(x[selected_idx, :], dtype=np.float64)

    mapped = np.zeros((len(selected_idx), len(axis.ensembl_ids)), dtype=np.float64)
    valid_src = cmap.col_to_axis >= 0
    mapped[:, cmap.col_to_axis[valid_src]] = dense[:, valid_src]

    obs = pd.DataFrame({"target_gene": [obs_target[i] for i in selected_idx]})
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    return ad.AnnData(X=mapped[:, detected_idx].astype(np.float32), obs=obs, var=pd.DataFrame(index=genes_detected))


def run_adapter(
    h5ad_paths: dict[str, Path] = DEFAULT_H5AD_PATHS,
    axis: CanonicalAxis | None = None,
) -> AdapterOutput:
    axis = axis or resolve_active_axis()
    axis_len = len(axis.ensembl_ids)
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    symbol_ref = load_symbol_to_ensembl_reference()
    cell_line_registry = load_registry()

    pb_acc = GroupAccumulator(n_genes=axis_len)
    guide_acc = GroupAccumulator(n_genes=axis_len)
    noise_acc = NoiseModelAccumulator(n_genes=axis_len)
    guide_target: dict[str, str] = {}
    guide_batch_tracker = _GuideBatchTracker()
    ntc_batch_acc: dict[str, GroupAccumulator] = {}

    n_cells_total = 0
    n_dropped_shape = 0
    n_target_mismatch = 0
    target_mismatch_examples: list[tuple[str, str]] = []
    target_unresolved: set[str] = set()

    detected_masks: list[np.ndarray] = []

    for raw_cell_line, path in h5ad_paths.items():
        cell_line = cell_line_registry.normalize(raw_cell_line)
        assert cell_line is not None, f"unrecognized cell line {raw_cell_line!r} in configs/cell_lines.yaml"

        with h5py.File(path, "r") as h5:
            var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        file_cmap = build_column_map(axis, var_gene_id)
        detected_masks.append(file_cmap.detected_mask)

        n_cells, n_dropped, n_mismatch, mismatch_examples, unresolved = _process_one_file(
            path, cell_line, axis, symbol_ref, pb_acc, guide_acc, noise_acc,
            guide_target, guide_batch_tracker, ntc_batch_acc,
        )
        n_cells_total += n_cells
        n_dropped_shape += n_dropped
        n_target_mismatch += n_mismatch
        if len(target_mismatch_examples) < 10:
            target_mismatch_examples.extend(mismatch_examples[: 10 - len(target_mismatch_examples)])
        target_unresolved |= unresolved

    combined_detected_mask = np.logical_or.reduce(detected_masks)  # union across cell lines' var panels

    pseudobulk_rows = pb_acc.rows(("dataset_id", "cell_line", "context", "target_gene"))
    for row in pseudobulk_rows:
        row["detected_mask"] = combined_detected_mask.tolist()
    pseudobulk = pd.DataFrame(pseudobulk_rows)[
        ["dataset_id", "cell_line", "context", "target_gene", "n_cells", "total_umi", "median_umi_per_cell", "counts", "detected_mask"]
    ]

    ntc_batch_cpm: dict[tuple[str, int], np.ndarray] = {}
    for cell_line, acc in ntc_batch_acc.items():
        for (gg,), sum_vec in acc.sums.items():
            total_umi = acc.total_umi[(gg,)]
            ntc_batch_cpm[(cell_line, gg)] = sum_vec / total_umi * 1e6 if total_umi > 0 else np.zeros(axis_len)

    by_guide: dict[str, list[tuple[str, int, float, float]]] = defaultdict(list)
    for (guide_key, gg), (target_count, umi, _n) in guide_batch_tracker.data.items():
        cell_line = guide_key.split("::", 1)[0]
        by_guide[guide_key].append((cell_line, gg, target_count, umi))

    guide_rows = guide_acc.rows(("dataset_id", "cell_line", "context", "guide_id"))
    n_kd_unavailable = 0
    for row in guide_rows:
        guide_key = f"{row['cell_line']}::{row['guide_id']}"
        target = guide_target[guide_key]
        row["target_gene"] = target
        axis_idx = axis_pos.get(target)
        if target == CONTROL_LABEL or axis_idx is None:
            row["kd_efficiency"] = None
            continue
        numerator = 0.0
        denominator = 0.0
        for cell_line, gg, target_count, umi in by_guide.get(guide_key, []):
            ntc_cpm = ntc_batch_cpm.get((cell_line, gg))
            if ntc_cpm is None:
                continue
            numerator += target_count
            denominator += ntc_cpm[axis_idx] * umi / 1e6
        if denominator <= 0:
            row["kd_efficiency"] = None
            n_kd_unavailable += 1
        else:
            row["kd_efficiency"] = float(1.0 - numerator / denominator)
    guide_level = pd.DataFrame(guide_rows)[
        ["dataset_id", "cell_line", "context", "guide_id", "target_gene", "n_cells", "counts", "sum_sq_counts", "kd_efficiency"]
    ]

    noise_rows = noise_acc.rows(("dataset_id", "cell_line", "context"), axis.ensembl_ids, combined_detected_mask)
    noise_model = pd.DataFrame(noise_rows)

    return AdapterOutput(
        pseudobulk=pseudobulk,
        guide_level=guide_level,
        noise_model=noise_model,
        n_cells_total=n_cells_total,
        n_cells_dropped_construct_shape=n_dropped_shape,
        n_target_mismatch=n_target_mismatch,
        target_mismatch_examples=target_mismatch_examples,
        target_symbols_unresolved=sorted(target_unresolved),
        n_guides_kd_efficiency_unavailable=n_kd_unavailable,
    )
