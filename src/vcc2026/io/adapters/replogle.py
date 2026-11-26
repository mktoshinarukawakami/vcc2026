"""replogle adapter (K562 essential CRISPRi, Replogle et al. 2022).

Structure confirmed in docs/dataset_notes/replogle.md: single cell_line (K562,
hardcoded), single context ("none", hardcoded). `.X` is DENSE (not CSR).
obs: `condition` (target, already Ensembl — no symbol resolution needed),
`condition_name` (symbol, used only for the guide-pair consistency check),
`sgID_AB` (dual-guide pair), `gem_group` (batch), `UMI_count` (true per-cell
library size). var: `gene_id` (Ensembl), `gene` (symbol).

Currently processes only the `k562_essential` subset fetched in Phase 1
(`k562_genomewide` / `rpe1_essential` are separate files per
configs/datasets.yaml, not yet downloaded).

kd_efficiency uses the CLAUDE.md formula literally — "同一batchのNTCのCPM"
(the matching `gem_group`'s NTC CPM), not a dataset-wide NTC pool. Because
one guide's cells can span multiple gem_groups, this needs each cell's own
batch-matched expected-count-under-NTC accumulated during the single
streaming pass, then combined with the (separately, same-pass) accumulated
NTC-per-batch reference once the whole file has been read — see
`_GuideBatchTracker` below. (vcc2025's and orion's adapters pooled NTC
across all batches instead — a known simplification, noted in their
reports; this adapter is the reference implementation of the literal spec.)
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
from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape
from vcc2026.io.h5ad_utils import resolve_column
from vcc2026.reduce.pseudobulk import GroupAccumulator, NoiseModelAccumulator

DATASET_ID = "replogle"
CELL_LINE = "K562"
CONTEXT = "none"
CONTROL_LABEL = "non-targeting"
CHUNK_SIZE = 4000

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_H5AD = REPO_ROOT / "data" / "raw" / "replogle" / "k562_essential_control_de.h5ad"
RPE1_H5AD = REPO_ROOT / "data" / "raw" / "replogle" / "rpe1_essential_raw_singlecell_01.h5ad"


@dataclass
class AdapterOutput:
    pseudobulk: pd.DataFrame
    guide_level: pd.DataFrame
    noise_model: pd.DataFrame
    n_cells_total: int
    n_cells_dropped_construct_shape: int
    n_cells_dropped_missing_target: int  # target_col literally "nan" in the source (unresolvable readthrough symbols)
    n_target_mismatch: int
    target_mismatch_examples: list[tuple[str, str]]
    gene_mapping_n_unmatched: int
    n_guides_kd_efficiency_unavailable: int  # no matching-gem_group NTC reference


def _iter_dense_row_chunks(x: h5py.Dataset, chunk_size: int):
    n_cells = x.shape[0]
    for start in range(0, n_cells, chunk_size):
        end = min(start + chunk_size, n_cells)
        yield start, np.asarray(x[start:end, :], dtype=np.float64)


class _GuideBatchTracker:
    """Per-(guide_id, gem_group) target-gene counts + UMI, for the batch-matched
    kd_efficiency formula. Only the target gene's own count is needed here —
    not the full gene vector — so this stays tiny regardless of dataset size."""

    def __init__(self) -> None:
        self.data: dict[tuple[str, int], list[float]] = defaultdict(lambda: [0.0, 0.0, 0])  # [target_count, umi, n_cells]

    def add(self, guide_id: str, gem_group: int, target_count: float, umi: float) -> None:
        entry = self.data[(guide_id, gem_group)]
        entry[0] += target_count
        entry[1] += umi
        entry[2] += 1


def build_cell_level_adata_subsample(
    h5ad_path: Path = DEFAULT_H5AD,
    axis: CanonicalAxis | None = None,
    max_cells_per_target: int = 30,
    max_ntc_cells: int = 2000,
    seed: int = 0,
    target_col: str = "condition",
) -> ad.AnnData:
    """A capped, seeded random subsample (R4) for R3 sanity checks.

    310,385 cells x up to 7,795 detected genes is ~9.7GB materialized —
    workable but excessive just to run a sanity check. Instead, pick up to
    `max_cells_per_target` cells per target (`max_ntc_cells` for the
    control) via a seeded shuffle, then fetch only those rows.
    """
    axis = axis or resolve_active_axis()
    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        cmap = build_column_map(axis, var_gene_id)
        obs_target = resolve_column(h5["obs"], target_col).tolist()

        rng = np.random.default_rng(seed)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            if t == "nan":  # R2: unresolvable-mapping sentinel in the source, see run_adapter
                continue
            by_target[t].append(i)

        selected: list[int] = []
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
    h5ad_path: Path = DEFAULT_H5AD,
    axis: CanonicalAxis | None = None,
    cell_line: str = CELL_LINE,
    target_col: str = "condition",
    target_symbol_col: str = "condition_name",
) -> AdapterOutput:
    """`target_col`/`target_symbol_col`: the k562 file (CZI-curated mirror) uses
    `condition`/`condition_name`; the raw figshare rpe1 file uses `gene_id`/`gene`
    instead (docs/dataset_notes/replogle.md) — same concept, different column
    names depending on which pipeline processed the source h5ad."""
    axis = axis or resolve_active_axis()
    cell_line_registry = load_registry()
    normalized_cell_line = cell_line_registry.normalize(cell_line)
    assert normalized_cell_line is not None, f"unrecognized cell line {cell_line!r} in configs/cell_lines.yaml"
    cell_line = normalized_cell_line

    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        cmap = build_column_map(axis, var_gene_id)
        axis_len = len(axis.ensembl_ids)
        axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

        obs_target = resolve_column(h5["obs"], target_col).tolist()
        obs_target_symbol = resolve_column(h5["obs"], target_symbol_col).tolist()
        obs_guide = resolve_column(h5["obs"], "sgID_AB").tolist()
        obs_gem_group = np.asarray(h5["obs"]["gem_group"][...]).tolist()
        obs_umi = np.asarray(h5["obs"]["UMI_count"][...], dtype=np.float64)
        n_cells_total = len(obs_target)

        shape_report = check_construct_shape(obs_guide, obs_target_symbol)
        shape_ok = np.array([len(g.split("|")) == 2 for g in obs_guide])
        n_dropped_shape = int((~shape_ok).sum())

        # R2: the raw source encodes some readthrough-symbol targets (e.g.
        # RBM14-RBM4, PRSS50, NEDD8-MDP1) with the literal string "nan" in
        # target_col — an unresolvable-mapping sentinel from the authors'
        # own pipeline, not a decoding artifact here. Drop explicitly and
        # count rather than let it become a bogus "nan" pseudobulk row.
        target_present = np.array([t != "nan" for t in obs_target])
        n_dropped_missing_target = int((~target_present).sum())

        keep_mask = shape_ok & target_present

        pb_acc = GroupAccumulator(n_genes=axis_len)
        guide_acc = GroupAccumulator(n_genes=axis_len)
        noise_acc = NoiseModelAccumulator(n_genes=axis_len)
        ntc_batch_acc = GroupAccumulator(n_genes=axis_len)  # keyed by gem_group, NTC cells only
        guide_batch_tracker = _GuideBatchTracker()
        guide_target: dict[str, str] = {}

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
                guide_target.setdefault(guide, target)

                if target == CONTROL_LABEL:
                    ntc_batch_acc.add((gem_group,), vec, cell_umi)
                    cpm = vec / cell_umi * 1e6 if cell_umi > 0 else np.zeros_like(vec)
                    noise_acc.add((DATASET_ID, cell_line, CONTEXT), cpm, vec)
                else:
                    axis_idx = axis_pos.get(target)
                    if axis_idx is not None:
                        guide_batch_tracker.add(guide, gem_group, vec[axis_idx], cell_umi)

    pseudobulk_rows = pb_acc.rows(("dataset_id", "cell_line", "context", "target_gene"))
    for row in pseudobulk_rows:
        row["detected_mask"] = cmap.detected_mask.tolist()
    pseudobulk = pd.DataFrame(pseudobulk_rows)[
        ["dataset_id", "cell_line", "context", "target_gene", "n_cells", "total_umi", "median_umi_per_cell", "counts", "detected_mask"]
    ]

    # NTC CPM per gem_group, for the batch-matched kd_efficiency denominator
    ntc_batch_cpm: dict[int, np.ndarray] = {}
    for (gg,), sum_vec in ntc_batch_acc.sums.items():
        total_umi = ntc_batch_acc.total_umi[(gg,)]
        ntc_batch_cpm[gg] = sum_vec / total_umi * 1e6 if total_umi > 0 else np.zeros(axis_len)

    by_guide: dict[str, list[tuple[int, float, float]]] = defaultdict(list)
    for (guide_id, gg), (target_count, umi, _n) in guide_batch_tracker.data.items():
        by_guide[guide_id].append((gg, target_count, umi))

    guide_rows = guide_acc.rows(("dataset_id", "cell_line", "context", "guide_id"))
    n_kd_unavailable = 0
    for row in guide_rows:
        target = guide_target[row["guide_id"]]
        row["target_gene"] = target
        axis_idx = axis_pos.get(target)
        if target == CONTROL_LABEL or axis_idx is None:
            row["kd_efficiency"] = None
            continue

        numerator = 0.0
        denominator = 0.0
        for gg, target_count, umi in by_guide.get(row["guide_id"], []):
            ntc_cpm = ntc_batch_cpm.get(gg)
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

    noise_rows = noise_acc.rows(("dataset_id", "cell_line", "context"), axis.ensembl_ids, cmap.detected_mask)
    noise_model = pd.DataFrame(noise_rows)

    return AdapterOutput(
        pseudobulk=pseudobulk,
        guide_level=guide_level,
        noise_model=noise_model,
        n_cells_total=n_cells_total,
        n_cells_dropped_construct_shape=n_dropped_shape,
        n_cells_dropped_missing_target=n_dropped_missing_target,
        n_target_mismatch=shape_report.n_target_mismatch,
        target_mismatch_examples=shape_report.target_mismatch_examples,
        gene_mapping_n_unmatched=len(cmap.unmatched_source_ids),
        n_guides_kd_efficiency_unavailable=n_kd_unavailable,
    )
