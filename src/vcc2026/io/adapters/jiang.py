"""jiang adapter (Jiang, Dalgarno et al. 2025 — Mixscale, 6 cell lines x pathway stimuli).

Structure confirmed by direct R inspection (2026-08-23, docs/dataset_notes/jiang.md
update pending) via `scripts/jiang_rds_to_mtx.R`, which converts one Seurat
`.rds` pathway object into a plain matrix.mtx + genes.tsv + barcodes.tsv +
meta_data.csv triplet using only the lightweight `SeuratObject` package (not
full Seurat) — R is never needed again after that conversion step.

Key findings that contradict `configs/datasets.yaml`'s original (guessed,
pre-inspection) assumptions:
- **No "none" (unstimulated) cells exist in these files.** Each pathway
  object (IFNB/IFNG/TNFA/TGFB1/INS) contains ONLY that pathway's stimulated
  cells for all 6 cell lines — confirmed via `table(sample, cell_type)` on
  the TGFB1 file (every cell's `sample` is `<cell_type>_TGFB1`, no
  unstimulated arm). `context` is therefore just the pathway name itself
  (e.g. `"TGFB1"`, not CLAUDE.md's assumed `"TGFB"` — kept as the data's own
  value rather than silently renamed).
- NTC label is `"NT"` (not `"non-targeting"` — normalized here).
- `guide` is a single string (e.g. `"RUNX2g2"`), not a `|`-delimited pair —
  `check_construct_shape(..., expected_n_guides=1)` still applies cleanly
  since it doesn't hardcode the pair count.
- `.obs['gene']` is a symbol, not Ensembl (same situation as vcc2025/orion/nadig).
- matrix.mtx is genes (rows) x cells (cols), and `Matrix::writeMM` on a
  `dgCMatrix` writes entries in column-major (per-cell) order — verified
  against the file directly — so it can be streamed one cell at a time via
  chunked `pandas.read_csv` without ever loading the ~600M-entry COO matrix
  into memory (R5). See `_iter_cell_columns`.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from vcc2026.harmonize.cell_lines import load_registry
from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape
from vcc2026.reduce.pseudobulk import GroupAccumulator, NoiseModelAccumulator

DATASET_ID = "jiang"
CONTROL_LABEL = "non-targeting"
CHUNK_ROWS = 5_000_000  # matrix.mtx data lines per pandas.read_csv chunk

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_MTX_DIR = REPO_ROOT / "data" / "interim" / "jiang_mtx" / "TGFB1"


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
    gene_symbols_unresolved: int  # var (genes.tsv) symbols with no Ensembl match
    cell_lines_unrecognized: list[str]
    contexts_seen: list[str]


def _iter_cell_columns(mtx_path: Path, chunk_rows: int = CHUNK_ROWS):
    """Yield (cell_col_1indexed, gene_row_1indexed_array, value_array) — one
    call per cell — by streaming matrix.mtx in column-sorted chunks.

    Relies on Matrix::writeMM's column-major ordering (verified for this
    file). Never materializes the full ~600M-entry matrix (R5)."""
    with mtx_path.open("r") as f:
        header = f.readline()
        assert header.startswith("%%MatrixMarket"), f"not a MatrixMarket file: {mtx_path}"
        dims_line = f.readline()
        n_genes, n_cells, _nnz = (int(x) for x in dims_line.split())

        pending: pd.DataFrame | None = None
        reader = pd.read_csv(
            f, sep=" ", header=None, names=["gene_row", "cell_col", "value"],
            dtype={"gene_row": np.int32, "cell_col": np.int32, "value": np.int32},
            chunksize=chunk_rows,
        )
        for chunk in reader:
            if pending is not None:
                chunk = pd.concat([pending, chunk], ignore_index=True)
            last_col = chunk["cell_col"].iloc[-1]
            is_last = chunk["cell_col"] == last_col
            complete, pending = chunk[~is_last], chunk[is_last]
            for cell_col, group in complete.groupby("cell_col", sort=False):
                yield int(cell_col), group["gene_row"].to_numpy() - 1, group["value"].to_numpy()
        if pending is not None and len(pending):
            for cell_col, group in pending.groupby("cell_col", sort=False):
                yield int(cell_col), group["gene_row"].to_numpy() - 1, group["value"].to_numpy()


def build_cell_level_adata_subsample(
    cell_line: str,
    mtx_dir: Path = DEFAULT_MTX_DIR,
    axis: CanonicalAxis | None = None,
    max_cells_per_target: int = 30,
    max_ntc_cells: int = 2000,
    seed: int = 0,
) -> ad.AnnData:
    """Capped, seeded (R4) subsample for R3 sanity checks — see replogle's
    identical-in-spirit helper. Restricted to one cell_line (single context
    "TGFB1" here since that's all this mtx_dir has)."""
    axis = axis or resolve_active_axis()
    axis_len = len(axis.ensembl_ids)

    gene_symbols = (mtx_dir / "genes.tsv").read_text().splitlines()
    symbol_ref = load_symbol_to_ensembl_reference()
    var_ensembl_ids = [symbol_ref.get(s, f"__unresolved__{s}") for s in gene_symbols]
    cmap = build_column_map(axis, var_ensembl_ids)
    detected_idx = np.flatnonzero(cmap.detected_mask)
    valid_src = cmap.col_to_axis >= 0

    md = pd.read_csv(mtx_dir / "meta_data.csv")
    cell_line_registry = load_registry()
    obs_target = ["non-targeting" if g == "NT" else g for g in md["gene"].astype(str)]
    obs_cell_line_norm = [cell_line_registry.normalize(c) for c in md["cell_type"].astype(str)]

    target_ensembl = [t if t == CONTROL_LABEL else (symbol_ref.get(t) or t) for t in obs_target]

    rng = np.random.default_rng(seed)
    by_target: dict[str, list[int]] = defaultdict(list)
    for i, (cl, t) in enumerate(zip(obs_cell_line_norm, target_ensembl)):
        if cl == cell_line:
            by_target[t].append(i)

    keep_rows: set[int] = set()
    for target, idx_list in by_target.items():
        cap = max_ntc_cells if target == CONTROL_LABEL else max_cells_per_target
        idx_arr = np.asarray(idx_list)
        if len(idx_arr) > cap:
            idx_arr = rng.choice(idx_arr, size=cap, replace=False)
        keep_rows.update(int(i) for i in idx_arr)

    rows: list[np.ndarray] = []
    targets: list[str] = []
    for cell_col, gene_rows, values in _iter_cell_columns(mtx_dir / "matrix.mtx"):
        row = cell_col - 1
        if row not in keep_rows:
            continue
        keep_mask = valid_src[gene_rows]
        axis_idx = cmap.col_to_axis[gene_rows[keep_mask]]
        vec = np.zeros(axis_len, dtype=np.float64)
        np.add.at(vec, axis_idx, values[keep_mask].astype(np.float64))
        rows.append(vec[detected_idx])
        targets.append(target_ensembl[row])

    X = np.vstack(rows).astype(np.float32)
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    obs = pd.DataFrame({"target_gene": targets})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes_detected))


def run_adapter(mtx_dir: Path = DEFAULT_MTX_DIR, axis: CanonicalAxis | None = None) -> AdapterOutput:
    axis = axis or resolve_active_axis()
    axis_len = len(axis.ensembl_ids)
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    gene_symbols = (mtx_dir / "genes.tsv").read_text().splitlines()
    symbol_ref = load_symbol_to_ensembl_reference()
    var_ensembl_ids = [symbol_ref.get(s, f"__unresolved__{s}") for s in gene_symbols]
    n_var_unresolved = sum(1 for e in var_ensembl_ids if e.startswith("__unresolved__"))
    cmap = build_column_map(axis, var_ensembl_ids)

    md = pd.read_csv(mtx_dir / "meta_data.csv")
    cell_line_registry = load_registry()

    obs_gene_symbol = md["gene"].astype(str).tolist()
    obs_target = ["non-targeting" if g == "NT" else g for g in obs_gene_symbol]
    obs_guide = md["guide"].astype(str).tolist()
    obs_pathway = md["pathway"].astype(str).tolist()
    obs_cell_type = md["cell_type"].astype(str).tolist()

    shape_report = check_construct_shape(obs_guide, obs_target, expected_n_guides=1)

    cell_line_norm: list[str | None] = []
    cell_lines_unrecognized: set[str] = set()
    for cl in obs_cell_type:
        norm = cell_line_registry.normalize(cl)
        if norm is None:
            cell_lines_unrecognized.add(cl)
        cell_line_norm.append(norm)

    target_unresolved: set[str] = set()
    target_ensembl: list[str] = []
    for sym in obs_target:
        if sym == CONTROL_LABEL:
            target_ensembl.append(sym)
            continue
        eid = symbol_ref.get(sym)
        if eid is None:
            target_unresolved.add(sym)
            target_ensembl.append(sym)
        else:
            target_ensembl.append(eid)

    pb_acc = GroupAccumulator(n_genes=axis_len)
    guide_acc = GroupAccumulator(n_genes=axis_len)
    noise_acc = NoiseModelAccumulator(n_genes=axis_len)
    guide_target: dict[tuple, str] = {}

    n_cells_total = 0
    valid_src = cmap.col_to_axis >= 0

    for cell_col, gene_rows, values in _iter_cell_columns(mtx_dir / "matrix.mtx"):
        row = cell_col - 1  # meta_data.csv / barcodes.tsv are 0-indexed, mtx cols are 1-indexed
        n_cells_total += 1
        cell_line = cell_line_norm[row]
        if cell_line is None:
            continue

        context = obs_pathway[row]
        target = target_ensembl[row]
        guide = obs_guide[row]
        cell_umi = float(values.sum())

        keep_mask = valid_src[gene_rows]
        axis_idx = cmap.col_to_axis[gene_rows[keep_mask]]
        vec = np.zeros(axis_len, dtype=np.float64)
        np.add.at(vec, axis_idx, values[keep_mask].astype(np.float64))

        pb_acc.add((DATASET_ID, cell_line, context, target), vec, cell_umi)
        guide_acc.add((DATASET_ID, cell_line, context, guide), vec, cell_umi)
        guide_target.setdefault((cell_line, context, guide), target)
        if target == CONTROL_LABEL:
            cpm = vec / cell_umi * 1e6 if cell_umi > 0 else np.zeros_like(vec)
            noise_acc.add((DATASET_ID, cell_line, context), cpm, vec)

    pseudobulk_rows = pb_acc.rows(("dataset_id", "cell_line", "context", "target_gene"))
    for prow in pseudobulk_rows:
        prow["detected_mask"] = cmap.detected_mask.tolist()
    pseudobulk = pd.DataFrame(pseudobulk_rows)[
        ["dataset_id", "cell_line", "context", "target_gene", "n_cells", "total_umi", "median_umi_per_cell", "counts", "detected_mask"]
    ]

    ntc_cpm_by_group = dict(noise_acc.mean)
    guide_rows = guide_acc.rows(("dataset_id", "cell_line", "context", "guide_id"))
    for grow in guide_rows:
        key = (grow["cell_line"], grow["context"], grow["guide_id"])
        target = guide_target[key]
        grow["target_gene"] = target
        axis_idx = axis_pos.get(target)
        group_key = (grow["dataset_id"], grow["cell_line"], grow["context"])
        ntc_mean = ntc_cpm_by_group.get(group_key)
        if target == CONTROL_LABEL or ntc_mean is None or axis_idx is None or ntc_mean[axis_idx] == 0:
            grow["kd_efficiency"] = None
        else:
            guide_umi = sum(grow["counts"])
            guide_cpm_target = grow["counts"][axis_idx] / guide_umi * 1e6 if guide_umi else 0.0
            grow["kd_efficiency"] = float(1.0 - guide_cpm_target / ntc_mean[axis_idx])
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
        n_cells_dropped_construct_shape=shape_report.n_unexpected_shape,
        n_target_mismatch=shape_report.n_target_mismatch,
        target_mismatch_examples=shape_report.target_mismatch_examples,
        target_symbols_unresolved=sorted(target_unresolved),
        gene_symbols_unresolved=n_var_unresolved,
        cell_lines_unrecognized=sorted(cell_lines_unrecognized),
        contexts_seen=sorted(set(obs_pathway)),
    )
