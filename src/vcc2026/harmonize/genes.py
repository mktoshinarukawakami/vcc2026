"""Gene axis harmonization (CLAUDE.md contract + R2: never fill missing silently).

Resolves the active canonical axis from `configs/canonical_genes.yaml`
(auto-switches to the real VCC2026 18,533-gene axis once
`data/external/gene_names.csv` exists — CLAUDE.md "遺伝子軸について"), and
maps an arbitrary dataset's own gene ID list onto that axis while reporting
every failure instead of silently dropping or zero-filling it.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]


def _strip_version(ensembl_id: str) -> str:
    return ensembl_id.split(".")[0]


@dataclass
class CanonicalAxis:
    name: str
    ensembl_ids: list[str]  # the canonical gene axis, version-stripped Ensembl IDs
    unresolved_symbols: list[str]  # only for vcc2026_18533: symbols with no Ensembl match


def _load_reference_table(ref_cfg: dict, root: Path) -> pd.DataFrame:
    path = root / ref_cfg["path"]
    if not path.exists():
        raise FileNotFoundError(
            f"gene reference table not found: {path}. "
            "Run Phase 1's minimal-subset download for orion first "
            "(docs/dataset_notes/orion.md)."
        )
    df = pd.read_parquet(path, columns=[ref_cfg["ensembl_column"], ref_cfg["symbol_column"]])
    df = df.rename(columns={ref_cfg["ensembl_column"]: "ensembl_id", ref_cfg["symbol_column"]: "symbol"})
    df["ensembl_id"] = df["ensembl_id"].map(_strip_version)
    return df


@lru_cache(maxsize=4)
def load_symbol_to_ensembl_reference(root: Path | None = None) -> dict[str, str]:
    """The broad (near-genome-wide) symbol -> Ensembl ID lookup used to resolve a
    perturbation's `target_gene` label even when that gene isn't in the dataset's
    own measured `var` panel (e.g. a truncated/toy sample). Ambiguous symbols
    (multiple Ensembl IDs) are left out rather than guessed — see
    `resolve_active_axis`'s identical rule for the canonical axis itself.

    Sourced from orion's `gene_metadata.parquet` (configs/canonical_genes.yaml's
    `ensembl_protein_coding` axis reference table — the broadest one we have).
    """
    root = root or REPO_ROOT
    cfg = yaml.safe_load((root / "configs" / "canonical_genes.yaml").read_text())
    ref = _load_reference_table(cfg["axes"]["ensembl_protein_coding"]["reference_table"], root)
    symbol_to_ensembl: dict[str, str] = {}
    for symbol, group in ref.groupby("symbol"):
        if len(group) == 1:
            symbol_to_ensembl[symbol] = group["ensembl_id"].iloc[0]
    return symbol_to_ensembl


def resolve_active_axis(config_path: Path | None = None, root: Path | None = None) -> CanonicalAxis:
    """Resolve the canonical gene axis per configs/canonical_genes.yaml.

    Auto-switches to `vcc2026_18533` when `data/external/gene_names.csv`
    exists, else falls back to `ensembl_protein_coding`.
    """
    root = root or REPO_ROOT
    config_path = config_path or (root / "configs" / "canonical_genes.yaml")
    cfg = yaml.safe_load(config_path.read_text())

    switch_file = root / cfg["switch_on_file"]
    axis_name = cfg["preferred_axis"] if switch_file.exists() else cfg["fallback_axis"]
    axis_cfg = cfg["axes"][axis_name]

    if axis_name == "ensembl_protein_coding":
        ref = _load_reference_table(axis_cfg["reference_table"], root)
        ensembl_ids = sorted(ref["ensembl_id"].unique().tolist())
        return CanonicalAxis(name=axis_name, ensembl_ids=ensembl_ids, unresolved_symbols=[])

    # vcc2026_18533: resolve each symbol in gene_names.csv to Ensembl via the reference table
    symbol_to_ensembl = load_symbol_to_ensembl_reference(root)
    symbols = pd.read_csv(root / axis_cfg["source_csv"]["path"])[axis_cfg["source_csv"]["symbol_column"]].tolist()
    ensembl_ids: list[str] = []
    unresolved: list[str] = []
    for sym in symbols:
        eid = symbol_to_ensembl.get(sym)
        if eid is None:
            unresolved.append(sym)
        else:
            ensembl_ids.append(eid)

    return CanonicalAxis(name=axis_name, ensembl_ids=ensembl_ids, unresolved_symbols=unresolved)


@dataclass
class GeneMappingResult:
    n_source_genes: int
    n_matched: int
    n_unmatched_source: int  # source genes with no home on the canonical axis
    unmatched_source_ids: list[str]
    n_canonical_detected: int  # canonical-axis genes actually present in this source
    n_many_to_one: int  # canonical IDs that multiple source genes mapped to (paralogs/dup symbols)
    many_to_one_ids: list[str]
    mapped_counts: np.ndarray  # len == len(axis.ensembl_ids); summed counts on the canonical axis
    detected_mask: np.ndarray  # len == len(axis.ensembl_ids); True if gene existed in source var

    @property
    def mapping_rate(self) -> float:
        return self.n_matched / self.n_source_genes if self.n_source_genes else 0.0


@dataclass
class ColumnMap:
    """Which source column (if any) feeds each canonical-axis gene.

    Chunk-friendly: an adapter builds this ONCE from the dataset's var table,
    then reuses `col_to_axis` for every cell chunk via a scatter-add —
    no per-chunk string matching.
    """

    n_axis: int
    col_to_axis: np.ndarray  # len == n_source_genes; canonical axis index, or -1 if unmatched
    chosen_col_for_axis: dict[int, int]  # axis_idx -> the one source col selected (post tie-break)
    unmatched_source_ids: list[str]
    many_to_one_ids: list[str]
    detected_mask: np.ndarray  # len == n_axis


def build_column_map(
    axis: CanonicalAxis,
    source_ensembl_ids: list[str],
    tie_break_expr: np.ndarray | None = None,
) -> ColumnMap:
    """Resolve one dataset's gene axis onto the canonical axis.

    `tie_break_expr`, if given, is a per-source-column mean/summed expression
    vector — used only to break many-to-one ties by picking the higher-
    expressed source gene (CLAUDE.md: "多対一... は合算せず、警告を出して
    最も発現の高いものを採用"). Without it, ties resolve to the first-seen
    column and are still recorded in `many_to_one_ids` (never silent).
    """
    source_ids = [_strip_version(g) for g in source_ensembl_ids]
    axis_index = {g: i for i, g in enumerate(axis.ensembl_ids)}
    n_axis = len(axis.ensembl_ids)

    col_to_axis = np.full(len(source_ids), -1, dtype=np.int64)
    detected_mask = np.zeros(n_axis, dtype=bool)
    candidates: dict[int, list[int]] = {}

    unmatched: list[str] = []
    for col, sid in enumerate(source_ids):
        axis_idx = axis_index.get(sid)
        if axis_idx is None:
            unmatched.append(sid)
            continue
        candidates.setdefault(axis_idx, []).append(col)

    many_to_one_ids: list[str] = []
    chosen_col_for_axis: dict[int, int] = {}
    for axis_idx, cols in candidates.items():
        detected_mask[axis_idx] = True
        if len(cols) == 1:
            chosen = cols[0]
        else:
            many_to_one_ids.append(axis.ensembl_ids[axis_idx])
            chosen = max(cols, key=lambda c: tie_break_expr[c]) if tie_break_expr is not None else cols[0]
        chosen_col_for_axis[axis_idx] = chosen
        col_to_axis[chosen] = axis_idx

    return ColumnMap(
        n_axis=n_axis,
        col_to_axis=col_to_axis,
        chosen_col_for_axis=chosen_col_for_axis,
        unmatched_source_ids=unmatched,
        many_to_one_ids=many_to_one_ids,
        detected_mask=detected_mask,
    )


def map_to_canonical(
    axis: CanonicalAxis,
    source_ensembl_ids: list[str],
    source_counts: np.ndarray | None = None,
) -> GeneMappingResult:
    """Map one dataset's own gene axis onto the canonical axis (whole-array convenience wrapper).

    `source_counts`, if given, is (n_cells_or_samples, n_source_genes) — used only to
    break many-to-one ties by picking the higher-expressed source gene. Never silently
    zero-fills: genes absent from `source_ensembl_ids` get `detected_mask=False`,
    distinct from genes present but expressed at zero.
    """
    tie_break = source_counts.mean(axis=0) if source_counts is not None else None
    cmap = build_column_map(axis, source_ensembl_ids, tie_break_expr=tie_break)

    mapped_counts = np.zeros(cmap.n_axis, dtype=np.float64)
    if source_counts is not None:
        for axis_idx, col in cmap.chosen_col_for_axis.items():
            mapped_counts[axis_idx] = source_counts[:, col].sum()

    unmatched = cmap.unmatched_source_ids
    many_to_one_ids = cmap.many_to_one_ids
    detected_mask = cmap.detected_mask

    return GeneMappingResult(
        n_source_genes=len(source_ensembl_ids),
        n_matched=len(source_ensembl_ids) - len(unmatched),
        n_unmatched_source=len(unmatched),
        unmatched_source_ids=unmatched,
        n_canonical_detected=int(detected_mask.sum()),
        n_many_to_one=len(many_to_one_ids),
        many_to_one_ids=many_to_one_ids,
        mapped_counts=mapped_counts,
        detected_mask=detected_mask,
    )
