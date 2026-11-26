"""Loader for the marson2025 CD4+ T-cell DE source (4th transfer source).

Mirrors renderer_transfer_backbone_gwps.load_gwps_bulk_k562's contract:
  load_marson_cd4t(targets, local_genes, axis_pos, condition="Rest",
                   se_shrink_lam=0.0)
    -> {target_ensembl: delta_on_LOCAL_gene_axis}

The prep table (scripts/marson_cd4t_de_prep.py) stores per-target log2FC on the
CANONICAL 18102 axis plus a `detected` mask (10,282 readout genes) and, when
available, the DESeq-style SE.

- Genes not in the readout set: delta stays 0 AND the abstain is real -- the
  renderer's combine_vote treats sign(0)=0 as "did not vote", so a 0 here is a
  genuine abstention, not a claimed "no effect".
- `se_shrink_lam > 0`: precision shrinkage delta <- delta / (1 + lam * SE^2)
  (per-gene; NaN SE -> no shrink). This is the "SE precomputed -> apply
  precision shrinkage directly" path the user flagged.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402


def _table_path(condition: str) -> Path:
    return REPO / "data" / "interim" / f"marson_cd4t_{condition.lower()}_delta.parquet"


def load_marson_cd4t(targets: list[str], local_genes: list[str], axis_pos: dict,
                     condition: str = "Rest", se_shrink_lam: float = 0.0) -> dict[str, np.ndarray]:
    path = _table_path(condition)
    if not path.exists():
        raise FileNotFoundError(f"{path} -- run scripts/marson_cd4t_de_prep.py {condition}")
    df = pd.read_parquet(path)

    canon = resolve_active_axis()
    canon_pos = {g: i for i, g in enumerate(canon.ensembl_ids)}
    local_to_canon = np.array([canon_pos.get(g, -1) for g in local_genes])
    valid = local_to_canon >= 0

    has_se = "se" in df.columns and se_shrink_lam > 0
    by_target: dict[str, np.ndarray] = {}
    for r in df.itertuples(index=False):
        d = np.asarray(r.delta, dtype=np.float64)
        if has_se:
            se = np.asarray(r.se, dtype=np.float64)
            fac = np.where(np.isfinite(se), 1.0 / (1.0 + se_shrink_lam * se * se), 1.0)
            d = d * fac
        by_target[r.target_gene] = d

    out: dict[str, np.ndarray] = {}
    for t in targets:
        arr = by_target.get(t)
        if arr is None:
            continue
        local_arr = np.zeros(len(local_genes))
        local_arr[valid] = arr[local_to_canon[valid]]
        out[t] = local_arr
    return out
