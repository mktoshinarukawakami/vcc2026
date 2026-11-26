"""Augments replogle_gwps_bulk_investigate.py's reconstructed K562-GWPS-bulk
delta table with the raw ingredients (`total_t`, per-target CPM, and the
canonical-axis NTC CPM) needed to apply absolute-pseudocount reference
shrinkage (pseudocount_shrinkage.py) at LOAD time with an arbitrary
pseudo_count, without re-reading the 374MB raw h5ad on every harness run.

Reuses the exact same target-parsing / CPM-reconstruction recipe as
replogle_gwps_bulk_investigate.py (X = per-cell-mean raw counts,
UMI_count_unfiltered = per-cell-mean UMI, weighted by num_cells_filtered) --
see that script's docstring for the full R1 justification. This script does
NOT change that recipe or its output delta values at pseudo_count=0; it only
adds the columns needed to reproduce the SAME shrinkage math used for the
Orion sources (source_delta.py) on this source too.

`total_t` per target is the weighted sum of per-condition mean-UMI-per-cell
times that condition's cell count, summed over all guide-pair rows assigned
to the target -- i.e. an estimate of the total UMI pooled across all cells
CRISPRi'd against that target, on the same "pool depth" footing `total_umi`
represents for the Orion pseudobulk pools in source_delta.py.

Output: `data/interim/replogle_k562_gwps_bulk_shrinkable.parquet`
(target_gene, n_cells, total_t, cpm_axis [18533-dim, canonical axis]) +
`data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy` (18533-dim).

CLI: uv run --no-sync python scripts/gwps_bulk_shrinkage_prep.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

H5AD_PATH = REPO_ROOT / "data" / "raw" / "replogle" / "K562_gwps_raw_bulk_01.h5ad"
OUT_PARQUET = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_shrinkable.parquet"
OUT_NTC_CPM = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_ntc_cpm_axis.npy"

GENE_TRANSCRIPT_RE = re.compile(r"^\d+_(.+)_([^_]+)_([^_]+)$")


def parse_target(gene_transcript: str) -> tuple[str, str]:
    if "non-targeting" in gene_transcript:
        return "non-targeting", "non-targeting"
    m = GENE_TRANSCRIPT_RE.match(gene_transcript)
    if not m:
        return "UNPARSED", "UNPARSED"
    symbol, _guidepair, ensg = m.group(1), m.group(2), m.group(3)
    return symbol, ensg


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    n_axis = len(axis.ensembl_ids)

    with h5py.File(H5AD_PATH, "r") as f:
        X = np.asarray(f["X"], dtype=np.float64)
        gene_transcript = np.asarray(f["obs"]["gene_transcript"]).astype(str)
        core_control = np.asarray(f["obs"]["core_control"]).astype(bool)
        num_cells_unfiltered = np.asarray(f["obs"]["num_cells_unfiltered"], dtype=np.float64)
        umi_count_unfiltered = np.asarray(f["obs"]["UMI_count_unfiltered"], dtype=np.float64)
        gene_id = np.asarray(f["var"]["gene_id"]).astype(str)

    n_cond, n_genes = X.shape
    local_to_axis = np.array([axis_pos.get(g, -1) for g in gene_id])
    valid_gene = local_to_axis >= 0
    print(f"{n_genes} local genes, {int(valid_gene.sum())} map onto the {n_axis}-gene canonical axis")

    cpm = X / np.maximum(umi_count_unfiltered, 1.0)[:, None] * 1e6  # (n_cond, n_genes), local axis

    # cell-count weight: num_cells_unfiltered has fewer NaNs than num_cells_filtered
    # (confirmed in replogle_gwps_bulk_investigate.py's own Q1 check); rows with a
    # NaN or non-positive weight are dropped from all pooling below (R2: not silently
    # zero-filled -- just excluded from the weighted pool, same as a missing row).
    w_all = num_cells_unfiltered.copy()
    n_bad_w = int((~np.isfinite(w_all) | (w_all <= 0)).sum())
    print(f"{n_bad_w}/{n_cond} rows have a missing/non-positive cell-count weight -- excluded from pooling")
    w_all[~np.isfinite(w_all) | (w_all <= 0)] = 0.0

    ntc_mask = core_control & (w_all > 0)
    ntc_cpm_local = np.average(cpm[ntc_mask], axis=0, weights=w_all[ntc_mask])
    ntc_cpm_axis = np.zeros(n_axis)
    ntc_cpm_axis[local_to_axis[valid_gene]] = ntc_cpm_local[valid_gene]
    np.save(OUT_NTC_CPM, ntc_cpm_axis)
    print(f"written {OUT_NTC_CPM}")

    targets_symbol = np.empty(n_cond, dtype=object)
    targets_ensembl = np.empty(n_cond, dtype=object)
    for i, gt in enumerate(gene_transcript):
        _s, e = parse_target(gt)
        targets_ensembl[i] = e
    unique_targets = sorted(set(targets_ensembl) - {"non-targeting", "UNPARSED"})

    rows_out = []
    for t in unique_targets:
        idx = np.where((targets_ensembl == t) & ~core_control & (w_all > 0))[0]
        if idx.size == 0:
            continue
        w = w_all[idx]
        target_cpm_local = np.average(cpm[idx], axis=0, weights=w)
        # total_t: weighted-mean-UMI-per-cell * total pooled cells, i.e. an estimate
        # of the total UMI summed over every cell assigned to this target across its
        # guide-pair rows -- the same "raw pool depth" footing total_umi represents
        # for the Orion pseudobulk pools (source_delta.py).
        total_t = float(np.average(umi_count_unfiltered[idx], weights=w) * w.sum())
        cpm_axis = np.zeros(n_axis)
        cpm_axis[local_to_axis[valid_gene]] = target_cpm_local[valid_gene]
        rows_out.append(dict(target_gene=t, n_cells=float(w.sum()), total_t=total_t,
                              cpm_axis=cpm_axis.tolist()))

    df = pd.DataFrame(rows_out)
    df.to_parquet(OUT_PARQUET)
    print(f"written {OUT_PARQUET} ({len(df)} targets)")
    print(f"total_t distribution: median={df['total_t'].median():.3g} "
          f"p25={df['total_t'].quantile(.25):.3g} p75={df['total_t'].quantile(.75):.3g}")


if __name__ == "__main__":
    main()
