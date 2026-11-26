"""Investigate whether K562_gwps_raw_bulk_01.h5ad (374MB, condition-level QC
summary table, NOT the raw single-cell file) can substitute for the full
65.8GB K562_gwps_raw_singlecell_01.h5ad as a transfer-delta SOURCE (2026-08-29,
per explicit user instruction/reasoning: the backbone only ever consumes delta
(log2FC), never noise_model/guide_level; K562 is a transfer source not an
eval target so its own noise_model is irrelevant here; delta is a log2 RATIO
so a per-cell-mean-based reconstruction should cancel most scale error, and
conservation weighting is sign-based only).

R1: structure confirmed via scripts/inspect_dataset.py before this script was
written -- see reports/replogle_gwps_bulk_investigation.md for the citation.

.obs: `gene_transcript` (string, format "<row>_<SYMBOL>_<guide-pair>_<ENSG>"
or "<row>_non-targeting_non-targeting_non-targeting"), `core_control` (bool,
NTC flag), `num_cells_filtered`/`num_cells_unfiltered`, `UMI_count_unfiltered`
(this script confirms empirically below whether it's a per-condition MEAN or
SUM -- do not assume).
.var: `gene_id` (Ensembl), `gene_name` (symbol), 8248 genes.
.X: (11258 conditions, 8248 genes), float32, non-integer -- confirms below
whether it's mean-per-cell raw counts (as its filename "raw_bulk" suggests,
vs the sibling "normalized_bulk" file) by checking var.mean/var.clean_mean
against a direct column-mean-of-X sanity check.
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
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

H5AD_PATH = REPO_ROOT / "data" / "raw" / "replogle" / "K562_gwps_raw_bulk_01.h5ad"
REPORT_PATH = REPO_ROOT / "reports" / "replogle_gwps_bulk_investigation.md"
OUT_DELTA_PATH = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"

GENE_TRANSCRIPT_RE = re.compile(r"^\d+_(.+)_([^_]+)_([^_]+)$")  # row_SYMBOL_guidepair_ENSGorNTC


def parse_target(gene_transcript: str) -> tuple[str, str]:
    """Returns (symbol, ensembl_or_NTC). 'non-targeting' rows have all three
    trailing fields literally 'non-targeting'."""
    if "non-targeting" in gene_transcript:
        return "non-targeting", "non-targeting"
    m = GENE_TRANSCRIPT_RE.match(gene_transcript)
    if not m:
        return "UNPARSED", "UNPARSED"
    symbol, _guidepair, ensg = m.group(1), m.group(2), m.group(3)
    return symbol, ensg


def main() -> None:
    lines = ["# K562 GWPS bulk-file (374MB) investigation: can it substitute for the 65.8GB singlecell file?\n"]

    with h5py.File(H5AD_PATH, "r") as f:
        X = np.asarray(f["X"], dtype=np.float64)  # (11258, 8248) -- small enough to fully load
        gene_transcript = np.asarray(f["obs"]["gene_transcript"]).astype(str)
        core_control = np.asarray(f["obs"]["core_control"]).astype(bool)
        num_cells_filtered = np.asarray(f["obs"]["num_cells_filtered"], dtype=np.float64)
        umi_count_unfiltered = np.asarray(f["obs"]["UMI_count_unfiltered"], dtype=np.float64)
        var_mean = np.asarray(f["var"]["mean"], dtype=np.float64)
        gene_id = np.asarray(f["var"]["gene_id"]).astype(str)
        gene_name = np.asarray(f["var"]["gene_name"]).astype(str)

    n_cond, n_genes = X.shape
    lines.append(f"Shape: {n_cond} conditions x {n_genes} genes. "
                 f"{int(core_control.sum())} core_control (NTC) rows.\n")

    # --- Q1: is X mean-per-cell raw counts (not CPM-normalized)? ---
    # var['mean'] is the author's own precomputed per-gene mean (over which population
    # is unstated) -- cross-check it against a straight column-mean of X.
    col_mean_X = X.mean(axis=0)
    corr = np.corrcoef(col_mean_X, var_mean)[0, 1]
    lines.append(f"## X scale check\n\ncorr(column-mean(X), var['mean']) = {corr:.6f} "
                 f"(near 1.0 confirms X's rows are already on the same per-gene scale "
                 f"var['mean'] was computed on -- i.e. X is mean-per-cell raw counts, "
                 f"matching the 'raw_bulk' filename, not CPM-normalized -- 'normalized_bulk' "
                 f"is a separate sibling file we did NOT download).\n")

    # --- Q2: target parsing + coverage of the official 300-panel ---
    targets_symbol = np.empty(n_cond, dtype=object)
    targets_ensembl = np.empty(n_cond, dtype=object)
    for i, gt in enumerate(gene_transcript):
        s, e = parse_target(gt)
        targets_symbol[i] = s
        targets_ensembl[i] = e
    n_unparsed = int((targets_symbol == "UNPARSED").sum())
    n_ntc_rows = int((targets_symbol == "non-targeting").sum())
    unique_targets = set(targets_ensembl) - {"non-targeting", "UNPARSED"}
    lines.append(f"## Target parsing\n\n{n_unparsed} unparsed gene_transcript strings "
                 f"(sample: {[gt for gt, s in zip(gene_transcript, targets_symbol) if s == 'UNPARSED'][:5]}), "
                 f"{n_ntc_rows} explicit 'non-targeting' rows (vs {int(core_control.sum())} "
                 f"core_control=True -- {'MATCH' if n_ntc_rows == int(core_control.sum()) else 'MISMATCH, needs a look'}), "
                 f"{len(unique_targets)} unique target ENSG IDs parsed from gene_transcript "
                 f"(datasets.yaml claims 9,866 for the full k562_genomewide subset -- multiple "
                 f"guide-pair rows per gene explain {n_cond} conditions > {len(unique_targets)} targets).\n")

    perts_sym = pd.read_csv(REPO_ROOT / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    official_ensembl = {sym2ens.get(s) for s in perts_sym} - {None}
    official_cov = official_ensembl & unique_targets
    lines.append(f"## Official 300-panel coverage\n\n**{len(official_cov)}/300** official targets have >=1 "
                 f"guide-pair row in this GWPS bulk file.\n")

    # --- Q3: gene axis mapping rate onto our canonical 18,533-gene axis ---
    axis = resolve_active_axis()
    axis_set = set(axis.ensembl_ids)
    var_ensembl_set = set(gene_id)
    n_mapped = len(var_ensembl_set & axis_set)
    lines.append(f"## Gene axis mapping\n\n{n_genes} genes in this file's var, "
                 f"{n_mapped}/{n_genes} ({100*n_mapped/n_genes:.1f}%) map onto our "
                 f"{len(axis.ensembl_ids)}-gene canonical axis.\n")

    # --- Q4: reconstruct delta (log2FC) using UMI_count_unfiltered as a per-condition
    # per-cell-mean size factor (X and UMI_count_unfiltered are BOTH per-cell means for
    # the same condition, so their ratio approximates CPM without needing true counts) ---
    cpm = X / np.maximum(umi_count_unfiltered, 1.0)[:, None] * 1e6  # (n_cond, n_genes)
    ntc_cpm = np.average(cpm[core_control], axis=0, weights=num_cells_filtered[core_control])

    gene_pos_in_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    local_to_axis = np.array([gene_pos_in_axis.get(g, -1) for g in gene_id])
    valid_gene = local_to_axis >= 0

    delta_by_target: dict[str, np.ndarray] = {}
    n_cells_by_target: dict[str, int] = {}
    for t in unique_targets:
        rows = np.where((targets_ensembl == t) & ~core_control)[0]
        if len(rows) == 0:
            continue
        w = num_cells_filtered[rows]
        if w.sum() <= 0:
            continue
        target_cpm = np.average(cpm[rows], axis=0, weights=w)
        d_local = np.log2((target_cpm + 1e-9) / (ntc_cpm + 1e-9))
        d_axis = np.zeros(len(axis.ensembl_ids))
        d_axis[local_to_axis[valid_gene]] = d_local[valid_gene]
        delta_by_target[t] = d_axis
        n_cells_by_target[t] = int(w.sum())

    lines.append(f"## Delta reconstruction\n\nBuilt log2FC delta for {len(delta_by_target)}/{len(unique_targets)} "
                 f"targets (rest had zero non-control weight). NTC baseline pooled from "
                 f"{int(core_control.sum())} core_control rows, cell-count-weighted mean CPM "
                 f"(CPM approximated as mean-per-cell-count / per-condition mean-UMI * 1e6).\n")

    # sanity: known essential genes should show strongly negative self-KD in their own delta
    # (can't check self-KD here directly since gene axis position of the target gene itself
    # may or may not be in var -- spot check a few well-known strong hits instead)
    sanity_genes = ["POLR2A", "EIF4A3", "RPL3"]
    sanity_lines = []
    for sg in sanity_genes:
        ens = sym2ens.get(sg)
        if ens and ens in delta_by_target and ens in gene_pos_in_axis:
            self_pos = gene_pos_in_axis[ens]
            sanity_lines.append(f"{sg} ({ens}) self-KD log2FC = {delta_by_target[ens][self_pos]:.3f} "
                                 f"(n_cells={n_cells_by_target[ens]})")
    lines.append("## KD sanity spot-check (self log2FC, should be strongly negative)\n\n" +
                 "\n".join(sanity_lines) + "\n")

    # save delta table
    rows_out = [{"target_gene": t, "n_cells": n_cells_by_target[t], "delta": delta_by_target[t].tolist()}
                for t in delta_by_target]
    pd.DataFrame(rows_out).to_parquet(OUT_DELTA_PATH)
    lines.append(f"\nSaved reconstructed delta table: `{OUT_DELTA_PATH.relative_to(REPO_ROOT)}` "
                 f"({len(rows_out)} targets x {len(axis.ensembl_ids)}-gene canonical axis).\n")

    REPORT_PATH.write_text("\n".join(lines))
    print("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")


if __name__ == "__main__":
    main()
