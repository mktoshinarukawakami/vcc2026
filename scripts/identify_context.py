#!/usr/bin/env python3
"""Identify which (if any) of our real Perturb-seq cell lines a VCC2026
control-cell context (A/B/C, and D/E/F when released 2026-10-22) matches.

Usage:
    uv run python scripts/identify_context.py <control_h5ad> <output_report.md>

No cell-line names are hardcoded as "the query" -- the script takes any
control h5ad (must have the standard var_names=gene symbols, raw counts
layout used by data/external/vcc_2026_controls/context_*.h5ad) and compares
it against every real NTC pseudobulk profile currently in data/processed/.
Re-runs cleanly once D/E/F controls exist.

Method (per user spec, three independent similarity methods so no single
metric drives the call):
  1. Pearson correlation of log1p(CPM)
  2. Spearman (rank) correlation
  3. Cosine similarity after two-sample quantile normalization (removes
     marginal-distribution / assay-depth differences, keeps rank pattern)
Plus independent evidence: marker-gene panels (sex, tissue lineage,
pluripotency, erythroid, p53 pathway baseline), a chromosome-position-
smoothed expression-ratio CNV proxy (NOT single-cell inferCNV -- no per-cell
read-depth segmentation, just a bulk moving-average dosage signal), and a
same-line/different-assay correlation baseline (K562 in replogle vs jiang)
so absolute correlation values have a reference point (10x Flex probe-based
vs 3' v3 poly-A assays do not correlate at 1.0 even for the identical line).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

DATASETS = ["orion", "jiang", "replogle", "nadig", "vcc2025"]
GENE_POSITIONS = REPO_ROOT / "data" / "external" / "ensembl_gene_positions" / "GRCh38_gene_positions.parquet"

MARKER_PANELS = {
    "sex": ["XIST", "RPS4Y1", "DDX3Y", "UTY", "EIF1AY"],
    "liver": ["ALB", "APOA1", "APOB", "TTR", "SERPINA1"],
    "t_cell": ["CD3D", "CD3E", "PTPRC", "CD2", "LCK"],
    "gut": ["CDX2", "VIL1", "LGALS4", "TFF3"],
    "stem": ["POU5F1", "NANOG", "LIN28A", "SOX2", "DNMT3B"],
    "erythroid": ["HBG1", "HBZ", "GATA1", "GYPA"],
    "epithelial": ["KRT18", "KRT8", "EPCAM", "CDH1"],
    "breast": ["ESR1", "GATA3", "KRT19"],
    "lung": ["NKX2-1", "SFTPC", "NAPSA"],
    "p53_baseline": ["CDKN1A", "MDM2", "GADD45A"],
}

# CNV literature signatures worth a targeted look (not exhaustive, not a
# substitute for real segmentation -- see module docstring).
CNV_WATCH = {
    "K562 (BCR-ABL t(9;22), documented amplification)": ["9", "22"],
    "HAP1 (near-haploid: broadly flat, no arm-specific gains expected)": [],
}


def load_axis_and_sym2ens():
    axis = resolve_active_axis()
    sym2ens = load_symbol_to_ensembl_reference()
    return axis, sym2ens


def query_pseudobulk_cpm(h5ad_path: Path, axis, sym2ens) -> tuple[np.ndarray, np.ndarray, int]:
    """Sum raw counts across ALL cells in the control h5ad, map into the
    canonical Ensembl axis, return (cpm_on_axis, resolved_mask, n_cells)."""
    # Context control files are ~200MB (18,400 cells) -- small enough to load fully
    # (R5's backed-mode rule targets the multi-hundred-GB raw ingestion files, not
    # these), avoiding backed-mode sparse-sum quirks.
    a = ad.read_h5ad(h5ad_path)
    genes = list(a.var_names)
    n_cells = a.shape[0]
    total_per_gene = np.asarray(a.X.sum(axis=0)).ravel().astype(np.float64)

    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    axis_sum = np.zeros(len(axis.ensembl_ids), dtype=np.float64)
    resolved_mask = np.zeros(len(axis.ensembl_ids), dtype=bool)
    n_unresolved = 0
    for i, g in enumerate(genes):
        ens = sym2ens.get(g)
        if ens is not None and ens in gene_pos_axis:
            pos = gene_pos_axis[ens]
            axis_sum[pos] += total_per_gene[i]
            resolved_mask[pos] = True
        else:
            n_unresolved += 1
    total = axis_sum.sum()
    cpm = axis_sum / max(total, 1.0) * 1e6
    print(f"query {h5ad_path.name}: {n_cells} cells, {resolved_mask.sum()}/{len(genes)} panel genes resolved "
          f"onto the {len(axis.ensembl_ids)}-gene canonical axis ({n_unresolved} panel genes unresolved)")
    return cpm, resolved_mask, n_cells


def load_all_references(axis) -> pd.DataFrame:
    """Every (dataset_id, cell_line, context) NTC row across all 5 datasets,
    counts already aligned to the same canonical axis (CLAUDE.md schema
    contract) -- no per-line remapping needed."""
    rows = []
    for ds in DATASETS:
        path = REPO_ROOT / "data" / "processed" / ds / "pseudobulk.parquet"
        if not path.exists():
            print(f"WARNING: {path} missing, skipping dataset {ds}")
            continue
        df = pd.read_parquet(path)
        ntc = df[df["target_gene"] == "non-targeting"]
        for r in ntc.itertuples(index=False):
            counts = np.asarray(r.counts, dtype=np.float64)
            mask = np.asarray(r.detected_mask, dtype=bool)
            total = counts.sum()
            cpm = counts / max(total, 1.0) * 1e6
            rows.append({
                "dataset_id": r.dataset_id, "cell_line": r.cell_line, "context": r.context,
                "cpm": cpm, "detected_mask": mask, "n_cells": r.n_cells,
            })
    print(f"loaded {len(rows)} reference NTC profiles across {len(DATASETS)} datasets")
    return pd.DataFrame(rows)


def quantile_normalize_pair(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two-sample quantile normalization: both vectors get mapped to the
    same shared distribution (mean of the two sorted vectors), each
    retaining its own rank order."""
    order_a = np.argsort(a)
    order_b = np.argsort(b)
    mean_sorted = (a[order_a] + b[order_b]) / 2.0
    qa = np.empty_like(a)
    qb = np.empty_like(b)
    qa[order_a] = mean_sorted
    qb[order_b] = mean_sorted
    return qa, qb


def three_way_similarity(query_cpm: np.ndarray, query_mask: np.ndarray, ref_cpm: np.ndarray, ref_mask: np.ndarray) -> dict:
    m = query_mask & ref_mask
    n = int(m.sum())
    if n < 100:
        return {"n_genes": n, "pearson_log1p": np.nan, "spearman": np.nan, "cosine_qnorm": np.nan}
    q = query_cpm[m]
    r = ref_cpm[m]
    pearson = float(np.corrcoef(np.log1p(q), np.log1p(r))[0, 1])
    rank_q = pd.Series(q).rank().to_numpy()
    rank_r = pd.Series(r).rank().to_numpy()
    spearman = float(np.corrcoef(rank_q, rank_r)[0, 1])
    qq, qr = quantile_normalize_pair(q, r)
    denom = np.linalg.norm(qq) * np.linalg.norm(qr)
    cosine = float((qq @ qr) / denom) if denom > 0 else np.nan
    return {"n_genes": n, "pearson_log1p": pearson, "spearman": spearman, "cosine_qnorm": cosine}


def marker_table(query_cpm, query_mask, axis, sym2ens, refs: pd.DataFrame) -> pd.DataFrame:
    ens2pos = {e: i for i, e in enumerate(axis.ensembl_ids)}
    rows = []
    for category, genes in MARKER_PANELS.items():
        for g in genes:
            ens = sym2ens.get(g)
            pos = ens2pos.get(ens) if ens else None
            qval = float(query_cpm[pos]) if pos is not None and query_mask[pos] else None
            row = {"category": category, "gene": g, "query_cpm": qval}
            for _, ref in refs.iterrows():
                key = f"{ref['cell_line']}({ref['dataset_id']})"
                if pos is not None and ref["detected_mask"][pos]:
                    row[key] = float(ref["cpm"][pos])
                else:
                    row[key] = None
            rows.append(row)
    return pd.DataFrame(rows)


def cnv_proxy(query_cpm, query_mask, refs: pd.DataFrame, axis) -> pd.DataFrame:
    if not GENE_POSITIONS.exists():
        print(f"WARNING: {GENE_POSITIONS} missing, skipping CNV proxy")
        return pd.DataFrame()
    pos_df = pd.read_parquet(GENE_POSITIONS)
    ens2chrom = dict(zip(pos_df["ensembl_id"], pos_df["chrom"]))
    ens2start = dict(zip(pos_df["ensembl_id"], pos_df["start"]))

    chrom = np.array([ens2chrom.get(e) for e in axis.ensembl_ids], dtype=object)
    start = np.array([ens2start.get(e, -1) for e in axis.ensembl_ids], dtype=np.float64)
    has_pos = np.array([c is not None for c in chrom])

    # pooled "average karyotype" baseline: mean CPM across all reference lines
    # at each gene position (only where each reference detected the gene)
    ref_cpm_stack = np.stack(refs["cpm"].to_list())
    ref_mask_stack = np.stack(refs["detected_mask"].to_list())
    with np.errstate(invalid="ignore", divide="ignore"):
        pooled_mean = np.where(ref_mask_stack.sum(axis=0) > 0,
                                (ref_cpm_stack * ref_mask_stack).sum(axis=0) / np.maximum(ref_mask_stack.sum(axis=0), 1),
                                np.nan)

    def per_chrom_log2ratio(cpm, mask):
        valid = mask & has_pos & (pooled_mean > 0) & (cpm > 0)
        lr = np.log2((cpm[valid] + 1e-9) / (pooled_mean[valid] + 1e-9))
        chr_valid = chrom[valid]
        out = {}
        for c in [str(i) for i in range(1, 23)] + ["X", "Y"]:
            vals = lr[chr_valid == c]
            out[c] = float(np.median(vals)) if len(vals) >= 5 else np.nan
        return out

    rows = [{"line": "QUERY", **per_chrom_log2ratio(query_cpm, query_mask)}]
    for _, ref in refs.iterrows():
        label = f"{ref['cell_line']}({ref['dataset_id']})"
        rows.append({"line": label, **per_chrom_log2ratio(ref["cpm"], ref["detected_mask"])})
    return pd.DataFrame(rows)


def baseline_calibration(refs: pd.DataFrame) -> dict | None:
    """Same cell line (K562), different dataset/assay (replogle 3'v3 CZI-reprocessed
    vs jiang) -- gives a same-line reference point for the 3 similarity methods,
    since 10x Flex probe-based and 3' poly-A assays never hit 1.0 even identically."""
    k562_rows = refs[refs["cell_line"] == "K562"]
    if len(k562_rows) < 2:
        return None
    pairs = []
    rows = list(k562_rows.itertuples(index=False))
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            sim = three_way_similarity(rows[i].cpm, rows[i].detected_mask, rows[j].cpm, rows[j].detected_mask)
            pairs.append({"pair": f"{rows[i].dataset_id} vs {rows[j].dataset_id}", **sim})
    return pairs


def official_target_coverage(cell_line: str) -> tuple[int, int]:
    """Of the 300 official VCC2026 targets, how many have a real measured
    delta (non-NTC pseudobulk row) for this cell line in ANY dataset."""
    perts_path = REPO_ROOT / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv"
    if not perts_path.exists():
        return (-1, -1)
    perts = set(pd.read_csv(perts_path)["target_gene"].tolist())
    sym2ens = load_symbol_to_ensembl_reference()
    perts_ens = {sym2ens[p] for p in perts if p in sym2ens}

    covered = set()
    for ds in DATASETS:
        path = REPO_ROOT / "data" / "processed" / ds / "pseudobulk.parquet"
        if not path.exists():
            continue
        df = pd.read_parquet(path, columns=["cell_line", "target_gene"])
        matches = df[(df["cell_line"] == cell_line) & (df["target_gene"] != "non-targeting")]
        covered |= (set(matches["target_gene"]) & perts_ens)
    return (len(covered), len(perts))


def main() -> None:
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    control_h5ad = Path(sys.argv[1])
    out_path = Path(sys.argv[2])

    axis, sym2ens = load_axis_and_sym2ens()
    query_cpm, query_mask, n_cells = query_pseudobulk_cpm(control_h5ad, axis, sym2ens)
    refs = load_all_references(axis)

    sims = []
    for _, ref in refs.iterrows():
        sim = three_way_similarity(query_cpm, query_mask, ref["cpm"], ref["detected_mask"])
        sims.append({"cell_line": ref["cell_line"], "dataset_id": ref["dataset_id"], "context": ref["context"], **sim})
    sim_df = pd.DataFrame(sims)

    baseline = baseline_calibration(refs)
    markers = marker_table(query_cpm, query_mask, axis, sym2ens, refs)
    cnv = cnv_proxy(query_cpm, query_mask, refs, axis)

    lines = [f"# Context identification: `{control_h5ad.name}`\n"]
    lines.append(f"Query: {n_cells} control cells, mapped onto the {len(axis.ensembl_ids)}-gene canonical axis "
                 f"({query_mask.sum()} genes resolved).\n")

    lines.append("## Same-line/different-assay baseline (K562: replogle vs jiang)\n")
    if baseline:
        for p in baseline:
            lines.append(f"- {p['pair']}: pearson_log1p={p['pearson_log1p']:.4f}, spearman={p['spearman']:.4f}, "
                          f"cosine_qnorm={p['cosine_qnorm']:.4f} (n_genes={p['n_genes']})")
    else:
        lines.append("- K562 not present in >=2 datasets, could not compute baseline.")
    lines.append("\n**Read the top-10 tables below relative to this baseline, not against 1.0.**\n")

    for method, col in [("Pearson (log1p CPM)", "pearson_log1p"), ("Spearman (rank)", "spearman"),
                        ("Cosine (quantile-normalized)", "cosine_qnorm")]:
        lines.append(f"## Top 10 by {method}\n")
        top = sim_df.sort_values(col, ascending=False).head(10)
        lines.append("| cell_line | dataset | context | " + method + " | n_genes |")
        lines.append("|---|---|---|---|---|")
        for _, r in top.iterrows():
            lines.append(f"| {r['cell_line']} | {r['dataset_id']} | {r['context']} | {r[col]:.4f} | {r['n_genes']} |")
        lines.append("")

    lines.append("## Marker panels (query CPM vs every reference line)\n")
    lines.append(markers.to_csv(index=False, float_format="%.3f"))
    lines.append("")

    if len(cnv):
        lines.append("## CNV proxy: chromosome-median log2(CPM / pooled-reference-mean-CPM)\n")
        lines.append("**Not single-cell inferCNV** -- a bulk moving-statistic dosage proxy only, using "
                      "gene positions from Ensembl GRCh38 BioMart. Watch chromosomes noted below for known "
                      "line-specific signatures:\n")
        for label, chroms in CNV_WATCH.items():
            lines.append(f"- {label}: chromosome(s) {chroms or '(none specific -- expect a flat, unremarkable profile)'}")
        lines.append("")
        lines.append(cnv.to_csv(index=False, float_format="%.3f"))
        lines.append("")

    lines.append("## CCLE (~1,400 lines) cross-reference\n")
    lines.append("Not attempted in this run pass -- see accompanying session notes for whether this was "
                 "obtained separately. If unavailable, judgment below is based on the in-house 12 lines only.\n")

    lines.append("## Official-target coverage per candidate cell line\n")
    lines.append("| cell_line | covered_of_300 |")
    lines.append("|---|---|")
    for cl in sorted(refs["cell_line"].unique()):
        n_cov, n_total = official_target_coverage(cl)
        lines.append(f"| {cl} | {n_cov}/{n_total} |")
    lines.append("")

    lines.append("## Judgment\n")
    lines.append("(fill in after reviewing the tables above -- top candidate per method, marker panel "
                 "agreement/disagreement, CNV consistency, and the same-line baseline for calibration)\n")

    out_path.write_text("\n".join(lines))
    print(f"written {out_path}")


if __name__ == "__main__":
    main()
