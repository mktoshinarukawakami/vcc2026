"""Extract + QC the Nadig et al. 2025 K562-GenomeWide DE summary statistics (figshare 29498366).

Inputs (downloaded with md5 check by scripts/download.py, see configs/datasets.yaml nadig_de_summary):
  data/raw/nadig_de/K562GenomeWide_Log2FoldChange.csv.gz
  data/raw/nadig_de/K562GenomeWide_lfcSE.csv.gz
Each: rows = measured genes (Ensembl id), columns = perturbed gene symbol; DESeq2-on-pseudobulk estimates
(authors' TRADEtools docs). LFC and SE are kept as PAIRS from the same estimator -- nothing here mixes them
with our own delta.

Outputs:
  data/interim/nadig_de/k562gw_lfc.parquet, k562gw_se.parquet  (float32, wide, + gene_ens column)
  reports/nadig_k562gw_qc.md

QC: dimensions and IDs, row/column agreement between the two files, mapping onto the 18,533 official axis,
panel-target overlap, missingness (pattern, LFC-NA vs SE-NA agreement), SE and z distributions, the CRISPRi
knockdown check (target's own gene should be strongly negative), and per-target agreement with our current
production K562 delta (GWPS-bulk reconstruction, pc=1e5) on shared genes (raw and across-target-centered
cosine).

CLI: .venv-ce/bin/python3 scripts/nadig_k562gw_extract.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
RAW = REPO / "data" / "raw" / "nadig_de"
OUTD = REPO / "data" / "interim" / "nadig_de"
REPORT = REPO / "reports" / "nadig_k562gw_qc.md"
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"


def read_matrix(path: Path):
    t0 = time.time()
    with open(path, "rb") as f:
        import gzip
        header = gzip.GzipFile(fileobj=f).readline().decode().rstrip("\n").split(",")
    names = ["gene_ens"] + [h.strip('"') for h in header[1:]]
    types = {n: pa.float32() for n in names[1:]}
    types["gene_ens"] = pa.string()
    tb = pacsv.read_csv(path, read_options=pacsv.ReadOptions(column_names=names, skip_rows=1, block_size=1 << 26),
                        convert_options=pacsv.ConvertOptions(column_types=types, null_values=["NA", ""],
                                                             strings_can_be_null=False))
    print(f"read {path.name}: {tb.num_rows} x {tb.num_columns - 1} in {time.time() - t0:.0f}s", flush=True)
    return tb


def to_numpy(tb, cols):
    return np.column_stack([tb.column(c).to_numpy(zero_copy_only=False).astype(np.float32) for c in cols])


def cos(a, b):
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))


def main():
    L = ["# Nadig et al. 2025 K562-GenomeWide DE summary statistics: extraction + QC\n",
         "Source: figshare 10.6084/m9.figshare.29498366 (CC BY 4.0), files 56075999 (Log2FoldChange) and "
         "56075993 (lfcSE), md5-verified on download. Estimator: DESeq2 on pseudobulk (authors' TRADEtools "
         "vignette: example objects are `results_pseudobulk` DESeq2 outputs; SE calibration checked by the "
         "authors with a non-parametric bootstrap). Pseudobulk unit, covariates, gene filtering and whether LFC "
         "shrinkage was applied are in the paper's Methods (paywalled; not confirmed here).\n"]
    lfc_tb = read_matrix(RAW / "K562GenomeWide_Log2FoldChange.csv.gz")
    se_tb = read_matrix(RAW / "K562GenomeWide_lfcSE.csv.gz")
    assert lfc_tb.column_names == se_tb.column_names, "LFC/SE column order differs"
    rows = lfc_tb.column("gene_ens").to_pylist()
    assert rows == se_tb.column("gene_ens").to_pylist(), "LFC/SE row order differs"
    perts = lfc_tb.column_names[1:]
    OUTD.mkdir(parents=True, exist_ok=True)
    pq.write_table(lfc_tb, OUTD / "k562gw_lfc.parquet")
    pq.write_table(se_tb, OUTD / "k562gw_se.parquet")
    sz = sum((OUTD / n).stat().st_size for n in ("k562gw_lfc.parquet", "k562gw_se.parquet")) / 2**20

    ens_ok = sum(r.startswith("ENSG") for r in rows)
    versioned = sum("." in r for r in rows)
    L += ["## 1. Dimensions and IDs\n",
          f"- {len(rows)} measured genes x {len(perts)} perturbations; LFC and SE files have identical row and "
          f"column order (asserted).",
          f"- Row IDs: {ens_ok}/{len(rows)} start with ENSG, {versioned} carry a version suffix, "
          f"{len(rows) - len(set(rows))} duplicates. Columns: gene symbols, {len(perts) - len(set(perts))} duplicates.",
          f"- Stored as float32 parquet in data/interim/nadig_de/ ({sz:.0f} MB for the pair); raw gz 1.27 GB.\n"]

    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    sym2ens = load_symbol_to_ensembl_reference()
    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    panel = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
    off_ens = {sym2ens.get(g) for g in genes} - {None}
    rowset = set(r.split(".")[0] for r in rows)
    in_off = len(rowset & off_ens)
    ov = [p for p in panel if p in set(perts)]
    L += ["## 2. Overlap\n",
          f"- Measured genes on the official 18,533 axis (via symbol->Ensembl): {in_off}/{len(off_ens)} "
          f"({in_off / max(len(off_ens), 1):.1%}); the remaining official genes have no estimate (must be masked, "
          f"not zero-filled -- CLAUDE.md R2).",
          f"- Panel targets with a perturbation column: {len(ov)}/300. Missing: "
          + ", ".join(p for p in panel if p not in set(perts)) + "\n"]

    lfc = to_numpy(lfc_tb, perts)
    se = to_numpy(se_tb, perts)
    del lfc_tb, se_tb
    na_l, na_s = np.isnan(lfc), np.isnan(se)
    per_pert_na = na_l.mean(axis=0)
    all_na_rows = int(na_l.all(axis=1).sum())
    L += ["## 3. Missingness\n",
          f"- LFC NA: {na_l.mean():.4%} of entries; SE NA: {na_s.mean():.4%}; LFC-NA and SE-NA coincide in "
          f"{(na_l == na_s).mean():.4%} of entries.",
          f"- Per perturbation NA fraction: median {np.median(per_pert_na):.4f}, p90 {np.percentile(per_pert_na, 90):.4f}, "
          f"max {per_pert_na.max():.4f}; perturbations with >10% NA: {(per_pert_na > 0.1).sum()}.",
          f"- Genes NA in every perturbation: {all_na_rows}.\n"]

    ok = ~(na_l | na_s) & (se > 0)
    z = np.where(ok, lfc / np.where(ok, se, 1), np.nan)
    L += ["## 4. SE and z\n",
          f"- SE: median {np.nanmedian(se):.3f}, p10 {np.nanpercentile(se, 10):.3f}, p90 {np.nanpercentile(se, 90):.3f}, "
          f"p99 {np.nanpercentile(se, 99):.3f}; SE<=0: {int((se <= 0).sum())}.",
          f"- |z|>3 among valid entries: {np.nanmean(np.abs(z) > 3):.4f} (null expectation 0.0027); "
          f"|z|>5: {np.nanmean(np.abs(z) > 5):.5f}.",
          f"- |LFC| p99 {np.nanpercentile(np.abs(lfc), 99):.3f}, max {np.nanmax(np.abs(lfc)):.2f}.\n"]

    rpos = {r.split(".")[0]: i for i, r in enumerate(rows)}
    ppos = {p: j for j, p in enumerate(perts)}
    kd = []
    for p in ov:
        e = sym2ens.get(p)
        i = rpos.get(e) if e else None
        if i is not None and ok[i, ppos[p]]:
            kd.append((p, float(lfc[i, ppos[p]]), float(z[i, ppos[p]])))
    kd = pd.DataFrame(kd, columns=["target", "self_lfc", "self_z"])
    L += ["## 5. CRISPRi knockdown check (target's own gene, panel targets)\n",
          f"- Own gene measured for {len(kd)}/{len(ov)} panel targets. Self LFC median {kd.self_lfc.median():.3f} "
          f"(p10 {kd.self_lfc.quantile(.1):.3f}, p90 {kd.self_lfc.quantile(.9):.3f}); self z median "
          f"{kd.self_z.median():.1f}; self LFC < 0 for {(kd.self_lfc < 0).mean():.1%}; < -0.5 for "
          f"{(kd.self_lfc < -0.5).mean():.1%}. **{'PASS' if kd.self_lfc.median() < -0.5 else 'CHECK'}** "
          "(CLAUDE.md R3: median must be strongly negative).\n"]

    # comparison with the current production K562 delta (GWPS-bulk reconstruction, pc=1e5)
    from renderer_transfer_backbone_gwps import load_gwps_bulk_k562
    from vcc2026.harmonize.genes import resolve_active_axis
    axis = resolve_active_axis()
    canon = list(axis.ensembl_ids)
    shared_genes = [g for g in canon if g in rpos]
    ens_targets = [sym2ens.get(p) for p in ov]
    ours = load_gwps_bulk_k562([e for e in ens_targets if e], canon, {g: i for i, g in enumerate(canon)},
                               pseudo_count=1e5)
    cpos = {g: i for i, g in enumerate(canon)}
    gi_c = np.array([cpos[g] for g in shared_genes])
    gi_n = np.array([rpos[g] for g in shared_genes])
    pairs, A, Bm = [], [], []
    for p, e in zip(ov, ens_targets):
        if e is None or e not in ours:
            continue
        a = np.asarray(ours[e], dtype=np.float64)[gi_c]
        b = lfc[gi_n, ppos[p]].astype(np.float64)
        m = np.isfinite(b)
        if e in cpos and cpos[e] in set(gi_c):  # drop the target's own gene (dominates both vectors)
            m &= gi_c != cpos[e]
        pairs.append(p)
        A.append(np.where(m, a, 0.0))
        Bm.append(np.where(m, b, 0.0))
    A, Bm = np.array(A), np.array(Bm)
    raw_cos = np.array([cos(a, b) for a, b in zip(A, Bm)])
    Ac, Bc = A - A.mean(axis=0), Bm - Bm.mean(axis=0)
    cen_cos = np.array([cos(a, b) for a, b in zip(Ac, Bc)])
    nA, nB = np.linalg.norm(A, axis=1), np.linalg.norm(Bm, axis=1)
    rho = pd.Series(nA).rank().corr(pd.Series(nB).rank())
    L += ["## 6. Agreement with our current K562 delta (production loader, pc=1e5)\n",
          f"- {len(pairs)} panel targets in both; {len(shared_genes)} shared genes (own gene excluded per target).",
          f"- Per-target cosine: raw median {np.median(raw_cos):.3f} (p10 {np.percentile(raw_cos, 10):.3f}, "
          f"p90 {np.percentile(raw_cos, 90):.3f}); across-target-centered median {np.median(cen_cos):.3f} "
          f"(p10 {np.percentile(cen_cos, 10):.3f}, p90 {np.percentile(cen_cos, 90):.3f}).",
          f"- Spearman of per-target vector norms (ours vs Nadig LFC): {rho:.3f}.",
          "- Same underlying screen (Replogle 2022 GW), different estimators: this measures how much our "
          "bulk-file reconstruction agrees with a DESeq2 estimate of the same thing; it is not an independent "
          "replicate.\n"]
    REPORT.write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
