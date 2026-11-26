"""2026-10-02 user spec: integrate the figshare LINCS L1000 shRNA knockdown
consensus signatures as a 6th LOCO source, now that the perturbagen-ID
hypothesis (integer ID = Entrez Gene ID of the knocked-down target) is
accepted (median self z=-0.88, 67.9% negative -- user explicitly overrode
their own 70% bar, judged this a sufficiently strong biological signal).

Entrez -> our canonical Ensembl axis via NCBI's own gene_info dbXrefs
field (ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz,
already downloaded) -- NOT a symbol-matching step, avoiding the exact bug
class (symbol/Ensembl mismatch) flagged earlier this session. Both the
TARGET (perturbagen) and the OUTPUT (column) axes go through this same
Entrez->Ensembl lookup, with mapped/unmapped/duplicate counts reported
for each, per the user's explicit request to watch for that bug class
again.

Vote integration (user's own words): "sign and magnitude of z" -- same
as existing sources. This source's native values ARE z-scores (no
separate log2fc available), so the z-score vector is used directly as
BOTH the "delta" fed into combine_vote/anti_share AND the "z" used for
quartile-ranking.

Builds TWO versions: measured-only (978 landmark genes) and
measured+imputed (7,467 total, zero elsewhere on the 18,102 canonical
axis) -- then adds each as a 6th source to the existing LOCO benchmark
(on top of the baseline+H1+CD4 config), reporting the same table format.

CLI: uv run --no-sync python scripts/lincs_shrna_integration.py
"""
from __future__ import annotations

import bz2
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from loco_benchmark import load_line, load_cd4, LINES, centered_cosine  # noqa: E402

GENE_INFO = REPO / "data" / "raw" / "lincs" / "Homo_sapiens.gene_info.gz"
CONSENSI = REPO / "data" / "raw" / "lincs" / "consensi-knockdown.tsv.bz2"
GENES_TSV = REPO / "data" / "raw" / "lincs" / "genes.tsv"
HARMONIZOME_CRISPR = REPO / "data" / "raw" / "lincs" / "gene_attribute_matrix_crispr.txt.gz"


def build_entrez_to_ens() -> dict[str, str]:
    entrez2ens: dict[str, str] = {}
    with gzip.open(GENE_INFO, "rt") as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            gid, dbxrefs = parts[1], parts[5]
            for x in dbxrefs.split("|"):
                if x.startswith("Ensembl:"):
                    entrez2ens[gid] = x.split(":", 1)[1]
                    break
    return entrez2ens


def main() -> None:
    axis = resolve_active_axis()
    genes = axis.ensembl_ids
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)

    print("building Entrez->Ensembl map from NCBI gene_info...", flush=True)
    entrez2ens = build_entrez_to_ens()
    print(f"  {len(entrez2ens)} Entrez IDs with an Ensembl dbXref", flush=True)

    status_by_entrez = {}
    with open(GENES_TSV) as f:
        import csv
        for row in csv.DictReader(f, delimiter="\t"):
            status_by_entrez[row["entrez_gene_id"]] = row["status"]

    print("loading consensi-knockdown.tsv.bz2...", flush=True)
    with bz2.open(CONSENSI, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        col_entrez = header[1:]

        col_ens = [entrez2ens.get(e) for e in col_entrez]
        col_axis_pos = [gene_pos.get(e, -1) if e else -1 for e in col_ens]
        col_valid = np.array([p >= 0 for p in col_axis_pos])
        col_measured = np.array([status_by_entrez.get(e) == "measured" for e in col_entrez])
        col_axis_pos_arr = np.array(col_axis_pos)

        n_cols = len(col_entrez)
        n_col_unmapped = int((~col_valid).sum())
        # duplicate: two different output columns landing on the SAME canonical position
        valid_positions = col_axis_pos_arr[col_valid]
        n_col_dup = len(valid_positions) - len(set(valid_positions.tolist()))
        print(f"  output (column) genes: {n_cols} total, {n_cols - n_col_unmapped} mapped to canonical axis, "
              f"{n_col_unmapped} unmapped, {n_col_dup} duplicate-position collisions", flush=True)
        print(f"  of mapped columns: {int(col_measured[col_valid].sum())} measured, "
              f"{int((~col_measured[col_valid]).sum())} imputed", flush=True)

        delta_all: dict[str, np.ndarray] = {}
        delta_measured: dict[str, np.ndarray] = {}
        n_target_unmapped = 0
        n_target_mapped = 0
        target_dup_check: dict[str, int] = {}
        for line in f:
            parts = line.rstrip("\n").split("\t")
            pert_entrez = parts[0]
            t_ens = entrez2ens.get(pert_entrez)
            if t_ens is None:
                n_target_unmapped += 1
                continue
            n_target_mapped += 1
            target_dup_check[t_ens] = target_dup_check.get(t_ens, 0) + 1
            vals = np.array(parts[1:], dtype=np.float64)
            vec_all = np.zeros(n_genes)
            vec_all[col_axis_pos_arr[col_valid]] = vals[col_valid]
            vec_measured = np.zeros(n_genes)
            meas_mask = col_valid & col_measured
            vec_measured[col_axis_pos_arr[meas_mask]] = vals[meas_mask]
            delta_all[t_ens] = vec_all
            delta_measured[t_ens] = vec_measured

    n_target_dup = sum(1 for v in target_dup_check.values() if v > 1)
    print(f"\n  target (perturbagen) genes: {n_target_mapped} mapped, {n_target_unmapped} unmapped "
          f"(no Ensembl dbXref for that Entrez ID), {n_target_dup} Ensembl IDs claimed by >1 row", flush=True)
    print(f"  final LINCS_shRNA source: {len(delta_all)} unique target genes "
          f"(measured-only and +imputed versions share the same target set)", flush=True)

    # panel-300 coverage
    perts_sym = pd.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    sym2ens = load_symbol_to_ensembl_reference()
    panel_ens = set(sym2ens.get(s) for s in perts_sym if sym2ens.get(s))
    lincs_shrna_cov = panel_ens & set(delta_all.keys())
    print(f"\npanel-300 coverage: {len(lincs_shrna_cov)}/300 (LINCS shRNA)", flush=True)

    with gzip.open(HARMONIZOME_CRISPR, "rt") as f:
        h_header = f.readline().rstrip("\n").split("\t")
    h_cols_sym = set(h_header[1:])
    ens2sym = {v: k for k, v in sym2ens.items()}
    harmonizome_cov_ens = set(e for e in panel_ens if ens2sym.get(e) in h_cols_sym)
    overlap = lincs_shrna_cov & harmonizome_cov_ens
    combined = lincs_shrna_cov | harmonizome_cov_ens
    print(f"Harmonizome CRISPR KO coverage (recomputed here): {len(harmonizome_cov_ens)}/300", flush=True)
    print(f"overlap (both LINCS_shRNA AND Harmonizome): {len(overlap)}/300", flush=True)
    print(f"combined coverage (either source): {len(combined)}/300", flush=True)

    # --- add as 6th LOCO source
    print("\nloading other LOCO sources for the extended run...", flush=True)
    data = {}
    for name, (ds, cl, ctx) in LINES.items():
        delta_dict, gate, ntc_cpm, nm_by_gene = load_line(ds, cl, ctx, n_genes)
        pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
        pb = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == ctx) & (pl.col("target_gene") != "non-targeting"))
        var_vec = np.array([nm_by_gene[g]["var_cpm"] if g in nm_by_gene else np.nan for g in genes])
        z_dict = {}
        from pseudocount_shrinkage import shrink_cpm_toward_control
        for r in pb.to_dicts():
            counts = np.array(r["counts"], dtype=np.float64)
            n_cells = max(r["n_cells"], 1)
            cpm = counts / max(counts.sum(), 1.0) * 1e6
            cpm = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, 1e5)
            se = np.sqrt(np.maximum(var_vec, 1e-6) / n_cells)
            z = (cpm - ntc_cpm) / se
            z = np.nan_to_num(z, nan=0.0, posinf=0.0, neginf=0.0)
            z[~gate] = 0.0
            z_dict[r["target_gene"]] = z
        data[name] = dict(delta=delta_dict, z=z_dict)
    cd4_delta, cd4_z = load_cd4()
    data["CD4"] = dict(delta=cd4_delta, z=cd4_z)

    report = ["# LINCS shRNA integration (2026-10-02)\n"]

    def run_loco_with_lincs(lincs_delta: dict, label: str):
        data["LINCS_shRNA"] = dict(delta=lincs_delta, z=lincs_delta)
        active = ["K562", "HCT116", "HEK293T", "H1", "CD4", "LINCS_shRNA"]
        print(f"\n### +LINCS_shRNA ({label}): 6 sources ###", flush=True)
        report.append(f"\n## +LINCS_shRNA ({label}, 6 sources)\n")
        for held in active:
            remaining = [n for n in active if n != held]
            sources = {n: data[n]["delta"] for n in remaining}
            union_targets = sorted(set().union(*[set(sources[n].keys()) for n in remaining]))
            held_targets = set(data[held]["delta"].keys())
            shared = [t for t in union_targets if t in held_targets]
            if not shared:
                print(f"  held={held}: no shared targets, skipping", flush=True)
                continue
            weights = {n: 1.0 for n in remaining}
            pred, covered = rpt.combine_vote(shared, sources, n_genes, weights)
            pred_anti, _ = rpt.anti_share(pred, 0.75)
            true_mat = np.stack([data[held]["delta"][t] for t in shared])
            z_mat = np.stack([data[held]["z"][t] for t in shared])
            mean_true = true_mat.mean(axis=0)
            mean_pred = pred_anti.mean(axis=0)
            eff_strength = np.linalg.norm(z_mat, axis=1)
            cos_list, sa_list, fi_list = [], [], []
            for i in range(len(shared)):
                true_z = z_mat[i]
                top200 = np.argsort(-np.abs(true_z))[:200]
                pred_d, true_d = pred_anti[i], true_mat[i]
                cos_list.append(centered_cosine(pred_d, true_d, mean_pred, mean_true))
                sa_list.append(float((np.sign(pred_d[top200]) == np.sign(true_d[top200])).mean()))
                pred_top500 = set(np.argsort(-np.abs(pred_d))[:500].tolist())
                fi_list.append(float(np.mean([g in pred_top500 for g in top200])))
            cos_arr, sa_arr, fi_arr = np.array(cos_list), np.array(sa_list), np.array(fi_list)
            print(f"  held={held}: n_shared={len(shared)} cos={np.median(cos_arr):.4f} "
                  f"sign_acc={np.median(sa_arr):.4f} frac={np.median(fi_arr):.4f}", flush=True)
            report.append(f"\n### held-out={held} (n_shared={len(shared)})\n\n"
                          f"overall: cos={np.median(cos_arr):.4f} sign_acc={np.median(sa_arr):.4f} "
                          f"frac={np.median(fi_arr):.4f}\n\n")
            order = np.argsort(eff_strength)
            q = np.array_split(order, 4)
            for qi, idx in enumerate(q):
                line = (f"Q{qi+1} (n={len(idx)}): cos={np.median(cos_arr[idx]):.4f} "
                       f"sign_acc={np.median(sa_arr[idx]):.4f} frac={np.median(fi_arr[idx]):.4f}")
                print(f"    {line}", flush=True)
                report.append(line + "\n")
        out = REPO / "reports" / "lincs_shrna_integration.md"
        out.write_text("\n".join(report))

    run_loco_with_lincs(delta_measured, "measured-only, 978 genes")
    run_loco_with_lincs(delta_all, "measured+imputed, 7467 genes")

    report.insert(1, f"\nEntrez->Ensembl map: {len(entrez2ens)} entries.\n"
                     f"Output (column) genes: {n_cols} total, {n_cols - n_col_unmapped} mapped, "
                     f"{n_col_unmapped} unmapped, {n_col_dup} duplicate-position collisions "
                     f"({int(col_measured[col_valid].sum())} measured / {int((~col_measured[col_valid]).sum())} imputed of mapped).\n"
                     f"Target (perturbagen) genes: {n_target_mapped} mapped, {n_target_unmapped} unmapped, "
                     f"{n_target_dup} Ensembl IDs claimed by >1 row.\n"
                     f"Panel-300 coverage: LINCS_shRNA={len(lincs_shrna_cov)}/300, "
                     f"Harmonizome={len(harmonizome_cov_ens)}/300, overlap={len(overlap)}/300, "
                     f"combined={len(combined)}/300.\n")
    out = REPO / "reports" / "lincs_shrna_integration.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
