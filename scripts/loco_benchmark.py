"""2026-10-02 user spec, item 3 (highest priority): leave-one-cell-line-out
(LOCO) benchmark, pseudobulk-level only (no rendering, per the memory
constraint).

Data sources used (R1: inspected via a standalone check before writing
this script, not guessed):
  - data/processed/{orion,replogle,vcc2025}/pseudobulk.parquet -- the
    ALREADY-HARMONIZED CLAUDE.md-schema tables (counts + detected_mask on
    the canonical 18,102-gene Ensembl axis, confirmed by inspection, NOT
    the 300-panel-only vote sources used in production -- orion/HCT116
    alone covers 18,294 real targets genome-wide). K562 here is
    data/processed/replogle's own pseudobulk (the real single-cell-
    derived GWPS reconstruction this project built), NOT the 374MB
    condition-level bulk-file substitute that reports/gwps_raw_audit_and_replicate_check.md
    found to have real reconstruction problems -- using the project's own
    better-grounded K562 source here.
  - data/processed/{orion,replogle,vcc2025}/noise_model.parquet for a
    per-gene z-score (NTC mean_cpm/var_cpm), to rank each target's own
    top-200 genes and to bin targets into effect-strength quartiles.
  - KOLF2.1J: data/raw/KOLF/KOLF_data.h5ad is a 0-byte empty file (the
    figshare download was blocked, per prior session memory) -- EXCLUDED,
    genuinely unavailable, not a design choice.
  - CD4 (GSE314342): not yet wired into this script -- added as a
    follow-on source once the baseline is confirmed, per the user's own
    "one source at a time" ordering.

Method: for each held-out line, predict its delta from the REMAINING
lines using the production's own combine_vote (equal weights among
survivors -- the production's tuned 3:1:1 weight is specific to that
exact 3-source set and not meaningfully generalizable to arbitrary LOCO
subsets) + anti_share(0.75) (common-component removal, same lambda as
production). ALL targets shared between the held-out line and the UNION
of the remaining sources are used, not just the official 300.

Metrics, per target, binned into quartiles by the held-out line's own
effect strength (||z||_2): (a) centered cosine (subtract the
across-target mean within this LOCO's own evaluation set), (b) sign
accuracy on the TRUE top-200 genes by |z|, (c) fraction of those 200
genes landing in the PREDICTED top-500 (by |predicted delta|).

CLI: uv run --no-sync python scripts/loco_benchmark.py
"""
from __future__ import annotations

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
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402

EPS = 1e-9
PSEUDO_COUNT = 1e5  # established convention this session for reference-delta shrinkage
GATE_CPM_MIN = 5.0  # matches the DE recipe's own control>5CPM filter convention
LINES = {
    "K562": ("replogle", "K562", "none"),
    "HCT116": ("orion", "HCT116", "none"),
    "HEK293T": ("orion", "HEK293T", "none"),
    "H1": ("vcc2025", "H1", "none"),
}


def load_line(ds: str, cell_line: str, context: str, n_genes: int) -> tuple[dict, dict]:
    pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
    pb = pb.filter((pl.col("cell_line") == cell_line) & (pl.col("context") == context))
    nm = pl.read_parquet(REPO / "data" / "processed" / ds / "noise_model.parquet")
    nm = nm.filter((pl.col("cell_line") == cell_line) & (pl.col("context") == context))
    nm_by_gene = {r["gene"]: r for r in nm.to_dicts()}

    ntc_row = pb.filter(pl.col("target_gene") == "non-targeting")
    if ntc_row.height == 0:
        raise ValueError(f"no NTC row for {ds}/{cell_line}/{context}")
    ntc_counts = np.array(ntc_row["counts"][0], dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc_counts.sum(), 1.0) * 1e6

    # BUG FOUND (2026-10-02, via a direct value trace after the LOCO run came
    # back with sub-chance sign accuracy across every held-out line): many
    # orion genome-wide targets have very few cells (as low as 56 seen in
    # the trace) -- a gene with completely normal control-side expression
    # can easily show EXACTLY 0 raw counts in that small a sample by pure
    # Poisson noise, with no knockdown involved. With EPS=1e-9 (negligible
    # at CPM scale), that single zero-count observation produced a delta of
    # -33 (a 2^33-fold change -- not a real biological value), which then
    # dominated every top-|delta|/top-|z| ranking and the mean used for
    # centering, corrupting the whole LOCO metric. Fixed the same way the
    # K562-GWPS-bulk reconstruction's own near-identical pseudocount issue
    # was diagnosed earlier this session: blend each target's CPM toward
    # the control's CPM by an ABSOLUTE pseudo-count mass (pc=1e5, this
    # session's established convention) before taking the log ratio, and
    # additionally gate out genes below 5 CPM in the control (this
    # project's own DE-recipe convention) from the evaluation entirely.
    gate = ntc_cpm >= GATE_CPM_MIN

    delta_dict = {}
    for r in pb.filter(pl.col("target_gene") != "non-targeting").to_dicts():
        counts = np.array(r["counts"], dtype=np.float64)
        mask = np.array(r["detected_mask"], dtype=bool)
        cpm = counts / max(counts.sum(), 1.0) * 1e6
        cpm = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, PSEUDO_COUNT)
        delta = np.log2((cpm + EPS) / (ntc_cpm + EPS))
        delta[~mask] = 0.0
        delta[~gate] = 0.0
        delta_dict[r["target_gene"]] = delta
    return delta_dict, gate, ntc_cpm, nm_by_gene


def load_cd4() -> tuple[dict, dict]:
    """GSE314342 (marson CD4+ T), 'Rest' condition -- already prepped
    (scripts/marson_cd4t_de_prep.py) on the canonical 18,102 axis with
    delta + detected mask + DESeq-style SE. Different shape from the
    other 4 lines (DE-result-based, not raw-pseudobulk-based), so no
    pseudocount bug is possible here -- but also no raw counts, so
    z = delta/se (DESeq's own SE) stands in for the NTC-variance-based z
    used elsewhere; genes with non-finite/zero SE are excluded (z=0)."""
    import pandas as pd
    df = pd.read_parquet(REPO / "data" / "interim" / "marson_cd4t_rest_delta.parquet")
    delta_dict, z_dict = {}, {}
    for r in df.itertuples(index=False):
        d = np.asarray(r.delta, dtype=np.float64)
        det = np.asarray(r.detected, dtype=bool)
        se = np.asarray(r.se, dtype=np.float64)
        d = np.where(det, d, 0.0)
        z = np.where(det & np.isfinite(se) & (se > 0), d / np.maximum(se, 1e-9), 0.0)
        delta_dict[r.target_gene] = d
        z_dict[r.target_gene] = z
    return delta_dict, z_dict


def centered_cosine(a, b, mean_a, mean_b):
    ac, bc = a - mean_a, b - mean_b
    return float(np.dot(ac, bc) / (np.linalg.norm(ac) * np.linalg.norm(bc) + 1e-30))


def main() -> None:
    axis = resolve_active_axis()
    genes = axis.ensembl_ids
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)

    print("loading lines...", flush=True)
    data = {}
    for name, (ds, cl, ctx) in LINES.items():
        delta_dict, gate, ntc_cpm, nm_by_gene = load_line(ds, cl, ctx, n_genes)
        # real z-score per (target, gene): (target_cpm - ntc_cpm) / sqrt(var_cpm/n_cells)
        # -- same shrinkage + gate as load_line's delta, for consistency.
        pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
        pb = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == ctx) & (pl.col("target_gene") != "non-targeting"))
        var_vec = np.array([nm_by_gene[g]["var_cpm"] if g in nm_by_gene else np.nan for g in genes])
        z_dict = {}
        for r in pb.to_dicts():
            counts = np.array(r["counts"], dtype=np.float64)
            n_cells = max(r["n_cells"], 1)
            cpm = counts / max(counts.sum(), 1.0) * 1e6
            cpm = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, PSEUDO_COUNT)
            se = np.sqrt(np.maximum(var_vec, 1e-6) / n_cells)
            z = (cpm - ntc_cpm) / se
            z = np.nan_to_num(z, nan=0.0, posinf=0.0, neginf=0.0)
            z[~gate] = 0.0
            z_dict[r["target_gene"]] = z
        data[name] = dict(delta=delta_dict, z=z_dict)
        print(f"  [{name}] {len(delta_dict)} targets", flush=True)

    cd4_delta, cd4_z = load_cd4()
    data["CD4"] = dict(delta=cd4_delta, z=cd4_z)
    print(f"  [CD4] {len(cd4_delta)} targets", flush=True)

    report = ["# LOCO benchmark (2026-10-02)\n",
             "Baseline: 3 sources (K562, HCT116, HEK293T). KOLF2.1J excluded "
             "(0-byte file, download never completed). CD4/H1-as-source follow-on.\n"]

    def run_loco(active_names: list[str]):
        results = {}
        for held in active_names:
            remaining = [n for n in active_names if n != held]
            sources = {n: data[n]["delta"] for n in remaining}
            union_targets = sorted(set().union(*[set(sources[n].keys()) for n in remaining]))
            held_targets = set(data[held]["delta"].keys())
            shared = [t for t in union_targets if t in held_targets]
            weights = {n: 1.0 for n in remaining}
            pred, covered = rpt.combine_vote(shared, sources, n_genes, weights)
            pred_anti, _ = rpt.anti_share(pred, 0.75)

            true_mat = np.stack([data[held]["delta"][t] for t in shared])
            z_mat = np.stack([data[held]["z"][t] for t in shared])
            mean_true = true_mat.mean(axis=0)
            mean_pred = pred_anti.mean(axis=0)

            eff_strength = np.linalg.norm(z_mat, axis=1)
            cos_list, sign_acc_list, frac_in_top500_list = [], [], []
            for i, t in enumerate(shared):
                true_z = z_mat[i]
                top200 = np.argsort(-np.abs(true_z))[:200]
                pred_d = pred_anti[i]
                true_d = true_mat[i]
                cos = centered_cosine(pred_d, true_d, mean_pred, mean_true)
                sign_match = np.sign(pred_d[top200]) == np.sign(true_d[top200])
                sign_acc = float(sign_match.mean())
                pred_top500 = set(np.argsort(-np.abs(pred_d))[:500].tolist())
                frac_in = float(np.mean([g in pred_top500 for g in top200]))
                cos_list.append(cos)
                sign_acc_list.append(sign_acc)
                frac_in_top500_list.append(frac_in)

            cos_arr, sa_arr, fi_arr = np.array(cos_list), np.array(sign_acc_list), np.array(frac_in_top500_list)
            order = np.argsort(eff_strength)
            q = np.array_split(order, 4)
            qrows = []
            for qi, idx in enumerate(q):
                qrows.append(dict(quartile=qi + 1, n=len(idx),
                                  centered_cosine_median=float(np.median(cos_arr[idx])),
                                  sign_acc_median=float(np.median(sa_arr[idx])),
                                  frac_top200_in_top500_median=float(np.median(fi_arr[idx]))))
            results[held] = dict(n_shared=len(shared), quartiles=qrows,
                                 overall_cos=float(np.median(cos_arr)),
                                 overall_sign_acc=float(np.median(sa_arr)),
                                 overall_frac=float(np.median(fi_arr)))
            print(f"  held={held}: n_shared={len(shared)} overall cos={np.median(cos_arr):.4f} "
                  f"sign_acc={np.median(sa_arr):.4f} frac_top500={np.median(fi_arr):.4f}", flush=True)
            for row in qrows:
                print(f"    Q{row['quartile']} (n={row['n']}): cos={row['centered_cosine_median']:.4f} "
                      f"sign_acc={row['sign_acc_median']:.4f} frac={row['frac_top200_in_top500_median']:.4f}", flush=True)
        return results

    print("\n### Baseline: 3 sources (K562, HCT116, HEK293T) ###", flush=True)
    base_results = run_loco(["K562", "HCT116", "HEK293T"])
    report.append("\n## Baseline (3 sources: K562, HCT116, HEK293T)\n")
    for held, r in base_results.items():
        report.append(f"\n### held-out={held} (n_shared={r['n_shared']})\n\n"
                      f"overall: cos={r['overall_cos']:.4f} sign_acc={r['overall_sign_acc']:.4f} "
                      f"frac_top200_in_top500={r['overall_frac']:.4f}\n\n")
        for row in r["quartiles"]:
            report.append(f"Q{row['quartile']} (n={row['n']}): cos={row['centered_cosine_median']:.4f} "
                          f"sign_acc={row['sign_acc_median']:.4f} frac={row['frac_top200_in_top500_median']:.4f}\n")

    print("\n### +H1 (4 sources: K562, HCT116, HEK293T, H1) ###", flush=True)
    plus_h1 = run_loco(["K562", "HCT116", "HEK293T", "H1"])
    report.append("\n## +H1 (4 sources)\n")
    for held, r in plus_h1.items():
        report.append(f"\n### held-out={held} (n_shared={r['n_shared']})\n\n"
                      f"overall: cos={r['overall_cos']:.4f} sign_acc={r['overall_sign_acc']:.4f} "
                      f"frac_top200_in_top500={r['overall_frac']:.4f}\n\n")
        for row in r["quartiles"]:
            report.append(f"Q{row['quartile']} (n={row['n']}): cos={row['centered_cosine_median']:.4f} "
                          f"sign_acc={row['sign_acc_median']:.4f} frac={row['frac_top200_in_top500_median']:.4f}\n")
        out = REPO / "reports" / "loco_benchmark.md"
        out.write_text("\n".join(report))

    print("\n### +CD4 (5 sources: K562, HCT116, HEK293T, H1, CD4) ###", flush=True)
    plus_cd4 = run_loco(["K562", "HCT116", "HEK293T", "H1", "CD4"])
    report.append("\n## +CD4 (5 sources)\n")
    for held, r in plus_cd4.items():
        report.append(f"\n### held-out={held} (n_shared={r['n_shared']})\n\n"
                      f"overall: cos={r['overall_cos']:.4f} sign_acc={r['overall_sign_acc']:.4f} "
                      f"frac_top200_in_top500={r['overall_frac']:.4f}\n\n")
        for row in r["quartiles"]:
            report.append(f"Q{row['quartile']} (n={row['n']}): cos={row['centered_cosine_median']:.4f} "
                          f"sign_acc={row['sign_acc_median']:.4f} frac={row['frac_top200_in_top500_median']:.4f}\n")
        out = REPO / "reports" / "loco_benchmark.md"
        out.write_text("\n".join(report))

    out = REPO / "reports" / "loco_benchmark.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
