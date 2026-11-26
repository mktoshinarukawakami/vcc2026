"""Control-only co-expression sign prediction (2026-08-28), per explicit
user instruction: orion's |z| (computed from PERTURBATION data) cannot be
used in production -- A/B/C's perturbed cells are never given to us, only
control cells are. This reframes perturbation data as TRAINING/VALIDATION
signal only; the actual production-usable INPUT is restricted to the
recipient line's own CONTROL profile, which IS available for every context
(18,400 control cells/context per manifest.json; here validated on the
eval panels' smaller 3,000-cell NTC subsample).

Method: for each target t and gene g, compute r(t,g) = Pearson correlation
of t's and g's log1p(CPM) expression ACROSS the recipient's OWN control
cells (natural cell-to-cell covariation, no perturbation data used at all).
Since CRISPRi always sends t DOWN: r(t,g)>0 (co-vary together) -> predict g
also goes DOWN; r(t,g)<0 (inverse) -> predict g goes UP. I.e.
predicted_sign(g) = -sign(r(t,g)).

Evaluated against real Jurkat/RPE-1 significant genes, same methodology as
the rest of this investigation (real_sign = sign(real log2fc), restricted
to p_adj<0.05, target != gene). Compares: orion delta (current) vs
co-expression (new) vs 2-source-agreement combination, broken down by
orion's own |z| band AND by |r| magnitude band.

Only computes correlation ROWS for the targets actually needed (184/185
eval-panel targets), not the full gene x gene matrix, per user's compute-
cost note.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import anndata as ad  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "coexpression_sign_predict.md"
Z_BINS = [(0, 1), (1, 2), (2, 3), (3, np.inf)]
Z_LABELS = ["<1", "1-2", "2-3", ">3"]
R_BINS = [(0, 0.02), (0.02, 0.05), (0.05, 0.10), (0.10, np.inf)]
R_LABELS = ["<0.02", "0.02-0.05", "0.05-0.10", ">0.10"]


def compute_target_rows_corr(real: ad.AnnData, targets: list[str], genes: list[str]) -> dict[str, np.ndarray]:
    """r(t, :) for each target t, across NTC cells only. log1p(CPM) normalized."""
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    total = ntc_X.sum(axis=1, keepdims=True)
    cpm = ntc_X / np.maximum(total, 1.0) * 1e6
    logcpm = np.log1p(cpm)  # (n_cells, n_genes)

    # standardize columns once for fast correlation via dot products
    mu = logcpm.mean(axis=0)
    sd = logcpm.std(axis=0)
    sd_safe = np.where(sd > 0, sd, 1.0)
    Z = (logcpm - mu) / sd_safe  # (n_cells, n_genes), zero std -> z=0 col

    n_cells = logcpm.shape[0]
    r_rows: dict[str, np.ndarray] = {}
    for t in targets:
        gi = gene_pos.get(t)
        if gi is None or sd[gi] == 0:
            continue
        r = (Z[:, gi:gi + 1] * Z).sum(axis=0) / n_cells  # Pearson r, target vs all genes
        r_rows[t] = r
    return r_rows


def evaluate(de_path: Path, real_path: Path, axis, gene_pos) -> pd.DataFrame:
    de = pd.read_parquet(de_path)
    sig = de[(de["p_adj"] < 0.05) & (de["target"] != de["feature"])][["target", "feature", "log2_fold_change"]]
    targets = sig["target"].unique().tolist()

    # delta/z are computed on the FULL canonical axis; real.h5ad's genes are a
    # subset/reordering of it -- keep two separate position maps.
    delta, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)
    real = ad.read_h5ad(real_path)
    genes = list(real.var_names)  # real.h5ad's own (smaller) gene axis
    local_gene_pos = {g: i for i, g in enumerate(genes)}
    r_rows = compute_target_rows_corr(real, targets, genes)

    rows = []
    for t, g, lfc in sig.itertuples(index=False):
        gi_axis = gene_pos.get(g)  # position on the full canonical axis (for delta/z)
        gi_local = local_gene_pos.get(g)  # position on real.h5ad's axis (for r_rows)
        if gi_axis is None or gi_local is None:
            continue
        real_sign = np.sign(lfc)
        if real_sign == 0:
            continue

        darr, zarr = delta.get(t), z.get(t)
        orion_v = darr[gi_axis] if darr is not None else 0.0
        orion_z = abs(zarr[gi_axis]) if zarr is not None else 0.0
        orion_sign = np.sign(orion_v) if orion_v != 0.0 else np.nan

        rarr = r_rows.get(t)
        r_val = rarr[gi_local] if rarr is not None else 0.0
        coexpr_sign = -np.sign(r_val) if r_val != 0.0 else np.nan

        rows.append((orion_sign, orion_z, coexpr_sign, abs(r_val), real_sign))

    return pd.DataFrame(rows, columns=["orion_sign", "orion_z", "coexpr_sign", "abs_r", "real_sign"])


def band_report(df: pd.DataFrame, col: str, bins, labels) -> list[dict]:
    out = []
    for (lo, hi), lbl in zip(bins, labels):
        sel = df[(df[col] >= lo) & (df[col] < hi)]
        row = {"band": lbl, "n": len(sel)}
        for name, sign_col in [("orion", "orion_sign"), ("coexpr", "coexpr_sign")]:
            valid = sel[sel[sign_col].notna()]
            row[f"{name}_acc"] = float((valid[sign_col] == valid["real_sign"]).mean()) if len(valid) else float("nan")
            row[f"{name}_n"] = len(valid)
        both = sel[sel["orion_sign"].notna() & sel["coexpr_sign"].notna()]
        agree = both[both["orion_sign"] == both["coexpr_sign"]]
        row["combo_n"] = len(agree)
        row["combo_acc"] = float((agree["orion_sign"] == agree["real_sign"]).mean()) if len(agree) else float("nan")
        out.append(row)
    return out


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    lines = ["# Control-only co-expression sign prediction vs orion delta\n"]
    lines.append("predicted_sign(g) = -sign(r(target, g)) where r is Pearson correlation across "
                 "the recipient's OWN control (NTC) cells, log1p(CPM). No perturbation data used "
                 "for this signal -- production-usable for contexts A-F.\n")

    all_dfs = {}
    for label, de_path, real_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
    ]:
        print(f"=== {label} ===")
        df = evaluate(de_path, real_path, axis, gene_pos)
        all_dfs[label] = df
        print(f"  {len(df)} real-significant pairs")

        overall_orion = df[df["orion_sign"].notna()]
        overall_coexpr = df[df["coexpr_sign"].notna()]
        both = df[df["orion_sign"].notna() & df["coexpr_sign"].notna()]
        agree = both[both["orion_sign"] == both["coexpr_sign"]]
        print(f"  OVERALL: orion_acc={float((overall_orion['orion_sign']==overall_orion['real_sign']).mean()):.4f} "
             f"(n={len(overall_orion)}), coexpr_acc={float((overall_coexpr['coexpr_sign']==overall_coexpr['real_sign']).mean()):.4f} "
             f"(n={len(overall_coexpr)}), combo_acc={float((agree['orion_sign']==agree['real_sign']).mean()) if len(agree) else float('nan'):.4f} (n={len(agree)})")

        lines.append(f"## {label} ({len(df)} real-significant pairs)\n")
        lines.append(f"- OVERALL orion: acc={float((overall_orion['orion_sign']==overall_orion['real_sign']).mean()):.4f}, n={len(overall_orion)}")
        lines.append(f"- OVERALL coexpr: acc={float((overall_coexpr['coexpr_sign']==overall_coexpr['real_sign']).mean()):.4f}, n={len(overall_coexpr)}")
        lines.append(f"- OVERALL combo (agree): acc={float((agree['orion_sign']==agree['real_sign']).mean()) if len(agree) else float('nan'):.4f}, n={len(agree)}\n")

        lines.append("### By orion |z| band\n")
        lines.append("| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |")
        lines.append("|---|---|---|---|---|")
        for row in band_report(df, "orion_z", Z_BINS, Z_LABELS):
            lines.append(f"| {row['band']} | {row['n']} | {row['orion_acc']:.4f} ({row['orion_n']}) | "
                         f"{row['coexpr_acc']:.4f} ({row['coexpr_n']}) | {row['combo_acc']:.4f} ({row['combo_n']}) |")
        lines.append("")

        lines.append("### By |r| (co-expression strength) band\n")
        lines.append("| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |")
        lines.append("|---|---|---|---|---|")
        for row in band_report(df, "abs_r", R_BINS, R_LABELS):
            lines.append(f"| {row['band']} | {row['n']} | {row['orion_acc']:.4f} ({row['orion_n']}) | "
                         f"{row['coexpr_acc']:.4f} ({row['coexpr_n']}) | {row['combo_acc']:.4f} ({row['combo_n']}) |")
        lines.append("")

        # KEY: |z|<1 band specifically
        low_z = df[df["orion_z"] < 1]
        low_z_coexpr = low_z[low_z["coexpr_sign"].notna()]
        low_z_acc = float((low_z_coexpr["coexpr_sign"] == low_z_coexpr["real_sign"]).mean()) if len(low_z_coexpr) else float("nan")
        low_z_orion = low_z[low_z["orion_sign"].notna()]
        low_z_orion_acc = float((low_z_orion["orion_sign"] == low_z_orion["real_sign"]).mean()) if len(low_z_orion) else float("nan")
        lines.append(f"**KEY: |z|<1 band -- orion={low_z_orion_acc:.4f} (n={len(low_z_orion)}) vs "
                     f"coexpr={low_z_acc:.4f} (n={len(low_z_coexpr)})**\n")
        print(f"  KEY |z|<1: orion={low_z_orion_acc:.4f} vs coexpr={low_z_acc:.4f}")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    for label, df in all_dfs.items():
        df.to_csv(REPO_ROOT / "reports" / f"coexpression_sign_predict_{label}.csv", index=False)
    print(f"\nwritten {REPORT_PATH}")


if __name__ == "__main__":
    main()
