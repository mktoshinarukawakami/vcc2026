"""Detailed |r|-band checks (2026-08-28), per user instruction, on top of
scripts/coexpression_sign_predict.py's already-computed r/orion/real arrays:
finer |r| thresholds (>0.05/0.10/0.15/0.20) with gene counts, and the mean
genes/perturbation for the production-relevant "|r|>0.10 AND orion agree"
tier specifically.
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
from coexpression_sign_predict import compute_target_rows_corr  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "coexpr_r_band_detail.md"
CUM_R = [0.05, 0.10, 0.15, 0.20]


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    lines = ["# |r| band detail: cumulative thresholds + tier1 gene counts\n"]

    for label, de_path, real_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
    ]:
        print(f"=== {label} ===")
        de = pd.read_parquet(de_path)
        sig = de[(de["p_adj"] < 0.05) & (de["target"] != de["feature"])][["target", "feature", "log2_fold_change"]]
        targets = sig["target"].unique().tolist()
        delta, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)
        real = ad.read_h5ad(real_path)
        genes = list(real.var_names)
        local_gene_pos = {g: i for i, g in enumerate(genes)}
        r_rows = compute_target_rows_corr(real, targets, genes)

        rows = []
        for t, g, lfc in sig.itertuples(index=False):
            gi_axis, gi_local = gene_pos.get(g), local_gene_pos.get(g)
            if gi_axis is None or gi_local is None:
                continue
            real_sign = np.sign(lfc)
            if real_sign == 0:
                continue
            darr = delta.get(t)
            orion_v = darr[gi_axis] if darr is not None else 0.0
            orion_sign = np.sign(orion_v) if orion_v != 0.0 else np.nan
            rarr = r_rows.get(t)
            r_val = rarr[gi_local] if rarr is not None else 0.0
            coexpr_sign = -np.sign(r_val) if r_val != 0.0 else np.nan
            rows.append((t, abs(r_val), orion_sign, coexpr_sign, real_sign))
        df = pd.DataFrame(rows, columns=["target", "abs_r", "orion_sign", "coexpr_sign", "real_sign"])

        lines.append(f"## {label}\n")
        lines.append("### Cumulative |r| thresholds\n")
        lines.append("| \\|r\\| threshold | n coexpr | coexpr acc | n combo (agree) | combo acc |")
        lines.append("|---|---|---|---|---|")
        for thr in CUM_R:
            sel = df[df["abs_r"] >= thr]
            ce = sel[sel["coexpr_sign"].notna()]
            ce_acc = float((ce["coexpr_sign"] == ce["real_sign"]).mean()) if len(ce) else float("nan")
            both = sel[sel["orion_sign"].notna() & sel["coexpr_sign"].notna()]
            agree = both[both["orion_sign"] == both["coexpr_sign"]]
            combo_acc = float((agree["orion_sign"] == agree["real_sign"]).mean()) if len(agree) else float("nan")
            print(f"  >{thr}: n_coexpr={len(ce)} acc={ce_acc:.4f}, n_combo={len(agree)} acc={combo_acc:.4f}")
            lines.append(f"| >{thr} | {len(ce)} | {ce_acc:.4f} | {len(agree)} | {combo_acc:.4f} |")
        lines.append("")

        # tier1 = |r|>0.10 AND orion-coexpr agree, computed over ALL genes (not just the
        # real-significant evaluation subset) -- this is the actual production-relevant count.
        local_to_axis = np.array([gene_pos.get(g, -1) for g in genes])
        valid_local = local_to_axis >= 0
        tier1_counts = []
        for t in targets:
            rarr = r_rows.get(t)
            darr = delta.get(t)
            if rarr is None or darr is None:
                continue
            r_mask = np.abs(rarr) >= 0.10
            orion_sign_full = np.zeros(len(genes))
            orion_sign_full[valid_local] = np.sign(darr[local_to_axis[valid_local]])
            coexpr_sign_full = -np.sign(rarr)
            agree_mask = r_mask & (orion_sign_full != 0) & (orion_sign_full == coexpr_sign_full)
            local_self = local_gene_pos.get(t)
            if local_self is not None:
                agree_mask[local_self] = False
            tier1_counts.append(int(agree_mask.sum()))
        mean_genes_full = float(np.mean(tier1_counts)) if tier1_counts else float("nan")
        print(f"  tier1 (|r|>0.10 & agree), ALL genes: mean genes/perturbation={mean_genes_full:.1f} "
             f"(over {len(tier1_counts)} targets, out of {len(genes)} genes)")
        lines.append(f"**Tier1 (\\|r\\|>0.10 AND orion-coexpr agree), computed over ALL "
                     f"{len(genes)} genes (production-relevant count): mean genes/perturbation = "
                     f"{mean_genes_full:.1f}** (over {len(tier1_counts)} targets)\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
