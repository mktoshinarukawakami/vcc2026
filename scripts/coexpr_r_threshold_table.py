"""|r| threshold table (2026-08-28), per user instruction -- finds a
threshold that keeps combo (orion-coexpr agree) sign accuracy >=80% while
the resulting tier has >=500 genes/perturbation (93.6% at ~100 genes/pert
does not move the metrics; need both accuracy AND coverage).

Thresholds: >0.03/0.05/0.075/0.10/0.15/0.20. For each: coexpr-alone
accuracy, combo (agree) accuracy, and genes/perturbation for BOTH the
coexpr-alone population and the combo population, computed over ALL genes
(production-relevant count, not just the real-significant eval subset).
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

REPORT_PATH = REPO_ROOT / "reports" / "coexpr_r_threshold_table.md"
THRESHOLDS = [0.03, 0.05, 0.075, 0.10, 0.15, 0.20]


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    lines = ["# |r| threshold table: accuracy vs coverage (genes/perturbation)\n"]
    lines.append("Goal: find a threshold with combo accuracy >=80% AND >=500 genes/perturbation "
                 "(coverage over ALL genes, production-relevant, not just the real-significant "
                 "eval subset).\n")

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
        local_to_axis = np.array([gene_pos.get(g, -1) for g in genes])
        valid_local = local_to_axis >= 0

        # accuracy: evaluated on the real-significant subset (needs ground truth)
        eval_rows = []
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
            eval_rows.append((abs(r_val), orion_sign, coexpr_sign, real_sign))
        edf = pd.DataFrame(eval_rows, columns=["abs_r", "orion_sign", "coexpr_sign", "real_sign"])

        # coverage: over ALL genes (production-relevant), no ground truth needed
        coexpr_counts, combo_counts = [], []
        for t in targets:
            rarr = r_rows.get(t)
            darr = delta.get(t)
            if rarr is None or darr is None:
                continue
            orion_sign_full = np.zeros(len(genes))
            orion_sign_full[valid_local] = np.sign(darr[local_to_axis[valid_local]])
            coexpr_sign_full = -np.sign(rarr)
            local_self = local_gene_pos.get(t)
            for thr in THRESHOLDS:
                r_mask = np.abs(rarr) >= thr
                if local_self is not None:
                    r_mask = r_mask.copy()
                    r_mask[local_self] = False
                coexpr_counts.append((thr, int(r_mask.sum())))
                agree_mask = r_mask & (orion_sign_full != 0) & (orion_sign_full == coexpr_sign_full)
                combo_counts.append((thr, int(agree_mask.sum())))
        cc_df = pd.DataFrame(coexpr_counts, columns=["thr", "n"])
        cb_df = pd.DataFrame(combo_counts, columns=["thr", "n"])

        lines.append(f"## {label}\n")
        lines.append("| \\|r\\| threshold | coexpr acc | coexpr genes/pert | combo acc | combo genes/pert |")
        lines.append("|---|---|---|---|---|")
        for thr in THRESHOLDS:
            sel = edf[edf["abs_r"] >= thr]
            ce = sel[sel["coexpr_sign"].notna()]
            ce_acc = float((ce["coexpr_sign"] == ce["real_sign"]).mean()) if len(ce) else float("nan")
            both = sel[sel["orion_sign"].notna() & sel["coexpr_sign"].notna()]
            agree = both[both["orion_sign"] == both["coexpr_sign"]]
            combo_acc = float((agree["orion_sign"] == agree["real_sign"]).mean()) if len(agree) else float("nan")
            ce_genes = cc_df[cc_df["thr"] == thr]["n"].mean()
            combo_genes = cb_df[cb_df["thr"] == thr]["n"].mean()
            flag = " <-- >=80% & >=500" if (combo_acc >= 0.80 and combo_genes >= 500) else ""
            print(f"  >{thr}: coexpr_acc={ce_acc:.4f}, coexpr_genes/pert={ce_genes:.1f}, "
                 f"combo_acc={combo_acc:.4f}, combo_genes/pert={combo_genes:.1f}{flag}")
            lines.append(f"| >{thr} | {ce_acc:.4f} | {ce_genes:.1f} | {combo_acc:.4f} | "
                        f"{combo_genes:.1f}{flag} |")
        lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
