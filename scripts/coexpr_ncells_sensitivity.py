"""Control-cell-count sensitivity for co-expression sign prediction
(2026-08-28), per user instruction: the 3,000-cell measurement so far is a
subsample; production has ~18,400 control cells/context. Tests whether |r|
estimates (and downstream sign accuracy) stabilize/improve with more cells,
using bigger NTC draws straight from the raw nadig-Jurkat / replogle-RPE1
h5ad files (capped by what's actually available: nadig-Jurkat has 12,013
total NTC cells, replogle-RPE1 has 11,485 -- neither reaches 18,400, so the
largest tested point here is "max available", not literally 18,400).
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import build_column_map, resolve_active_axis  # noqa: E402
from vcc2026.io.h5ad_utils import resolve_column  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "coexpr_ncells_sensitivity.md"
N_LEVELS = [3000, 5000, 10000, None]  # None = max available
SEED = 13579


def load_ntc_pool(h5_path: Path, target_col: str, control_label: str, axis, n_cells: int | None, seed: int):
    with h5py.File(h5_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        cmap = build_column_map(axis, var_gene_id)
        obs_target = resolve_column(h5["obs"], target_col).tolist()
        idx_ntc = [i for i, t in enumerate(obs_target) if t == control_label]
        rng = np.random.default_rng(seed)
        if n_cells is not None and n_cells < len(idx_ntc):
            idx_ntc = list(rng.choice(idx_ntc, size=n_cells, replace=False))
        idx_ntc = np.sort(np.asarray(idx_ntc))
        print(f"    loading {len(idx_ntc)} NTC cells...")
        detected_idx = np.flatnonzero(cmap.detected_mask)
        x = h5["X"]
        dense = np.asarray(x[idx_ntc, :], dtype=np.float64)

    mapped = np.zeros((len(idx_ntc), len(axis.ensembl_ids)), dtype=np.float64)
    valid_src = cmap.col_to_axis >= 0
    mapped[:, cmap.col_to_axis[valid_src]] = dense[:, valid_src]
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    return mapped[:, detected_idx], genes_detected, len(idx_ntc)


def corr_rows(ntc_X: np.ndarray, genes: list[str], targets: list[str]) -> dict[str, np.ndarray]:
    gene_pos = {g: i for i, g in enumerate(genes)}
    total = ntc_X.sum(axis=1, keepdims=True)
    cpm = ntc_X / np.maximum(total, 1.0) * 1e6
    logcpm = np.log1p(cpm)
    mu = logcpm.mean(axis=0)
    sd = logcpm.std(axis=0)
    sd_safe = np.where(sd > 0, sd, 1.0)
    Z = (logcpm - mu) / sd_safe
    n_cells = logcpm.shape[0]
    out = {}
    for t in targets:
        gi = gene_pos.get(t)
        if gi is None or sd[gi] == 0:
            continue
        out[t] = (Z[:, gi:gi + 1] * Z).sum(axis=0) / n_cells
    return out, gene_pos


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    from vcc2026.io.adapters.nadig import DEFAULT_H5AD_PATHS
    configs = {
        "Jurkat": {
            "h5_path": DEFAULT_H5AD_PATHS["Jurkat"], "target_col": "gene", "control_label": "non-targeting",
            "de_path": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
        },
        "RPE1": {
            "h5_path": REPO_ROOT / "data" / "raw" / "replogle" / "rpe1_essential_raw_singlecell_01.h5ad",
            "target_col": "gene_id", "control_label": "non-targeting",
            "de_path": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
        },
    }

    lines = ["# Control-cell-count sensitivity: |r|>0.10 sign accuracy vs NTC pool size\n"]
    for label, cfg in configs.items():
        print(f"=== {label} ===")
        de = pd.read_parquet(cfg["de_path"])
        sig = de[(de["p_adj"] < 0.05) & (de["target"] != de["feature"])][["target", "feature", "log2_fold_change"]]
        targets = sig["target"].unique().tolist()
        delta, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)

        lines.append(f"## {label}\n")
        lines.append("| n_cells requested | n_cells actual | \\|r\\|>0.10 n (coexpr) | coexpr acc | combo n | combo acc |")
        lines.append("|---|---|---|---|---|---|")
        for n_level in N_LEVELS:
            print(f"  n_cells={n_level}...")
            ntc_X, genes, n_actual = load_ntc_pool(cfg["h5_path"], cfg["target_col"], cfg["control_label"],
                                                     axis, n_level, seed=SEED)
            r_rows, local_gene_pos = corr_rows(ntc_X, genes, targets)

            rows = []
            for t, g, lfc in sig.itertuples(index=False):
                gi_axis, gi_local = axis_pos.get(g), local_gene_pos.get(g)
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
                rows.append((abs(r_val), orion_sign, coexpr_sign, real_sign))
            df = pd.DataFrame(rows, columns=["abs_r", "orion_sign", "coexpr_sign", "real_sign"])

            sel = df[df["abs_r"] >= 0.10]
            ce = sel[sel["coexpr_sign"].notna()]
            ce_acc = float((ce["coexpr_sign"] == ce["real_sign"]).mean()) if len(ce) else float("nan")
            both = sel[sel["orion_sign"].notna() & sel["coexpr_sign"].notna()]
            agree = both[both["orion_sign"] == both["coexpr_sign"]]
            combo_acc = float((agree["orion_sign"] == agree["real_sign"]).mean()) if len(agree) else float("nan")
            print(f"    n_actual={n_actual}: coexpr n={len(ce)} acc={ce_acc:.4f}, combo n={len(agree)} acc={combo_acc:.4f}")
            lines.append(f"| {n_level if n_level else 'max'} | {n_actual} | {len(ce)} | {ce_acc:.4f} | "
                        f"{len(agree)} | {combo_acc:.4f} |")
        lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
