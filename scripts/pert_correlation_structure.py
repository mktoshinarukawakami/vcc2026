"""Cross-perturbation correlation-structure diagnostic (2026-08-28), per
explicit user instruction: PDS (a RANK/cosine discrimination metric) stuck at
coinflip (0.500 on the real leaderboard) even after the Poisson/z-branch
fixes suggests the 300 predicted profiles are too similar to EACH OTHER
(high pairwise cosine similarity -> no ranking signal), independent of
kappa/delta SCALE (cosine is scale-invariant).

For Jurkat and RPE-1 (the only lines with real ground truth), build:
  - REAL (n_targets x n_tested_genes) log2fc matrix from the real Wilcoxon DE
    table, restricted to the control-CPM>5 gated gene set (CLAUDE.md's own
    "tested" population, shared across all targets since the gate is
    control-only).
  - PREDICTED (n_targets x n_tested_genes) matrix: kappa*raw_delta (unshrunk,
    same convention as the z-branch renderer), same gene subset, same
    targets.

Compute the off-diagonal pairwise cosine similarity distribution for each,
report mean/std/quantiles. If predicted pairwise similarity is
systematically HIGHER than real, that's direct evidence the prediction
matrix lacks the real inter-perturbation discriminability PDS needs.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "pert_correlation_structure.md"
KAPPA = 0.01
CLIP = (-3.0, 3.0)


def cosine_pairwise_offdiag(M: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(M, axis=1, keepdims=True)
    norms = np.where(norms > 0, norms, 1.0)
    Mn = M / norms
    C = Mn @ Mn.T
    n = C.shape[0]
    iu = np.triu_indices(n, k=1)
    return C[iu]


def build_real_matrix(de_path: Path, axis_pos: dict[str, int], n_genes: int):
    de = pd.read_parquet(de_path)
    # control-CPM>5 gate is control-only -> tested gene set should be common
    # across targets; take the gene set tested for the MOST targets as the
    # shared population (robust to a handful of edge-case targets).
    tested_counts = de.groupby("feature")["target"].nunique()
    targets_all = de["target"].unique()
    common_genes = tested_counts[tested_counts >= 0.95 * len(targets_all)].index.tolist()
    common_genes = [g for g in common_genes if g in axis_pos]
    gene_idx_local = {g: i for i, g in enumerate(common_genes)}

    targets = sorted(targets_all.tolist())
    M = np.zeros((len(targets), len(common_genes)))
    target_pos = {t: i for i, t in enumerate(targets)}
    sub = de[de["feature"].isin(common_genes)]
    for t, g, lfc in sub[["target", "feature", "log2_fold_change"]].itertuples(index=False):
        M[target_pos[t], gene_idx_local[g]] = lfc
    return M, targets, common_genes


def build_pred_matrix(targets: list[str], common_genes: list[str], genes_axis: list[str]):
    delta, z, _ = compute_signals_ensembl(genes_axis, targets)
    axis_pos = {g: i for i, g in enumerate(genes_axis)}
    gene_idx = [axis_pos[g] for g in common_genes]
    M = np.zeros((len(targets), len(common_genes)))
    for i, t in enumerate(targets):
        d = np.clip(delta[t][gene_idx] * KAPPA, *CLIP)
        M[i] = d
    return M


def summarize(name: str, sims: np.ndarray) -> str:
    q = np.quantile(sims, [0.05, 0.25, 0.5, 0.75, 0.95])
    return (f"{name}: n_pairs={len(sims)}, mean={sims.mean():.4f}, std={sims.std():.4f}, "
            f"p5={q[0]:.4f}, p25={q[1]:.4f}, median={q[2]:.4f}, p75={q[3]:.4f}, p95={q[4]:.4f}")


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    lines = ["# Cross-perturbation correlation structure: predicted vs real\n"]
    lines.append("Off-diagonal pairwise cosine similarity among perturbation delta/log2fc "
                 "vectors, restricted to the shared control-CPM>5 tested gene population. "
                 "Predicted uses kappa*raw_delta (unshrunk, kappa=0.01), same convention as "
                 "the locked z-branch renderer's downstream signal.\n")

    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        print(f"=== {label} ===")
        M_real, targets, common_genes = build_real_matrix(de_path, axis_pos, len(axis.ensembl_ids))
        print(f"  {len(targets)} targets, {len(common_genes)} shared tested genes")
        M_pred = build_pred_matrix(targets, common_genes, axis.ensembl_ids)

        sims_real = cosine_pairwise_offdiag(M_real)
        sims_pred = cosine_pairwise_offdiag(M_pred)

        real_line = summarize("REAL", sims_real)
        pred_line = summarize("PREDICTED", sims_pred)
        print(f"  {real_line}")
        print(f"  {pred_line}")

        lines.append(f"## {label} ({len(targets)} targets, {len(common_genes)} genes)\n")
        lines.append(f"- {real_line}")
        lines.append(f"- {pred_line}")
        diff = sims_pred.mean() - sims_real.mean()
        lines.append(f"- **mean(predicted) - mean(real) = {diff:+.4f}** "
                     f"({'predicted MORE inter-correlated (PDS-suppressing)' if diff > 0 else 'predicted LESS inter-correlated than real'})\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
