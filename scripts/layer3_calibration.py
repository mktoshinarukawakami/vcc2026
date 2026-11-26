"""Layer 3 calibration (2026-08-27): how does sigma (within-group variance
compression on called genes) map to actual Wilcoxon significance rate?

Design (user spec): for perturbation p, gene g:
  g in S_p (called)     -> bootstrap real control cells x exp(delta_g), then
                            compress the resulting vector's spread around its
                            OWN sample mean by factor sigma (mean unchanged,
                            variance scales by sigma^2)
  g not in S_p           -> bootstrap real control cells as-is (no delta, no
                            variance change)

This calibration uses REAL Jurkat control cells (not a synthetic Poisson
model) for realism, sweeping delta and sigma, measuring the fraction of
simulated trials landing p<0.05 (Mann-Whitney U, matching Wilcoxon rank-sum)
at n=400 cells/group -- a rough, first-pass lookup, not an exhaustive grid.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

REPORT_PATH = REPO_ROOT / "reports" / "layer3_calibration.md"
N_CELLS = 400
N_SIMS = 60
DELTA_GRID = [0.5, 1.0, 1.5, 2.0, 3.0]
SIGMA_GRID = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0]
SEED = 123


def pick_representative_genes(real: ad.AnnData, n_genes: int, seed: int) -> np.ndarray:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    total = X.sum(axis=1, keepdims=True)
    cpm = X / np.maximum(total, 1.0) * 1e6
    mean_cpm = cpm.mean(axis=0)
    gate = np.flatnonzero(mean_cpm >= 5.0)
    rng = np.random.default_rng(seed)
    chosen = rng.choice(gate, size=min(n_genes, len(gate)), replace=False)
    return chosen, X


def compress_and_shift(base: np.ndarray, delta_log2fc: float, sigma: float) -> np.ndarray:
    shifted = base * (2.0 ** delta_log2fc)
    mean_shifted = shifted.mean()
    compressed = mean_shifted + sigma * (shifted - mean_shifted)
    return np.maximum(np.round(compressed), 0.0)


def simulate_power(ctrl_col: np.ndarray, delta: float, sigma: float, n_cells: int, n_sims: int, rng: np.random.Generator) -> float:
    n_ctrl = len(ctrl_col)
    sig_count = 0
    for _ in range(n_sims):
        ctrl_sample = rng.choice(ctrl_col, size=n_cells, replace=True)
        base_pred = rng.choice(ctrl_col, size=n_cells, replace=True)
        pred_sample = compress_and_shift(base_pred, delta, sigma)
        if ctrl_sample.std() == 0 and pred_sample.std() == 0:
            continue
        _, p = stats.mannwhitneyu(pred_sample, ctrl_sample, alternative="two-sided")
        if p < 0.05:
            sig_count += 1
    return sig_count / n_sims


def main() -> None:
    print("loading real Jurkat control cells for calibration...")
    real = ad.read_h5ad(REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad")
    gene_idx, ntc_X = pick_representative_genes(real, n_genes=15, seed=SEED)
    print(f"using {len(gene_idx)} representative gate-eligible genes")

    rng = np.random.default_rng(SEED)
    rows = []
    for delta in DELTA_GRID:
        for sigma in SIGMA_GRID:
            powers = []
            for gi in gene_idx:
                ctrl_col = ntc_X[:, gi]
                if ctrl_col.mean() <= 0:
                    continue
                power = simulate_power(ctrl_col, delta, sigma, N_CELLS, N_SIMS, rng)
                powers.append(power)
            mean_power = float(np.mean(powers)) if powers else float("nan")
            rows.append({"delta_log2fc": delta, "sigma": sigma, "mean_power": mean_power, "n_genes": len(powers)})
            print(f"delta={delta}, sigma={sigma}: mean_power={mean_power:.3f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / "layer3_calibration_grid.csv", index=False)

    lines = ["# Layer 3 sigma calibration: variance compression -> Wilcoxon significance rate\n"]
    lines.append(f"n_cells/group={N_CELLS}, n_sims={N_SIMS}, {len(gene_idx)} representative real Jurkat "
                 "control genes (CPM>=5 gate), real bootstrap base (not synthetic Poisson).\n")
    pivot = df.pivot(index="sigma", columns="delta_log2fc", values="mean_power")
    lines.append("## Power (fraction p<0.05) by sigma x delta\n")
    lines.append(pivot.to_string())
    lines.append("")
    lines.append("Read as: for a given predicted |delta|, pick sigma to land near a desired power "
                 "(e.g. ~0.8-0.9 for genes meant to be reliably called significant).\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(pivot.to_string())


if __name__ == "__main__":
    main()
