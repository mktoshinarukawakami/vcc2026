"""VCC2026 leaderboard submission v3 (final for today's session).

Agreed design (2026-08-26, after kappa-sweep + z-shrinkage-grid findings):
- Same base as v1: real control cells (per context A/B/C) resampled + log-normal
  jitter (sigma=0.15) -- "roughly random" for every gene.
- The ONE deliberate signal: each perturbation's own target gene is reduced by
  a moderate, per-cell-varying fraction -- reduction_fraction ~ Uniform(0.3, 0.7),
  drawn independently per cell. No other gene is touched (no multi-gene/
  downstream "full_profile" signal -- today's grid runs showed that consistently
  wrecks MSE/NMAE without a clear PDS win over self-only).

Why this shape, not orion's measured self_log2fc directly:
- orion's average self_log2fc across the 300 official targets is -1.99 (often
  much more extreme, up to -33 from a pseudobulk-epsilon artifact) -- v2 used
  this directly and scored WORSE than pure noise (v1) on the real leaderboard.
- The kappa sweep showed PDS jumps a lot even at kappa=0.1 (~10% of orion's
  full measured effect) and plateaus/gets noisy well before kappa=1.0, while
  MSE degrades smoothly the whole way and hits its floor exactly at kappa=1.0.
  A moderate, literature-plausible CRISPRi knockdown range (30-70% reduction)
  sits well inside the "cheap PDS gain, MSE still not floored" region.
- Per-cell variation in the reduction (rather than one deterministic factor per
  target) avoids the artificial floor effect the kappa sweep flagged: a uniform
  strong suppression pushes many cells to Poisson(~0) simultaneously, which is
  not what real single-cell CRISPRi heterogeneity looks like.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_DIR = REPO_ROOT / "data" / "interim" / "vcc_submission_v3"
CELLS_PER_PERT = 400
REDUCTION_RANGE = (0.3, 0.7)  # per-cell reduction fraction, uniform
SEED = 101


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    missing = [p for p in perts if p not in gene_pos]
    print(f"{len(perts)} official targets, {len(missing)} not found in gene panel: {missing}")

    context_pieces = []
    context_labels: list[str] = []
    target_labels: list[str] = []

    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        n_ctrl = ctrl_X.shape[0]
        for pert in perts:
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            factors = rng.lognormal(mean=0.0, sigma=0.15, size=CELLS_PER_PERT)
            jittered = base * factors[:, None]

            if pert in gene_pos:
                gi = gene_pos[pert]
                reduction = rng.uniform(*REDUCTION_RANGE, size=CELLS_PER_PERT)
                jittered[:, gi] *= 1.0 - reduction

            noisy = rng.poisson(jittered).astype(np.int64)
            context_pieces.append(sp.csr_matrix(noisy))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT
        print(f"context {ctx} done, n_ctrl={n_ctrl}")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    print(pred)
    print("max counts per cell:", np.asarray(X.sum(axis=1)).max())
    print("nnz:", X.nnz)
    out_path = OUT_DIR / "prediction_v3.h5ad"
    pred.write_h5ad(out_path)
    print(f"written {out_path}")


if __name__ == "__main__":
    main()
