"""Quick add-on to local_ab_test_kd_strategies.py: tests whether adding a
significance-style threshold filter to the "full_profile" strategy fixes its
MSE/NMAE blowup (from applying noisy, untested pseudobulk-ratio log2fc to
every gene) while keeping its discrimination/direction gains.

Reuses the cached real_test_subsample.h5ad from the earlier run instead of
reloading the source h5ad (fast).
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
from local_ab_test_kd_strategies import (
    OUT_DIR,
    SEED,
    build_prediction,
    orion_full_profile_vectors,
    run_and_score,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
FILTER_THRESHOLD = 1.0  # |log2fc| >= 1 (>=2x change) to keep a gene's effect; else no-op


def main() -> None:
    real_test = ad.read_h5ad(OUT_DIR / "real_test_subsample.h5ad")
    genes = list(real_test.var_names)
    print(f"real_test: {real_test.shape}")

    sym2ens = load_symbol_to_ensembl_reference()
    test_targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    targets_ensembl = {t: sym2ens[t] for t in test_targets if t in sym2ens}

    full_signal = orion_full_profile_vectors(genes, targets_ensembl)
    filtered_signal = {}
    n_kept_total, n_genes_total = 0, 0
    for t, vec in full_signal.items():
        mask = np.abs(vec) >= FILTER_THRESHOLD
        n_kept_total += mask.sum()
        n_genes_total += len(vec)
        filtered = np.where(mask, vec, 0.0)
        filtered_signal[t] = filtered
    print(f"filter kept {n_kept_total}/{n_genes_total} (target x gene) entries (|log2fc|>={FILTER_THRESHOLD})")

    pred = build_prediction(real_test, "full_profile", seed=SEED, extra=filtered_signal)
    pred_path = OUT_DIR / "pred_full_profile_filtered.h5ad"
    pred.write_h5ad(pred_path)
    real_path = OUT_DIR / "real_test_subsample.h5ad"

    scored = run_and_score(pred_path, real_path, OUT_DIR / "out_full_profile_filtered", "full_profile_filtered")
    pred_path.unlink()

    # merge into the existing summary csv
    summary_path = REPO_ROOT / "reports" / "local_ab_test_kd_strategies.csv"
    existing = pd.read_csv(summary_path, index_col=0)
    existing.loc["full_profile_filtered"] = scored
    existing.to_csv(summary_path)
    print("\n=== UPDATED SUMMARY ===")
    print(existing.to_string())


if __name__ == "__main__":
    main()
