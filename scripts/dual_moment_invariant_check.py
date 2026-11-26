"""Sanity/invariant check for the dual-moment IPF emitter (2026-09-15),
BEFORE spending harness time -- mirrors the discipline used for the
(rejected) mass-concentration emitter: verify the mechanism does what it
claims on real data for a handful of targets before a full pdex sweep.

Checks:
1. dual_moment_counts converges (no ValueError) on real harness data.
2. Mean-matching: emitted counts' per-gene CPM mean across the n_cells rows
   is close to the desired `probability` target (this is the analogue of
   "PDS/pseudobulk preserved" -- PDS reads the group mean).
3. Row depths match the requested depths EXACTLY (hard invariant of the
   algorithm, not approximate).
4. Zero-cell rescue: for a real low-CPM called gene, are FEWER cells stuck
   at exactly 0 than under the current render_light delta-scaling? This is
   the concrete mechanism this emitter is supposed to fix.

CLI: uv run --no-sync python scripts/dual_moment_invariant_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from dual_moment_emitter import control_moments_from_ntc, desired_profile, dual_moment_counts, seed_for  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402


def main() -> None:
    LINE = "Jurkat"
    real = ad.read_h5ad(REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad")
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets_all = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    rng = np.random.default_rng(0)
    test_targets = rng.choice(targets_all, size=6, replace=False).tolist()

    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.int64)
    n_ctrl = ntc_X.shape[0]

    # a synthetic D row per test target: random sign, moderate magnitude on a
    # random subset of genes (mimics a real render's called-gene set without
    # needing the full production D-matrix build for this quick check)
    for pert in test_targets:
        n = int((real.obs["target_gene"] == pert).sum())
        if n == 0 or n > n_ctrl:
            continue
        d_row = np.zeros(len(genes))
        called = rng.choice(len(genes), size=200, replace=False)
        d_row[called] = rng.normal(0, 1.0, size=200)

        template, depths, mean_p, bulk_p = control_moments_from_ntc(ntc_X, n, 4, seed_for(pert, 111101))
        p_i = desired_profile(mean_p, d_row, clip=float(np.abs(d_row).max()) + 1e-6)
        b_i = desired_profile(bulk_p, d_row, clip=float(np.abs(d_row).max()) + 1e-6)

        counts = dual_moment_counts(template, p_i, b_i, depths=depths, seed=seed_for(pert, 111101))

        # check 2: mean-matching
        realized_mean = counts.astype(np.float64).sum(0) / counts.sum()
        # renormalize realized to same "probability" scale as p_i (sum 1)
        realized_p = counts.mean(0)
        realized_p = realized_p / realized_p.sum()
        mean_err = float(np.abs(realized_p - p_i).sum())

        # check 3: row depths exact
        depths_ok = np.array_equal(counts.sum(1), depths)

        # check 4: zero-cell rescue on a called, low-CPM gene
        low_cpm_called = [g for g in called if ntc_X[:, g].mean() < 0.05 and d_row[g] > 0.5]
        if low_cpm_called:
            g = low_cpm_called[0]
            frac_zero_new = float((counts[:, g] == 0).mean())
            # what render_light-style uniform multiplicative scaling would give:
            # ntc bootstrap sample -> same cells stay 0 regardless of delta
            boot_idx = rng.integers(0, n_ctrl, size=n)
            frac_zero_old = float((ntc_X[boot_idx, g] == 0).mean())
            print(f"{pert}: gene(low-CPM,called,+) frac_zero old(boot)={frac_zero_old:.3f} "
                  f"new(IPF)={frac_zero_new:.3f}")
        else:
            print(f"{pert}: (no low-CPM+called gene found in this random draw)")

        print(f"{pert}: n={n} mean_match_err={mean_err:.5f} depths_exact={depths_ok} "
              f"counts_sum_check={int(counts.sum())}=={int(depths.sum())}", flush=True)

    print("\nALL CHECKS RAN WITHOUT EXCEPTION" , flush=True)


if __name__ == "__main__":
    main()
