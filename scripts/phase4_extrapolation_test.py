"""Phase 4's single most important acceptance test (PLAN.md, 2026-08-24 revision):

Fit a model of DE-table behavior using ONLY grid points with n_cells<=200 and
depth<=11000, extrapolate that model to (400 cells, 20,000 UMI/cell) — the
VCC2026 scoring reference point — and compare against a DIRECT measurement
at (400, 20000) computed the normal way (downsample_slice + cell-eval2
vcc2026 preset). vcc2025 is the only dataset that can actually reach
(400, 20000) directly (CLAUDE.md's depth table), which is exactly what
makes this comparison possible and meaningful: every OTHER dataset's DE
tables at (400, 20000) will have to come from this same kind of
extrapolation, with no way to directly check them. This is the one dataset
where we can grade the extrapolation's honesty.

Model: log(1 + n_significant) ~ log(n_cells) + log(depth), fit per target
by ordinary least squares on the in-range grid, then evaluated at the
target point. n_significant (padj < 0.05, all genes) is the natural choice
because it's the one DE-table quantity known to scale near-monotonically
and near-power-law-ishly with both statistical power axes (CLAUDE.md
Acceptance: "深度 → n_real が単調増加") — log2FC (effect size) is NOT
expected to scale with depth/n_cells and is deliberately not the
extrapolation target here.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from vcc2026.de.recompute import compute_de_vcc2026
from vcc2026.harmonize.genes import resolve_active_axis
from vcc2026.io.adapters.vcc2025 import CONTROL_LABEL, REAL_H5AD, build_cell_level_adata_subsample
from vcc2026.reduce.downsample import DEFAULT_SEEDS, downsample_slice, reachability

REPO_ROOT = Path(__file__).resolve().parents[1]
IN_RANGE_N_CELLS = (50, 100, 200)
IN_RANGE_DEPTH = (2000, 4000, 8000, 11000)
TARGET_POINT = (400, 20000)
N_TARGETS = 8
FIT_SEEDS = (0, 1, 2)  # fewer seeds than DEFAULT_SEEDS to keep this test's runtime reasonable


def n_significant_at(adata_target, adata_ntc, n_cells: int, depth: float, seed: int) -> int:
    sub_t = downsample_slice(adata_target, n_cells=n_cells, depth=depth, seed=seed)
    sub_c = downsample_slice(adata_ntc, n_cells=min(n_cells, adata_ntc.n_obs), depth=depth, seed=seed)
    import anndata as ad

    combined = ad.concat(
        {"target": sub_t.adata, "control": sub_c.adata},
        label="_group",
        index_unique="-",
    )
    de = compute_de_vcc2026(combined, groupby="_group", control="control").to_pandas()
    return int((de["p_adj"] < 0.05).sum())


def fit_and_extrapolate(points: list[tuple[int, int, int]]) -> tuple[float, dict]:
    """points: list of (n_cells, depth, n_significant). Returns (predicted_at_target, fit_info)."""
    X = np.array([[1.0, np.log(n), np.log(d)] for n, d, _ in points])
    y = np.array([np.log1p(s) for _, _, s in points])
    coef, residuals, rank, sv = np.linalg.lstsq(X, y, rcond=None)
    x_target = np.array([1.0, np.log(TARGET_POINT[0]), np.log(TARGET_POINT[1])])
    pred_log = float(x_target @ coef)
    pred = float(np.expm1(pred_log))
    fit_r2 = None
    if len(y) > 3:
        yhat = X @ coef
        ss_res = float(((y - yhat) ** 2).sum())
        ss_tot = float(((y - y.mean()) ** 2).sum())
        fit_r2 = 1 - ss_res / ss_tot if ss_tot > 0 else None
    return pred, {"coef": coef.tolist(), "r2": fit_r2, "n_points": len(points)}


def main() -> None:
    axis = resolve_active_axis()
    print("loading vcc2025 real training data subsample (this is the slow step)...")
    adata = build_cell_level_adata_subsample(REAL_H5AD, axis=axis, max_cells_per_target=450, max_ntc_cells=2000, seed=0)
    print(f"subsample: {adata.n_obs} cells x {adata.n_vars} genes")

    ntc_mask = adata.obs["target_gene"] == CONTROL_LABEL
    adata_ntc = adata[ntc_mask].copy()
    ntc_reach = reachability(adata_ntc)
    print(f"NTC reachability: n_cells={ntc_reach.max_n_cells}, depth={ntc_reach.max_depth:.0f}")

    counts = adata.obs.loc[~ntc_mask, "target_gene"].value_counts()
    candidates = counts[counts >= 450].index.tolist()

    rng = np.random.default_rng(0)
    chosen = list(rng.choice(candidates, size=min(N_TARGETS, len(candidates)), replace=False))
    print(f"chosen targets ({len(chosen)}): {chosen}")

    results = []
    for target in chosen:
        adata_t = adata[adata.obs["target_gene"] == target].copy()
        t_reach = reachability(adata_t)
        if t_reach.max_n_cells < TARGET_POINT[0] or t_reach.max_depth < TARGET_POINT[1] or ntc_reach.max_depth < TARGET_POINT[1]:
            print(f"[{target}] cannot reach {TARGET_POINT} (max_n_cells={t_reach.max_n_cells}, max_depth={t_reach.max_depth:.0f}); skipping")
            continue

        in_range_points = []
        for n in IN_RANGE_N_CELLS:
            for d in IN_RANGE_DEPTH:
                if n > t_reach.max_n_cells or d > t_reach.max_depth:
                    continue
                vals = [n_significant_at(adata_t, adata_ntc, n, d, seed) for seed in FIT_SEEDS]
                in_range_points.append((n, d, int(np.mean(vals))))
        if len(in_range_points) < 4:
            print(f"[{target}] too few in-range grid points ({len(in_range_points)}); skipping")
            continue

        predicted, fit_info = fit_and_extrapolate(in_range_points)

        direct_vals = [n_significant_at(adata_t, adata_ntc, TARGET_POINT[0], TARGET_POINT[1], seed) for seed in DEFAULT_SEEDS]
        direct = float(np.mean(direct_vals))

        rel_error = abs(predicted - direct) / direct if direct > 0 else float("nan")
        print(
            f"[{target}] in_range_points={len(in_range_points)} r2={fit_info['r2']} "
            f"predicted={predicted:.1f} direct={direct:.1f} rel_error={rel_error:.1%}"
        )
        results.append(
            {
                "target": target,
                "n_in_range_points": len(in_range_points),
                "fit_r2": fit_info["r2"],
                "predicted_n_sig_at_400_20k": predicted,
                "direct_n_sig_at_400_20k": direct,
                "direct_n_sig_per_seed": direct_vals,
                "relative_error": rel_error,
            }
        )

    df = pd.DataFrame(results)
    out_csv = REPO_ROOT / "reports" / "phase4_extrapolation_test.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")
    print(df.to_string(index=False))

    summary = {
        "n_targets_evaluated": len(df),
        "median_relative_error": float(df["relative_error"].median()) if len(df) else None,
        "mean_relative_error": float(df["relative_error"].mean()) if len(df) else None,
        "max_relative_error": float(df["relative_error"].max()) if len(df) else None,
    }
    print("\nsummary:", json.dumps(summary, indent=2))
    (REPO_ROOT / "reports" / "phase4_extrapolation_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
