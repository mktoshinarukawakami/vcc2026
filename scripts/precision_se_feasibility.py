"""SE feasibility check for precision shrinkage  D <- D / (1 + lam * SE^2)
(2026-09-09 user request -- NO implementation, feasibility + distribution only).

SE here = the MEASUREMENT standard error of the reference-source log2FC delta,
    SE(g) ~= sqrt( 1/(n_pert * mu_g) + 1/(n_ctrl * mu_g) )
with n = cell count and mu_g = mean count / control cell for gene g.

This is EXACTLY the quantity build_vcc_submission_v4.compute_signals already
computes (line ~108) to form its |z| = delta / SE stratification signal, and
transfer_hit_rate.compute_signals_ensembl mirrors it -- already reusable.

Memory-light: SE only needs n_pert (a scalar per target) and the NTC's
per-gene mu_g. The perturbation `counts` list-column is never read. Per
(cell_line, context) group,
    SE(target, g) = sqrt(1/n_pert + 1/n_ctrl) * (1 / sqrt(mu_g))
so the whole (target, gene) SE cloud is an outer product of a length-n_target
vector and a length-n_gene vector.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]


def summarise(tag: str, se: np.ndarray) -> None:
    se = se[np.isfinite(se) & (se > 0)]
    p10, p50, p90 = np.percentile(se, [10, 50, 90])
    print(f"\n  [{tag}]  n = {len(se):,}")
    print(f"    SE            p10={p10:.4f}  median={p50:.4f}  p90={p90:.4f}   (min {se.min():.4f}  max {se.max():.4f})")
    for lam in (1, 3, 10):
        f = 1.0 / (1.0 + lam * se ** 2)
        fp10, fp50, fp90 = np.percentile(f, [10, 50, 90])
        print(f"    1/(1+{lam:2d}·SE²)  p10={fp10:.3f}  median={fp50:.3f}  p90={fp90:.3f}   "
              f"frac<0.90={np.mean(f < 0.9):.1%}  frac<0.50={np.mean(f < 0.5):.1%}")


def orion() -> None:
    print("=" * 72)
    print("(1) ORION  HCT116 + HEK293T   data/processed/orion/pseudobulk.parquet")
    print("=" * 72)
    path = REPO / "data" / "processed" / "orion" / "pseudobulk.parquet"
    meta = pd.read_parquet(path, columns=["cell_line", "context", "target_gene", "n_cells", "kd_quality"])
    ntc = pd.read_parquet(path, columns=["cell_line", "context", "n_cells", "total_umi", "counts"],
                          filters=[("target_gene", "==", "non-targeting")])
    print(f"  rows total {len(meta):,}   NTC rows {len(ntc)}")
    ntc_by = {}
    for r in ntc.itertuples(index=False):
        c = np.asarray(r.counts, dtype=np.float64)
        ntc_by[(r.cell_line, r.context)] = (r.n_cells, c / r.n_cells, c / max(r.total_umi, 1) * 1e6)
        print(f"    NTC {r.cell_line}/{r.context}: n_cells={r.n_cells:>6}  total_umi={r.total_umi:>14,}  "
              f"mean_umi/cell={r.total_umi / r.n_cells:,.0f}")

    perts = meta[(meta.target_gene != "non-targeting") & (meta.kd_quality.isin(["pass", "fail"]))]
    grp_has_ntc = perts.apply(lambda x: (x.cell_line, x.context) in ntc_by, axis=1)
    print(f"\n  perturbation rows (kd pass/fail): {len(perts):,}   matching NTC: {int(grp_has_ntc.sum()):,}  "
          f"({'ALL' if grp_has_ntc.all() else 'SOME MISSING'})")
    print(f"  n_pert: p10={perts.n_cells.quantile(.1):.0f}  median={perts.n_cells.median():.0f}  p90={perts.n_cells.quantile(.9):.0f}")
    print("  => n_pert (per row) and n_ctrl (per NTC) present for every pair -> SE computable for ALL (target, gene).")

    se_all, se_gate = [], []
    for (cl, ctx), sub in perts.groupby(["cell_line", "context"]):
        if (cl, ctx) not in ntc_by:
            continue
        n_ctrl, mu_g, cpm_c = ntc_by[(cl, ctx)]
        inv_sqrt_mu = np.where(mu_g > 0, 1.0 / np.sqrt(mu_g), np.nan).astype(np.float32)
        scal = np.sqrt(1.0 / sub.n_cells.to_numpy(dtype=np.float64) + 1.0 / n_ctrl).astype(np.float32)
        se = scal[:, None] * inv_sqrt_mu[None, :]           # (n_target, n_gene)
        gate = cpm_c > 5
        se_all.append(se[np.isfinite(se)].ravel())
        se_gate.append(se[:, gate][np.isfinite(se[:, gate])].ravel())
    summarise("all (target,gene), mu_g>0", np.concatenate(se_all))
    summarise("DE-gated: ctrl CPM > 5", np.concatenate(se_gate))


def k562_gwps() -> None:
    print("\n" + "=" * 72)
    print("(2) K562-GWPS  bulk reconstruction   replogle_k562_gwps_bulk_*.parquet")
    print("=" * 72)
    dfd = pd.read_parquet(REPO / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet",
                          columns=["target_gene", "n_cells"])
    dfs = pd.read_parquet(REPO / "data" / "interim" / "replogle_k562_gwps_bulk_shrinkable.parquet")
    ntc_cpm = np.load(REPO / "data" / "interim" / "replogle_k562_gwps_bulk_ntc_cpm_axis.npy")
    print(f"  delta parquet:      {len(dfd):,} targets, HAS n_cells  (median {dfd.n_cells.median():.0f}, "
          f"p10 {dfd.n_cells.quantile(.1):.0f}, p90 {dfd.n_cells.quantile(.9):.0f})")
    print(f"  shrinkable parquet: {len(dfs):,} targets, cols {list(dfs.columns)}")
    print("  NTC: only ntc_cpm_axis.npy persisted -- NO NTC n_cells, NO NTC total counts.")
    print("       recoverable in ONE pass over the 374MB source (gwps_bulk_shrinkage_prep.py")
    print("       computes ntc_mask); or approximate -- 1/(n_ctrl·mu) is subdominant for large n_ctrl.")

    depth = (dfs.total_t / dfs.n_cells).replace([np.inf, -np.inf], np.nan).dropna()
    ntc_depth_proxy = float(depth.median())
    mu_ntc = ntc_cpm / 1e6 * ntc_depth_proxy
    n_ctrl_proxy = float(dfs.n_cells.median() * 6)
    print(f"\n  [approx] NTC depth proxy {ntc_depth_proxy:,.0f} UMI/cell (median target pool),  n_ctrl proxy {n_ctrl_proxy:.0f}")

    se_all, se_gate = [], []
    gate = ntc_cpm > 5
    for r in dfs.itertuples(index=False):
        n_pert = r.n_cells
        cpm_t = np.asarray(r.cpm_axis, dtype=np.float64)
        depth_t = r.total_t / max(n_pert, 1)
        mu_t = cpm_t / 1e6 * depth_t
        mu_comb = np.where(mu_t > 0, mu_t, mu_ntc)
        with np.errstate(divide="ignore", invalid="ignore"):
            se = np.sqrt(1.0 / (n_pert * mu_comb) + 1.0 / (n_ctrl_proxy * mu_ntc)).astype(np.float32)
        ok = np.isfinite(se) & (mu_comb > 0) & (mu_ntc > 0)
        se_all.append(se[ok])
        se_gate.append(se[ok & gate])
    summarise("all (target,gene), approx", np.concatenate(se_all))
    summarise("DE-gated: NTC CPM > 5, approx", np.concatenate(se_gate))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    if which in ("orion", "both"):
        orion()
    if which in ("k562", "gwps", "both"):
        k562_gwps()
