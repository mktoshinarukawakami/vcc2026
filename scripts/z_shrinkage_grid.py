"""Task 2 (2026-08-25): replace v4's hard CPM>5 gate with continuous
empirical-Bayes-style shrinkage, and sweep (lambda, kappa) jointly.

For each (target, gene) pair, from orion's pseudobulk (already-reduced
counts -- no re-streaming):
    delta_g   = log2((cpm_pert_g + eps) / (cpm_ctrl_g + eps))          [already computed, CPM scale]
    mu_g      = counts_ctrl_g / n_ctrl                                  [control mean RAW count/cell -- the
                                                                          Poisson SE approximation below is a
                                                                          raw-count-scale approximation, so mu_g
                                                                          intentionally is NOT the CPM value]
    SE_g      = sqrt(1/(n_pert*mu_g) + 1/(n_ctrl*mu_g))
    z_g       = delta_g / SE_g
    shrink    = z_g**2 / (z_g**2 + lambda)
    delta_hat = delta_g * shrink * kappa

mu_g == 0 (gene entirely undetected in the control pseudobulk sum) makes
SE_g infinite and z_g == 0 -- full shrinkage to 0, the correct behavior for
"no information," not a divide-by-zero crash.

Grid: lambda in a log-spaced set, kappa in a linear set. Each point gets a
full cell-eval2 run + score against the cached real_test_subsample.h5ad.
Resumable (skips finished (lambda, kappa) pairs already in the output CSV).
"""

from __future__ import annotations

import subprocess
import sys
from itertools import product
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from local_ab_test_kd_strategies import OUT_DIR  # noqa: E402

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

SEED = 7
LAMBDA_VALUES = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
KAPPA_VALUES = [0.25, 0.5, 0.75, 1.0, 1.25, 1.5]
RESULTS_CSV = REPO_ROOT / "reports" / "z_shrinkage_grid.csv"
WORK_DIR = REPO_ROOT / "data" / "interim" / "z_shrinkage_grid"


def compute_delta_and_se(genes: list[str], targets_ensembl: dict[str, str]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Returns {target_symbol: (delta_g array, z_g array)}, aligned to `genes` order
    (0 at any test-panel gene that doesn't resolve into orion's axis)."""
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens_local = load_symbol_to_ensembl_reference()

    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens_local.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    resolved_mask = panel_to_orion >= 0
    resolved_idx = panel_to_orion[resolved_mask]

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}

    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for sym, ens in targets_ensembl.items():
        rows = pb[(pb["target_gene"] == ens) & (pb["kd_quality"].isin(["pass", "fail"]))]
        if rows.empty:
            continue
        per_delta, per_z = [], []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            counts_t = np.asarray(r.counts, dtype=np.float64)
            counts_c = np.asarray(ntc.counts, dtype=np.float64)
            n_pert, n_ctrl = r.n_cells, ntc.n_cells

            cpm_t = counts_t / max(r.total_umi, 1) * 1e6
            cpm_c = counts_c / max(ntc.total_umi, 1) * 1e6
            delta = np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9))

            mu_g = counts_c / n_ctrl  # control mean RAW count/cell (Poisson-scale reference)
            with np.errstate(divide="ignore", invalid="ignore"):
                se = np.sqrt(1.0 / (n_pert * mu_g) + 1.0 / (n_ctrl * mu_g))
            z = np.where(mu_g > 0, delta / se, 0.0)  # mu_g==0 -> SE=inf -> z=0 (full shrinkage), not a crash

            per_delta.append(delta[resolved_idx])
            per_z.append(z[resolved_idx])
        if not per_delta:
            continue
        delta_out = np.zeros(len(genes), dtype=np.float64)
        z_out = np.zeros(len(genes), dtype=np.float64)
        delta_out[resolved_mask] = np.mean(per_delta, axis=0)
        z_out[resolved_mask] = np.mean(per_z, axis=0)
        out[sym] = (delta_out, z_out)
    return out


def shrunk_vector(delta: np.ndarray, z: np.ndarray, lam: float, kappa: float) -> np.ndarray:
    shrink = (z**2) / (z**2 + lam)
    return delta * shrink * kappa


def build_prediction(real_test: ad.AnnData, delta_z: dict[str, tuple[np.ndarray, np.ndarray]], lam: float, kappa: float, seed: int) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    ntc_mask = (real_test.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = real_test.X[ntc_mask]
    n_ctrl = ntc_X.shape[0]
    genes = list(real_test.var_names)

    targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    rows, target_col = [ntc_X], ["non-targeting"] * n_ctrl
    for t in targets:
        n = int((real_test.obs["target_gene"] == t).sum())
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].astype(np.float64)
        factors = rng.lognormal(mean=0.0, sigma=0.15, size=n)
        jittered = base * factors[:, None]
        if t in delta_z:
            delta, z = delta_z[t]
            vec = np.clip(shrunk_vector(delta, z, lam, kappa), -3.0, 3.0)
            jittered *= 2.0**vec[None, :]
        noisy = rng.poisson(jittered).astype(np.int64)
        rows.append(noisy)
        target_col += [t] * n

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def run_and_score(pred_path: Path, real_path: Path, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["uv", "run", "cell-eval2", "run", "-ap", str(pred_path), "-ar", str(real_path),
         "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
         "--input-type", "counts", "-o", str(outdir)],
        check=True, cwd=REPO_ROOT, capture_output=True,
    )
    subprocess.run(
        ["uv", "run", "cell-eval2", "score", "--user-agg", str(outdir / "agg_results.csv"),
         "--scale", "low-random_high-1_v10", "-o", str(outdir / "scored.csv")],
        check=True, cwd=REPO_ROOT, capture_output=True,
    )
    scored = pd.read_csv(outdir / "scored.csv")
    return dict(zip(scored["metric"], scored["low-random_high-1_v10"]))


def main() -> None:
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    real_test = ad.read_h5ad(OUT_DIR / "real_test_subsample.h5ad")
    real_path = OUT_DIR / "real_test_subsample.h5ad"
    genes = list(real_test.var_names)
    print(f"real_test: {real_test.shape}")

    sym2ens = load_symbol_to_ensembl_reference()
    test_targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    targets_ensembl = {t: sym2ens[t] for t in test_targets if t in sym2ens}
    delta_z = compute_delta_and_se(genes, targets_ensembl)
    print(f"delta/z ready for {len(delta_z)} targets")

    done = set()
    if RESULTS_CSV.exists():
        prev = pd.read_csv(RESULTS_CSV)
        done = set(zip(prev["lambda"].round(4), prev["kappa"].round(4)))
        print(f"resuming: {len(done)} (lambda, kappa) points already done")

    grid = list(product(LAMBDA_VALUES, KAPPA_VALUES))
    print(f"grid size: {len(grid)}")

    for lam, kappa in grid:
        key = (round(lam, 4), round(kappa, 4))
        if key in done:
            continue
        print(f"\n--- lambda={lam} kappa={kappa} ---", flush=True)
        pred = build_prediction(real_test, delta_z, lam, kappa, seed=SEED)
        tag = f"l{lam}_k{kappa}"
        pred_path = WORK_DIR / f"pred_{tag}.h5ad"
        pred.write_h5ad(pred_path)
        scored = run_and_score(pred_path, real_path, WORK_DIR / f"out_{tag}")
        pred_path.unlink()

        row = {"lambda": lam, "kappa": kappa, **scored}
        pd.DataFrame([row]).to_csv(RESULTS_CSV, mode="a", header=not RESULTS_CSV.exists(), index=False)
        print(f"lambda={lam} kappa={kappa}: pds_cosine={scored.get('pds_cosine'):.4f} "
              f"mse={scored.get('expr_mse_unbiased_capped_norm'):.4f} "
              f"nmae={scored.get('de_wilcoxon_lfc_nmae'):.4f} "
              f"avg_score={scored.get('avg_score'):.4f}", flush=True)

    print("\ngrid complete")
    df = pd.read_csv(RESULTS_CSV)
    best = df.loc[df["avg_score"].idxmax()]
    print(f"\nbest avg_score point: lambda={best['lambda']} kappa={best['kappa']} avg_score={best['avg_score']:.4f}")
    best_pds = df.loc[df["pds_cosine"].idxmax()]
    print(f"best pds_cosine point: lambda={best_pds['lambda']} kappa={best_pds['kappa']} pds_cosine={best_pds['pds_cosine']:.4f}")


if __name__ == "__main__":
    main()
