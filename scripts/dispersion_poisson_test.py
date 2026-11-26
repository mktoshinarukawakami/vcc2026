"""Direct empirical test of the user's ① suggestion (revert stochastic
rounding to Poisson resampling) at the operating point, measuring BOTH the
resulting Cpred/Creal ratio (via cell_eval2's own jackknife_correction) AND
MSE raw, to check whether adding dispersion back helps, is flat, or hurts --
given measure_dispersion_ratio.py found our CURRENT ratio already close to
1.0 (0.985 Jurkat / 1.020 RPE-1), not the competitor's claimed 0.67x, so the
"add dispersion" lever may have little or no room left on the harness.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from cell_eval2 import moments as ce_moments  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import renderer_transfer_backbone_gwps as gwps  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 11
BULK_TARGET_SUM = 5e4

REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "poisson_test"
RAW_COLS = ["expr_mse_unbiased", "expr_mse_unbiased_capped", "expr_mse_unbiased_capped_norm",
            "de_wilcoxon_lfc_nmae"]


def build_prediction_poisson(real: ad.AnnData, genes, gene_pos, targets, D, self_log2fc, seed) -> ad.AnnData:
    """Identical to rtb.build_prediction except the final step is Poisson
    resampling (rng.poisson(modified)) instead of stochastic rounding --
    the ORIGINAL pre-no-Poisson-fix renderer, reintroduced here deliberately
    as a diagnostic, not a reversion of the fix's rationale."""
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = rng.poisson(np.maximum(modified, 0.0)).astype(np.int64)  # <-- Poisson instead of stochastic rounding
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def group_codes_for(obs_target_gene, targets):
    label_to_code = {t: i for i, t in enumerate(targets)}
    codes = obs_target_gene.map(label_to_code)
    mask = codes.notna()
    return codes[mask].to_numpy(dtype=np.intp), mask.to_numpy()


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

    print(f"[{LINE}] building operating-point delta matrix...")
    hct116 = rtb.build_three_source_deltas(targets, genes, axis_pos)["HCT116"]
    hek293t = rtb.build_three_source_deltas(targets, genes, axis_pos)["HEK293T"]
    k562_gwps = gwps.load_gwps_bulk_k562(targets, genes, axis_pos)
    sources = {"HCT116": hct116, "HEK293T": hek293t, "K562": k562_gwps}
    D, _covered = rtb.combine_and_decompose(targets, sources, len(genes), 3, 0.0, 1.3, 1.0, "abs_sum_n")

    print(f"[{LINE}] rendering with Poisson resampling (instead of stochastic rounding)...")
    pred = build_prediction_poisson(real, genes, gene_pos, targets, D, self_log2fc, SEED)

    pred_codes, pred_mask = group_codes_for(pred.obs["target_gene"], targets)
    real_codes, real_mask = group_codes_for(real.obs["target_gene"], targets)
    n_groups = len(targets)
    pred_X = pred.X[pred_mask]
    real_X = real.X[real_mask]
    print(f"[{LINE}] computing jackknife C_p (pred, poisson)...")
    C_pred = ce_moments.jackknife_correction(pred_X, pred_codes, n_groups, BULK_TARGET_SUM)
    print(f"[{LINE}] computing jackknife C_p (real)...")
    C_real = ce_moments.jackknife_correction(real_X, real_codes, n_groups, BULK_TARGET_SUM)
    valid = (C_real > 0) & np.isfinite(C_pred) & np.isfinite(C_real)
    ratio = C_pred[valid] / C_real[valid]
    print(f"[{LINE}] POISSON Cpred/Creal ratio: median={np.median(ratio):.4f} mean={ratio.mean():.4f}")

    pred_path = OUT_ROOT / f"pred_s{SEED}.h5ad"
    pred.write_h5ad(pred_path)
    score_against_bundle(f"s{SEED}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_ROOT)
    pred_path.unlink()
    run_dir = OUT_ROOT / f"run_s{SEED}"
    agg = pd.read_csv(run_dir / "agg_results.csv")
    mean_row = agg[agg["statistic"] == "mean"].iloc[0]
    mse_raw = {c: float(mean_row[c]) for c in RAW_COLS}
    shutil.rmtree(run_dir)
    print(f"[{LINE}] POISSON mse_raw={mse_raw['expr_mse_unbiased_capped_norm']:.4f} "
          f"(baseline stochastic-round mse_raw was measured earlier this session at shrink=1.0)")

    out = {"line": LINE, "seed": SEED, "ratio_median": float(np.median(ratio)),
           "ratio_mean": float(ratio.mean()), **mse_raw}
    pd.DataFrame([out]).to_csv(REPO_ROOT / "reports" / f"dispersion_poisson_test_{LINE}.csv", index=False)


if __name__ == "__main__":
    main()
