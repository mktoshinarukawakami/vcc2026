"""Measure Cpred_hat/Creal_hat (the dispersion ratio driving cell-eval2's MSE
correction under bulk_lognorm) directly via cell_eval2's own delete-1
jackknife function, per explicit user instruction following a competitor
memo's claim that under-dispersion (their own measured 0.67x) forfeits most
of the correction credit -- see cell_eval2/moments.py::jackknife_correction
and metrics/delta.py::mse_unbiased_capped's docstring (read in full this
session before writing this script): under bulk_lognorm, `correction_for`
returns `moments.jk`, computed by exactly this function, with
bulk_target_sum=5e4 (the shipped default, cell_eval2/moments.py's own
constant confirmed below rather than assumed).

C_p per perturbation is "SUMMED OVER GENES, interchangeable with
trace_over_n_for's return" per the docstring -- i.e. already the
sampling-variance-of-the-mean estimate the metric subtracts directly, no
further /n needed. Computed here on the FULL gene set (not G_p = G-{target
gene}) -- the docstring's target-gene exclusion is documented for the
DISTANCE term specifically; excluding 1/18,533 genes from the dispersion
estimate itself would be a negligible correction, flagged here rather than
silently assumed identical.
"""

from __future__ import annotations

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
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 11
BULK_TARGET_SUM = 5e4  # shipped default per moments.py's own docstring, confirmed not assumed

REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"


def group_codes_for(obs_target_gene: pd.Series, targets: list[str]) -> tuple[np.ndarray, dict]:
    label_to_code = {t: i for i, t in enumerate(targets)}
    codes = obs_target_gene.map(label_to_code)
    mask = codes.notna()
    return codes[mask].to_numpy(dtype=np.intp), label_to_code, mask.to_numpy()


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

    print(f"[{LINE}] building operating-point (3-source GWPS-bulk, shrink=1.0) delta matrix...")
    hct116 = rtb.build_three_source_deltas(targets, genes, axis_pos)["HCT116"]
    hek293t = rtb.build_three_source_deltas(targets, genes, axis_pos)["HEK293T"]
    k562_gwps = gwps.load_gwps_bulk_k562(targets, genes, axis_pos)
    sources = {"HCT116": hct116, "HEK293T": hek293t, "K562": k562_gwps}
    D, _covered = rtb.combine_and_decompose(targets, sources, len(genes), 3, 0.0, 1.3, 1.0, "abs_sum_n")

    pred = rtb.build_prediction(real, targets, genes, gene_pos, D, self_log2fc, SEED)

    # group codes on the non-NTC targets only, aligned between pred and real (same target set/order)
    pred_codes, label_to_code, pred_mask = group_codes_for(pred.obs["target_gene"], targets)
    real_codes, _, real_mask = group_codes_for(real.obs["target_gene"], targets)
    n_groups = len(targets)

    print(f"[{LINE}] computing delete-1 jackknife C_p (pred, {int(pred_mask.sum())} cells) via cell_eval2.moments...")
    pred_X = pred.X[pred_mask] if hasattr(pred.X, "tocsr") else np.asarray(pred.X)[pred_mask]
    C_pred = ce_moments.jackknife_correction(pred_X, pred_codes, n_groups, BULK_TARGET_SUM)

    print(f"[{LINE}] computing delete-1 jackknife C_p (real, {int(real_mask.sum())} cells)...")
    real_X = real.X[real_mask] if hasattr(real.X, "tocsr") else np.asarray(real.X)[real_mask]
    C_real = ce_moments.jackknife_correction(real_X, real_codes, n_groups, BULK_TARGET_SUM)

    valid = (C_real > 0) & np.isfinite(C_pred) & np.isfinite(C_real)
    ratio = C_pred[valid] / C_real[valid]
    df = pd.DataFrame({"target": np.array(targets)[valid], "C_pred": C_pred[valid],
                        "C_real": C_real[valid], "ratio": ratio})
    df.to_csv(REPO_ROOT / "reports" / f"dispersion_ratio_{LINE}.csv", index=False)

    print(f"\n[{LINE}] {valid.sum()}/{n_groups} perturbations with valid C_real>0")
    print(f"[{LINE}] Cpred/Creal ratio: median={np.median(ratio):.4f} mean={ratio.mean():.4f} "
          f"p25={np.percentile(ratio,25):.4f} p75={np.percentile(ratio,75):.4f}")
    print(f"[{LINE}] median C_pred={np.median(C_pred[valid]):.6g}  median C_real={np.median(C_real[valid]):.6g}")


if __name__ == "__main__":
    main()
