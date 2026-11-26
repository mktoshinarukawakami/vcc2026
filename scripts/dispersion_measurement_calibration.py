"""Resolve the harness-vs-production dispersion discrepancy (2026-09-26):
harness's HONEST dispersion_ratio (pred vs REAL PERTURBED reference cells)
read 1.068 at disp_shrink=1.0 (near-ideal), but production's PROXY
dispersion measurement (pred vs REAL CONTROL cells chunked into pseudo
-groups -- the only option at production scale, which has no real
perturbed reference) read 1.41 for the nominally-same setting. Before
picking a disp_shrink value to fix "Problem 2" (FID/REACH underpowered by
over-dispersion), we need to know whether that 1.41 reflects real
over-dispersion or is an artifact of the proxy's different baseline.

This computes BOTH measurements on the SAME harness renders (several
disp_shrink values) to get a calibration curve between the two methods.
If proxy/honest is roughly constant across disp_shrink, we can use it to
back out what the production proxy's 1.41 actually corresponds to on the
honest scale, and pick the disp_shrink that targets a HONEST ratio of 1.0
rather than trusting the proxy's absolute value.

CLI: uv run --no-sync python scripts/dispersion_measurement_calibration.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec, dispersion_ratio  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from exact_moment_emitter import render_exact_moment  # noqa: E402

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, "/home/user/vcc/.venv-ce/lib/python3.11/site-packages")
    import cell_eval2.moments as ce_moments

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
BULK_TARGET_SUM = 5e4
GRID = [1.0, 0.85, 0.7]


def jackknife_c(X: np.ndarray, group_codes: np.ndarray, n_groups: int) -> np.ndarray:
    return ce_moments.jackknife_correction(X.astype(np.float64), group_codes.astype(np.intp),
                                           n_groups, BULK_TARGET_SUM)


def proxy_dispersion_ratio(pred, real, targets, ntc_dense):
    """Mirrors exact_moment_production_check.py's dispersion PROXY exactly:
    C_pred (jackknife on our own rendered TARGET groups) vs C_ctrl
    (same jackknife statistic on REAL CONTROL cells chunked into 400-cell
    pseudo-groups) -- the only option at production scale, no real
    perturbed reference available there."""
    group_codes = np.repeat(np.arange(len(targets)), 400)
    n_pred_cells = sum(int((pred.obs["target_gene"] == t).sum()) for t in targets)
    # only use targets with exactly 400 cells (matches production's fixed-400 design)
    mask = np.zeros(pred.n_obs, dtype=bool)
    tcol = pred.obs["target_gene"].to_numpy()
    keep_targets = []
    for t in targets:
        tm = tcol == t
        if tm.sum() == 400:
            mask |= tm
            keep_targets.append(t)
    pred_X = np.asarray(pred.X[mask].todense(), dtype=np.float64)
    codes = np.repeat(np.arange(len(keep_targets)), 400)
    C_pred = jackknife_c(pred_X, codes, len(keep_targets))

    n_ctrl_groups = ntc_dense.shape[0] // 400
    ctrl_codes = np.repeat(np.arange(n_ctrl_groups), 400)[:n_ctrl_groups * 400]
    C_ctrl = jackknife_c(ntc_dense[:n_ctrl_groups * 400], ctrl_codes, n_ctrl_groups)
    valid_p = C_pred[np.isfinite(C_pred) & (C_pred > 0)]
    valid_c = C_ctrl[np.isfinite(C_ctrl) & (C_ctrl > 0)]
    return float(np.median(valid_p) / np.median(valid_c)) if len(valid_p) and len(valid_c) else float("nan")


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    REAL_PATH = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    target_ens = [to_ens(t) for t in targets]
    t_pos = {t: i for i, t in enumerate(targets)}
    self_log2fc = brt.load_orion_self_log2fc(targets)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)
    mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
    base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
    lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

    pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                               [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
    prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
            for r in pairs_df.to_dict("records")
            if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]

    D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
    n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    del D_raw
    gc.collect()
    zp = zr.ZRampParams()
    D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
    D_final = np.clip(D_z, -lfc_bound, lfc_bound)
    del D_z, D
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print(f"[{LINE}] D_final ready", flush=True)

    ntc_dense = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                           dtype=np.int64).astype(np.float64)

    rows = []
    for gamma in GRID:
        pred = render_exact_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                   cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                   disp_shrink=gamma)
        honest = dispersion_ratio(pred, real, targets)
        proxy = proxy_dispersion_ratio(pred, real, targets, ntc_dense)
        calib = proxy / honest if honest else float("nan")
        print(f"disp_shrink={gamma}: honest={honest:.4f} proxy={proxy:.4f} proxy/honest={calib:.4f}", flush=True)
        rows.append((gamma, honest, proxy, calib))
        del pred
        gc.collect()

    print("\n=== SUMMARY ===", flush=True)
    for gamma, honest, proxy, calib in rows:
        print(f"  disp_shrink={gamma}: honest={honest:.4f} proxy={proxy:.4f} calib(proxy/honest)={calib:.4f}",
              flush=True)

    calibs = [r[3] for r in rows]
    mean_calib = float(np.mean(calibs))
    print(f"\nmean calibration factor (proxy/honest) across grid: {mean_calib:.4f} "
          f"(std {np.std(calibs):.4f} -- roughly constant means the proxy has a stable multiplicative bias)",
          flush=True)
    print(f"Production proxy measured 1.4065 at disp_shrink=1.0. If the calibration factor transfers, "
          f"the equivalent HONEST production dispersion would be ~{1.4065 / mean_calib:.4f}", flush=True)

    out = REPO / "reports" / "dispersion_measurement_calibration.md"
    out.write_text(
        f"# Harness-vs-production dispersion measurement calibration ({LINE}, 2026-09-26)\n\n"
        f"honest = dispersion_ratio(pred, real, targets) -- pred vs REAL PERTURBED reference cells "
        f"(only possible at harness scale).\n"
        f"proxy = same jackknife statistic, pred vs REAL CONTROL cells chunked into 400-cell pseudo-groups "
        f"(the only option at production scale, mirrors exact_moment_production_check.py exactly).\n\n"
        f"| disp_shrink | honest | proxy | proxy/honest |\n|---|---|---|---|\n" +
        "\n".join(f"| {g} | {h:.4f} | {p:.4f} | {c:.4f} |" for g, h, p, c in rows) + "\n\n"
        f"Mean calibration factor: {mean_calib:.4f} (std {np.std(calibs):.4f}).\n"
        f"Production proxy measured 1.4065 at disp_shrink=1.0 (reports/exact_moment_production_check.md). "
        f"If this calibration factor transfers to production scale, the equivalent HONEST production "
        f"dispersion at disp_shrink=1.0 would be approximately {1.4065 / mean_calib:.4f}.\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
