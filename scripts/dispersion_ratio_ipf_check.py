"""IPF dispersion-ratio check (2026-09-21 user spec, item 3).

Hypothesis: the pre-IPF dispersion ratio (C_pred/C_real jackknife
correction) was ~0.985-1.020 (well-calibrated). If IPF has driven it well
below 1, that's a common root cause for both the MSE regression
(2.238->3.023 after IPF adoption) and the n_pred overcalling (62% calling
rate) -- an under-dispersed prediction population inflates both a
pseudobulk-variance-sensitive MSE correction AND per-gene Wilcoxon power.

Renders Jurkat TWICE from the SAME current-production D (v5_k562w3,
combine_vote, ctrl_cov_deflate, anti_share, gram_deflate, shrink 0.6),
SAME seed: once with render_light (pre-IPF, uniform-multiplicative --
what the 0.985/1.020 baseline was measured on), once with
render_dual_moment (current IPF). Reports dispersion_ratio for both.

CLI: uv run --no-sync python scripts/dispersion_ratio_ipf_check.py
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
from promoter_override_sweep import render_light  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101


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
    del D_z
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print(f"[{LINE}] D_final ready, n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

    print("rendering with render_light (pre-IPF)...", flush=True)
    pred_light = render_light(real, targets, genes, gene_pos, D_final, self_log2fc, SEED)
    dr_light = dispersion_ratio(pred_light, real, targets)
    print(f"  dispersion_ratio (pre-IPF, render_light): {dr_light:.4f}", flush=True)
    del pred_light
    gc.collect()

    print("rendering with render_dual_moment (current IPF)...", flush=True)
    pred_ipf = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED)
    dr_ipf = dispersion_ratio(pred_ipf, real, targets)
    print(f"  dispersion_ratio (IPF): {dr_ipf:.4f}", flush=True)
    del pred_ipf
    gc.collect()

    out = REPO / "reports" / "dispersion_ratio_ipf_check.md"
    out.write_text(
        f"# Dispersion ratio: pre-IPF vs IPF (2026-09-21)\n\n"
        f"Jurkat, {FUSION_CFG}, same D_final, same seed.\n\n"
        f"- render_light (pre-IPF): {dr_light:.4f}\n"
        f"- render_dual_moment (IPF): {dr_ipf:.4f}\n\n"
        f"Reference (pre-IPF era baseline): ~0.985-1.020.\n"
    )
    print(f"\nwritten {out}")


if __name__ == "__main__":
    main()
