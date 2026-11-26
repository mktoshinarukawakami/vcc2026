"""Pre-submission gate checks for "Tikhonov whitening on the pseudobulk
target, lambda=0.01" (2026-09-27 user spec), stacked ON TOP of the current
self-best "initial d" (IPF, CPM 0.6/pseudobulk 0.2, anti_share lambda=0.75
already applied to the pseudobulk target). Change: D_pseudobulk_new =
tikhonov_whiten(anti_share(D_final, 0.75), lam=0.01) -- mean-of-CPM
(D_final, CPM target) stays completely untouched.

Same 3 gates as the anti_share candidate
(reports/pb_lambda075_gate_check.md): (1) realized mean-of-CPM invariance,
(2) difference-space pseudobulk cosine (mandatory since the exact-moment
-emitter lesson: overall-profile cosine cannot detect a broken small
delta), (3) 3-context IPF convergence (checked via the production build
itself).

CLI: uv run --no-sync python scripts/pb_tikhonov_gate_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from dual_moment_emitter import desired_profile, render_dual_moment  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
ANTI_SHARE_LAMBDA = 0.75
TIKHONOV_LAMBDA = 0.01


def realized_mean_cpm_per_target(pred, targets, gene_pos):
    out = {}
    for t in targets:
        mask = (pred.obs["target_gene"] == t).to_numpy()
        n = int(mask.sum())
        if n == 0:
            continue
        block = np.asarray(pred.X[mask].todense(), dtype=np.float64)
        lib = block.sum(1, keepdims=True)
        out[t] = (block / np.maximum(lib, 1)).mean(0)
    return out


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
    zp = zr.ZRampParams()
    D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
    D_final = np.clip(D_z, -lfc_bound, lfc_bound)
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print(f"[{LINE}] D_final ready", flush=True)

    D_pb_base, ashare_diag = rpt.anti_share(D_final, ANTI_SHARE_LAMBDA)
    print(f"anti_share lambda={ANTI_SHARE_LAMBDA} (self-best baseline): "
          f"norm_drift_median={ashare_diag['norm_drift_median']:.6f}", flush=True)
    D_pb_new, tik_diag = rpt.tikhonov_whiten(D_pb_base, TIKHONOV_LAMBDA)
    print(f"tikhonov_whiten lambda={TIKHONOV_LAMBDA}: mean_s2={tik_diag['mean_s2']:.6f} "
          f"row_norm_ratio median={tik_diag['row_norm_ratio_median']:.6f} "
          f"p99={tik_diag['row_norm_ratio_p99']:.6f}", flush=True)
    print(f"|D_pb_base| p99={np.percentile(np.abs(D_pb_base), 99):.4f}  "
          f"|D_pb_new| p99={np.percentile(np.abs(D_pb_new), 99):.4f}", flush=True)

    print("\nrendering self-best baseline (anti_share only)...", flush=True)
    pred_base = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                   cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                   D_pseudobulk=D_pb_base)
    mc_base = realized_mean_cpm_per_target(pred_base, targets, gene_pos)
    del pred_base
    gc.collect()

    print("rendering new candidate (anti_share + tikhonov_whiten)...", flush=True)
    pred_new = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                  cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                  D_pseudobulk=D_pb_new)

    # check 1: realized mean-of-CPM invariance (baseline vs new, same seed)
    mc_new = realized_mean_cpm_per_target(pred_new, targets, gene_pos)
    common = [t for t in targets if t in mc_base and t in mc_new]
    cos1 = []
    for t in common:
        a, b = mc_base[t], mc_new[t]
        cos1.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30)))
    cos1 = np.array(cos1)
    worst_idx = np.argsort(cos1)[:8]
    print(f"\n[1] realized mean-of-CPM cosine (baseline vs new), n={len(common)}: "
          f"min={cos1.min():.6f} median={np.median(cos1):.6f} mean={cos1.mean():.6f}", flush=True)
    for i in worst_idx:
        print(f"      {common[i]:14s} cosine={cos1[i]:.6f}", flush=True)

    # check 2: diff-space pseudobulk cosine for the NEW target
    bulk_p_base = ctrl_X.sum(0) / ctrl_X.sum()
    cos2 = []
    for i, t in enumerate(targets):
        mask = (pred_new.obs["target_gene"] == t).to_numpy()
        n = int(mask.sum())
        if n == 0:
            continue
        block = np.asarray(pred_new.X[mask].todense(), dtype=np.float64)
        realized_pb = block.sum(0) / max(block.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row_pb = D_pb_new[i].copy()
        if gi is not None:
            d_row_pb[gi] = self_log2fc.get(t, 0.0)
        d_pb = PB_AMPLITUDE_RATIO * d_row_pb
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        a = realized_pb - bulk_p_base
        b = Bt - bulk_p_base
        cos2.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30)))
    cos2 = np.array(cos2)
    print(f"\n[2] diff-space pseudobulk cosine (IPF, new candidate vs its own target): "
          f"min={cos2.min():.6f} median={np.median(cos2):.6f}", flush=True)

    out = REPO / "reports" / "pb_tikhonov_gate_check.md"
    out.write_text(
        f"# Pre-submission gate checks: Tikhonov whitening (pseudobulk, lambda={TIKHONOV_LAMBDA}) "
        f"on top of anti_share lambda={ANTI_SHARE_LAMBDA} ({LINE}, 2026-09-27)\n\n"
        f"tikhonov_whiten diag: mean_s2={tik_diag['mean_s2']:.6f}, "
        f"row_norm_ratio median={tik_diag['row_norm_ratio_median']:.6f} "
        f"p99={tik_diag['row_norm_ratio_p99']:.6f}\n"
        f"|D_pb_base| p99={np.percentile(np.abs(D_pb_base), 99):.4f}  "
        f"|D_pb_new| p99={np.percentile(np.abs(D_pb_new), 99):.4f}\n\n"
        f"1. realized mean-of-CPM cosine (baseline vs new, same seed, n={len(common)}): "
        f"min={cos1.min():.6f} median={np.median(cos1):.6f} mean={cos1.mean():.6f}\n"
        f"   worst 8: " + ", ".join(f"{common[i]}={cos1[i]:.6f}" for i in worst_idx) + "\n"
        f"2. diff-space pseudobulk cosine (new candidate vs its own target): "
        f"min={cos2.min():.6f} median={np.median(cos2):.6f}\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
