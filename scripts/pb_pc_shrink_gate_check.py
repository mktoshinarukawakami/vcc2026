"""Harness pre-submission checks for "strong pseudo-count shrinkage,
PSEUDOBULK TARGET ONLY" (2026-09-28 user spec) -- tomorrow's 2 candidate
slots.

Base: self-best "initial d" (IPF, CPM=0.6/pb=0.2, anti_share lambda=0.75
on the pseudobulk target). Change: the pseudobulk target's underlying vote
is rebuilt with a much larger reference pseudo-count (pc=3e5 slot A, or
pc=1e6 slot B) instead of the current pc=1e5 -- same 3 sources (K562-GWPS,
Orion HCT116, Orion HEK293T), same z-ramp/clip/promoter-override/
anti_share(0.75) pipeline. mean-of-CPM's D stays EXACTLY the current
self-best D_final (pc=1e5, untouched).

Rationale (user): pc=1e6 and SE^2-shrinkage were rejected historically
because they collapsed the DE side (n_pred drop, clip going inert, FID
worse) -- see `reports/self_best_checksums.md`'s "pc axis CLOSED at
pc=1e5" section. Pseudobulk-only sidesteps that entirely (DE metrics read
mean-of-CPM, untouched). And historically pc=3e4->1e5 improved BOTH real
PDS and MSE (`reports/self_best_checksums.md`'s 2026-09-08/09 sections) --
there may be room to push pseudobulk's shrinkage further even though the
CPM/DE axis is already closed at 1e5.

`vote_weight_sweep.PC` is a bare module-global consumed by
`build_D_variant` -> `rpt.load_sources(..., pseudo_count=PC)` /
`brt.load_orion_delta_arrays(pseudo_count=PC)` -- monkeypatched here
per-call (no caching keyed by pseudo_count in either loader, confirmed
safe to vary within one process, same pattern `marson_source_sweep.py`
already uses for its own per-call config variation).

Checks (1) mean-of-CPM invariance, (2) difference-space pseudobulk
cosine, (4) pseudobulk delta NORM shrinkage vs the pc=1e5 baseline
(recorded for amplitude re-tuning later, not gated). (3) 3-context
production convergence is deferred to the production build.

CLI: uv run --no-sync python scripts/pb_pc_shrink_gate_check.py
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
import vote_weight_sweep as vws  # noqa: E402
from dual_moment_emitter import desired_profile, render_dual_moment  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
ANTI_SHARE_LAMBDA = 0.75
PC_CANDIDATES = [3e5]  # 2026-09-28: today's slot A only; 1e6 dropped from today's plan


def realized_mean_cpm_per_target(pred, targets):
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


def build_pb_D(pc, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, n_real_est_template,
               mean_c, var_c, base_gate, zp, lfc_bound, prom, self_log2fc):
    vws.PC = pc
    D_pc, D_pc_raw = vws.build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
    n_real_pc = n_pred_vec(D_pc_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    D_z_pc, diag_pc = zramp_delta_matrix_fast(D_pc.copy(), targets, gene_pos, ctrl_X, n_real_pc, zp, rpt.ZRAMP_SEED)
    D_final_pc = np.clip(D_z_pc, -lfc_bound, lfc_bound)
    for ti, gi, dist in prom:
        D_final_pc[ti, gi] = -1.4 if dist <= 1000 else -0.7
    D_pb_pc, ashare_diag = rpt.anti_share(D_final_pc, ANTI_SHARE_LAMBDA)
    return D_pb_pc, D_final_pc, diag_pc, ashare_diag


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
    zp = zr.ZRampParams()

    # CPM target + baseline pseudobulk target -- current self-best recipe (pc=1e5), UNCHANGED
    vws.PC = 1e5
    D_final, D_raw = vws.build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
    n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    D_z, diag = zramp_delta_matrix_fast(D_final.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
    D_final = np.clip(D_z, -lfc_bound, lfc_bound)
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    D_pb_base, _ = rpt.anti_share(D_final, ANTI_SHARE_LAMBDA)
    print(f"[{LINE}] CPM/baseline-pb D_final ready (pc=1e5), n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)
    base_norm = np.linalg.norm(D_pb_base, axis=1)

    bulk_p_base = ctrl_X.sum(0) / ctrl_X.sum()
    results = {}
    for pc in PC_CANDIDATES:
        print(f"\n=== pc={pc:.0g} ===", flush=True)
        D_pb_new, D_final_pc, diag_pc, ashare_diag = build_pb_D(
            pc, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, n_real_est,
            mean_c, var_c, base_gate, zp, lfc_bound, prom, self_log2fc)
        print(f"  n_hat_mean={diag_pc['n_hat_mean']:.1f}, anti_share norm_drift_median="
              f"{ashare_diag['norm_drift_median']:.6f}", flush=True)
        new_norm = np.linalg.norm(D_pb_new, axis=1)
        shrink_ratio = new_norm / np.maximum(base_norm, 1e-12)
        print(f"  pseudobulk delta norm ratio vs pc=1e5 baseline: median={np.median(shrink_ratio):.4f} "
              f"p10={np.percentile(shrink_ratio,10):.4f} p90={np.percentile(shrink_ratio,90):.4f}", flush=True)

        print("  rendering baseline (pc=1e5)...", flush=True)
        pred_base = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                       cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                       D_pseudobulk=D_pb_base)
        mc_base = realized_mean_cpm_per_target(pred_base, targets)
        del pred_base
        gc.collect()

        print(f"  rendering pc={pc:.0g} candidate...", flush=True)
        pred_new = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                      cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                      D_pseudobulk=D_pb_new)

        mc_new = realized_mean_cpm_per_target(pred_new, targets)
        common = [t for t in targets if t in mc_base and t in mc_new]
        cos1 = np.array([float(np.dot(mc_base[t], mc_new[t]) /
                              (np.linalg.norm(mc_base[t]) * np.linalg.norm(mc_new[t]) + 1e-30))
                         for t in common])
        print(f"  [1] mean-of-CPM cosine: min={cos1.min():.6f} median={np.median(cos1):.6f}", flush=True)

        cos2 = []
        for i, t in enumerate(targets):
            mask = (pred_new.obs["target_gene"] == t).to_numpy()
            if mask.sum() == 0:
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
            a, b = realized_pb - bulk_p_base, Bt - bulk_p_base
            cos2.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30)))
        cos2 = np.array(cos2)
        print(f"  [2] diff-space pseudobulk cosine: min={cos2.min():.6f} median={np.median(cos2):.6f}", flush=True)

        del pred_new
        gc.collect()

        results[pc] = dict(cos1_min=float(cos1.min()), cos1_median=float(np.median(cos1)),
                           cos2_min=float(cos2.min()), cos2_median=float(np.median(cos2)),
                           shrink_median=float(np.median(shrink_ratio)),
                           shrink_p10=float(np.percentile(shrink_ratio, 10)),
                           shrink_p90=float(np.percentile(shrink_ratio, 90)))

    out = REPO / "reports" / "pb_pc_shrink_gate_check.md"
    lines_txt = [f"# Pseudobulk-only pc-shrinkage candidates: harness gate checks ({LINE}, 2026-09-28)\n"]
    for pc, r in results.items():
        lines_txt.append(
            f"\n## pc={pc:.0g}\n"
            f"1. mean-of-CPM cosine: min={r['cos1_min']:.6f} median={r['cos1_median']:.6f}\n"
            f"2. diff-space pseudobulk cosine: min={r['cos2_min']:.6f} median={r['cos2_median']:.6f}\n"
            f"4. pseudobulk delta norm ratio vs pc=1e5: median={r['shrink_median']:.4f} "
            f"p10={r['shrink_p10']:.4f} p90={r['shrink_p90']:.4f}\n"
        )
    Path(out).write_text("".join(lines_txt))
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
