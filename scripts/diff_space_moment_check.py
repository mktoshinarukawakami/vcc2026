"""Problem 1 diagnosis (2026-09-26 user spec): the "station hotel" real-LB
regression dropped BOTH PDS and MSE despite the pre-submission checks
showing overall-profile pseudobulk cosine >0.999 at both harness and
production scale. User's hypothesis: that overall cosine is dominated by
the control's own high-CPM genes and CANNOT detect a broken small delta
(pseudobulk amplitude is only 0.2) -- the real test is the DIFFERENCE-SPACE
cosine, no reference needed:

    cos(realized_pseudobulk - control, target_pseudobulk - control)

measured for IPF vs the exact-moment emitter (both the OLD/buggy pipeline
that was actually submitted, and the NEW pipeline with
`emit_integer_counts` -- row-preserving stochastic round + IPF's own
`repair_bulk_totals` -- swapped in, per user instruction "IPF の厳密な列合計
の修正を新レンダラにも入れてください").

Also reports the fraction of (cell, gene) entries where the exact-moment
closed-form tilt's unclipped multiplier (alpha + beta*z) was negative
(i.e. clipped to 0) -- the user's second diagnostic ask.

CLI: uv run --no-sync python scripts/diff_space_moment_check.py
"""
from __future__ import annotations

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
from dual_moment_emitter import (desired_profile, seed_for, render_dual_moment)  # noqa: E402
from exact_moment_emitter import (exact_moment_counts as exact_moment_counts_new,
                                  emit_integer_counts, render_exact_moment)  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_AMPLITUDE_ABS = 0.2
PB_AMPLITUDE_RATIO = PB_AMPLITUDE_ABS / 0.6
CPM_AMPLITUDE = 1.0


def old_exact_moment_pipeline(c0, lib, P, B, seed):
    """Reproduces EXACTLY the pre-fix exact_moment_emitter pipeline that
    was actually submitted as "station hotel": closed-form alpha/beta
    solve (same as the fixed version), then a per-row multiplicative
    rescale back to the original library size, then independent
    per-element Bernoulli stochastic rounding (NOT row/column preserving).
    Kept here (not in exact_moment_emitter.py, which has been fixed
    in-place) purely for this before/after comparison."""
    N = c0.shape[0]
    lib = np.maximum(lib, 1.0)
    z = lib / lib.mean()
    inv_lib = 1.0 / lib
    S00 = (c0 * inv_lib[:, None]).sum(0)
    S01 = (c0 * (z * inv_lib)[:, None]).sum(0)
    S10 = c0.sum(0)
    S11 = (c0 * z[:, None]).sum(0)
    L = lib.sum()
    rhs1, rhs2 = N * P, L * B
    det = S00 * S11 - S01 * S10
    safe = np.abs(det) > 1e-12
    alpha, beta = np.ones_like(P), np.zeros_like(P)
    alpha[safe] = (rhs1[safe] * S11[safe] - rhs2[safe] * S01[safe]) / det[safe]
    beta[safe] = (S00[safe] * rhs2[safe] - S10[safe] * rhs1[safe]) / det[safe]
    mult = np.maximum(alpha[None, :] + beta[None, :] * z[:, None], 0.0)
    c = c0 * mult
    row_sum = c.sum(1)
    scale = np.where(row_sum > 0, lib / np.maximum(row_sum, 1e-9), 1.0)
    c = c * scale[:, None]
    rng = np.random.default_rng(seed)
    floor = np.floor(c)
    frac = c - floor
    return (floor + (rng.random(c.shape) < frac)).astype(np.int32)


def render_exact_moment_old(real, targets, genes, gene_pos, D, self_log2fc, seed, *,
                            n_cells_out=400, cpm_amplitude=1.0, pseudobulk_amplitude=1.0):
    import scipy.sparse as sp
    import pandas as pd
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.int64)
    n_ctrl = ntc_X.shape[0]
    lib_all = ntc_X.sum(axis=1).astype(np.float64)
    mean_p = (ntc_X / np.maximum(lib_all[:, None], 1)).mean(axis=0)
    mean_p = mean_p / mean_p.sum()
    bulk = ntc_X.sum(axis=0).astype(np.float64)
    bulk_p = bulk / bulk.sum()
    blocks = [sp.csr_matrix(ntc_X.astype(np.int32))]
    tcol = ["non-targeting"] * n_ctrl
    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        if n == 0:
            continue
        gi = gene_pos.get(pert)
        d_row = D[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(pert, 0.0)
        d_cpm, d_pb = cpm_amplitude * d_row, pseudobulk_amplitude * d_row
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        P = desired_profile(mean_p, d_cpm, clip=clip_cpm)
        Bt = desired_profile(bulk_p, d_pb, clip=clip_pb)
        n_out = n if n != n_cells_out else n_cells_out
        rng = np.random.default_rng(seed_for(pert, seed))
        idx = rng.choice(n_ctrl, size=n_out, replace=True)
        c0 = ntc_X[idx].astype(np.float64)
        lib = lib_all[idx]
        counts = old_exact_moment_pipeline(c0, lib, P, Bt, seed_for(pert, seed + 7))
        blocks.append(sp.csr_matrix(counts))
        tcol += [pert] * n_out
    X = sp.vstack(blocks, format="csr")
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tcol}), var=pd.DataFrame(index=genes))


def diff_space_cosines(pred, targets, genes, gene_pos, D_final, self_log2fc, bulk_p_base):
    cos_list, tgt_list = [], []
    for i, t in enumerate(targets):
        mask_t = (pred.obs["target_gene"] == t).to_numpy()
        n = int(mask_t.sum())
        if n == 0:
            continue
        block = np.asarray(pred.X[mask_t].todense(), dtype=np.float64)
        realized_pb = block.sum(0) / max(block.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_final[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = PB_AMPLITUDE_RATIO * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        a = realized_pb - bulk_p_base
        b = Bt - bulk_p_base
        cos = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))
        cos_list.append(cos)
        tgt_list.append(t)
    return np.array(cos_list), tgt_list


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
    print(f"[{LINE}] D_final ready, n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

    ntc_X_i = ctrl_X
    bulk_p_base = ntc_X_i.sum(0) / ntc_X_i.sum()

    print("rendering IPF (dual-moment)...", flush=True)
    pred_ipf = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                  cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO)
    cos_ipf, _ = diff_space_cosines(pred_ipf, targets, genes, gene_pos, D_final, self_log2fc, bulk_p_base)
    print(f"  IPF diff-space bulk cosine: min={cos_ipf.min():.4f} median={np.median(cos_ipf):.4f}", flush=True)
    del pred_ipf

    print("rendering exact-moment OLD (as submitted, station hotel)...", flush=True)
    pred_old = render_exact_moment_old(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                       cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO)
    cos_old, _ = diff_space_cosines(pred_old, targets, genes, gene_pos, D_final, self_log2fc, bulk_p_base)
    print(f"  exact-moment OLD diff-space bulk cosine: min={cos_old.min():.4f} median={np.median(cos_old):.4f}",
          flush=True)
    del pred_old

    print("rendering exact-moment NEW (repair_bulk_totals fix)...", flush=True)
    diag_collector = []
    pred_new = render_exact_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                   cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                   diag_collector=diag_collector)
    cos_new, _ = diff_space_cosines(pred_new, targets, genes, gene_pos, D_final, self_log2fc, bulk_p_base)
    print(f"  exact-moment NEW diff-space bulk cosine: min={cos_new.min():.4f} median={np.median(cos_new):.4f}",
          flush=True)
    neg_fracs = np.array([d["mult_negative_frac"] for d in diag_collector])
    print(f"  mult_negative_frac (fraction of (cell,gene) entries clipped from negative to 0): "
          f"median={np.median(neg_fracs):.4f} p90={np.percentile(neg_fracs, 90):.4f} "
          f"max={neg_fracs.max():.4f}", flush=True)

    out = REPO / "reports" / "diff_space_moment_check.md"
    out.write_text(
        f"# Problem 1 diagnosis: pseudobulk difference-space cosine (2026-09-26, {LINE})\n\n"
        f"cos(realized_pseudobulk - control, target_pseudobulk - control), no reference needed.\n"
        f"pseudobulk_amplitude={PB_AMPLITUDE_ABS} (ratio {PB_AMPLITUDE_RATIO:.4f}), matches \"station hotel\"/\"yakisoba\".\n\n"
        f"| emitter | min cosine | median cosine |\n|---|---|---|\n"
        f"| IPF (dual-moment) | {cos_ipf.min():.4f} | {np.median(cos_ipf):.4f} |\n"
        f"| exact-moment OLD (as submitted, \"station hotel\") | {cos_old.min():.4f} | {np.median(cos_old):.4f} |\n"
        f"| exact-moment NEW (repair_bulk_totals fix) | {cos_new.min():.4f} | {np.median(cos_new):.4f} |\n\n"
        f"mult_negative_frac (exact-moment closed-form tilt, fraction of (cell,gene) entries where the "
        f"unclipped alpha+beta*z multiplier was negative): median={np.median(neg_fracs):.4f} "
        f"p90={np.percentile(neg_fracs, 90):.4f} max={neg_fracs.max():.4f}\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
