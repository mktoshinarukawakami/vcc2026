"""Fix (2026-10-07): re-render context B with the CORRECT sequential RNG seed position
(A's 300 draws replayed first), for the k=200 variant of the B/claim~=0.95 rule, base mctx-b095.
Context A is reused from slot A (correctly seeded, already verified). Context C is reused from
the already-built mctx-b095-k200 h5ad (rendered in this session with the correct replayed seed
position). Only B is rendered here, then all three are concatenated fresh.
"""
from __future__ import annotations
import gc, os, sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from build_v11_dualmoment_render import render_context  # noqa: E402
from collapse_test_contextA import collapse_untested  # noqa: E402
from pair_swap_full_build_and_breakdown import run_de, npred_stats, CONTEXT_ROWS  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
CPM_TAG = bv.CPM_TAG
SEED = bv.SEED
K_COLLAPSE = 200
M_B_START = 1.595  # starting estimate, reused from slot A's own measurement; verified below
SLOTA_H5AD = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_slotA-k200-m-perctx/prediction_v11_topline.h5ad"
K200_H5AD = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/prediction_v11_topline.h5ad"
OUT_DIR = REPO / "data" / "interim" / (
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200")


def pb_k0(ctx):
    return np.load(REPO / "data" / "interim" / f"v11_D_pb_{ctx}_nb50.npy"), None


def render_and_collapse_B(m_b, genes, perts, gene_pos, n_genes, self_log2fc, excl_col, w,
                          c_ctrl_by_ctx, rng_master):
    ctx = "B"
    d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_{CPM_TAG}.npy")
    D_pb, _ = pb_k0(ctx)
    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    untested = ntc_cpm < 5.0
    bulk_p_base = ntc_sum / ntc_sum.sum()
    X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                              cpm_amplitude=1.0, pseudobulk_amplitude=bv.PB_RATIO * m_b,
                              D_pseudobulk=D_pb)
    print(f"  [B] rendered at m={m_b} (reuse={reuse})", flush=True)

    rng_c = np.random.default_rng(SEED + 1000 + ord(ctx))
    pieces, pb_max, lib_rel, cpm_cos_list = [], 0.0, [], []
    for i, t in enumerate(perts):
        block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
        mask = untested.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            mask[gi] = False
        new = collapse_untested(block, mask, K_COLLAPSE, rng_c)
        pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
        lib_rel.append(np.abs(new.sum(axis=1) / np.maximum(block.sum(axis=1), 1) - 1).max())
        cpm_b_ = (block / np.maximum(block.sum(axis=1, keepdims=True), 1) * 1e6).mean(axis=0)
        cpm_a_ = (new / np.maximum(new.sum(axis=1, keepdims=True), 1) * 1e6).mean(axis=0)
        cpm_cos_list.append(float(np.dot(cpm_a_, cpm_b_) / (np.linalg.norm(cpm_a_) * np.linalg.norm(cpm_b_) + 1e-30)))
        pieces.append(sp.csr_matrix(new.astype(np.int32)))
    X2 = sp.vstack(pieces, format="csr")
    del pieces, X
    gc.collect()
    print(f"  [B] collapse: pb max diff={pb_max:.3g}, max lib rel change={max(lib_rel):.4f}, "
          f"mean-of-CPM cos min={min(cpm_cos_list):.6f}", flush=True)

    cos = []
    for i, t in enumerate(perts):
        realized = np.asarray(X2[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
        realized /= max(realized.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_pb[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = bv.PB_RATIO * m_b * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        av, bvv = realized - bulk_p_base, Bt - bulk_p_base
        cos.append(float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30)))
    cos = np.array(cos)

    from cell_eval2 import moments as ce_moments
    codes = np.repeat(np.arange(300), 400)
    C_pred = ce_moments.jackknife_correction(X2, codes, 300, bv.TS)
    mu = np.zeros((300, n_genes))
    for i in range(300):
        mu[i] = bv.bulk_lognorm_means_sparse(X2[i * 400:(i + 1) * 400])
    B_m = bv.across_pert_budget(mu, excl_col, w)
    pred_term = np.minimum(C_pred, c_ctrl_by_ctx[ctx])
    claim_m = float((pred_term * w).sum())
    raw_ratio = B_m / claim_m if claim_m > 0 else float("nan")
    print(f"  [B] B={B_m:.6f} claim={claim_m:.6f} B/claim={raw_ratio:.4f}", flush=True)

    df = run_de(ctrl_X, X2, perts, genes)
    s, stats = npred_stats(df, perts)
    print(f"  [B] n_pred={stats}", flush=True)
    del ctrl_X, d_cpm, D_pb, mu, C_pred, df
    gc.collect()
    return X2, cos, B_m, claim_m, raw_ratio


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    var = pd.DataFrame(index=genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)
    tgt_col = [p for p in perts for _ in range(bv.CELLS_PER_PERT)]

    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    c_ctrl_by_ctx = bv.compute_c_ctrl()

    rng_master = np.random.default_rng(SEED)
    for _ in perts:  # replay context A's 300 draws so B starts at the CORRECT sequential position
        rng_master.integers(0, 2**31 - 1)

    print("\n===== context B (correct-seed re-render, Render 1, m=1.595) =====", flush=True)
    X2, cos, B_m, claim_m, ratio = render_and_collapse_B(M_B_START, genes, perts, gene_pos, n_genes,
                                                          self_log2fc, excl_col, w, c_ctrl_by_ctx, rng_master)
    report = [f"# k=200 context B re-render (correct seed), base mctx-b095 (2026-10-07)\n"]
    report.append(f"\nRender 1 (m={M_B_START}): B={B_m:.6f} claim={claim_m:.6f} B/claim={ratio:.4f} "
                  f"diff-cos min={cos.min():.6f}\n")
    if abs(ratio - 0.95) / 0.95 > 0.01:
        m_new = M_B_START * (0.95 / ratio) ** 0.5
        print(f"  outside 1% tolerance of 0.95 -> Render 2 at m={m_new:.4f}", flush=True)
        # must restart rng_master at the same replayed position for a clean Render 2
        rng_master2 = np.random.default_rng(SEED)
        for _ in perts:
            rng_master2.integers(0, 2**31 - 1)
        X2, cos, B_m, claim_m, ratio = render_and_collapse_B(m_new, genes, perts, gene_pos, n_genes,
                                                              self_log2fc, excl_col, w, c_ctrl_by_ctx, rng_master2)
        report.append(f"\nRender 2 (m={m_new:.4f}): B={B_m:.6f} claim={claim_m:.6f} B/claim={ratio:.4f} "
                      f"diff-cos min={cos.min():.6f}\n")
    (REPO / "reports" / "mctx_b095_k200_fixB.md").write_text("\n".join(report))

    if ratio > 1.0:
        print("GATE FAILED: B/claim>1 in B, not writing output", flush=True)
        raise SystemExit(2)

    obs = pd.DataFrame({"target_gene": tgt_col, "context": "B"},
                       index=[f"B_{j}" for j in range(X2.shape[0])])
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pp_b = OUT_DIR / "_part_B_fixed.h5ad"
    ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(pp_b)
    del X2
    gc.collect()

    print("\nextracting context A (slot A, reused) and context C (already correctly re-rendered)...", flush=True)
    slotA = ad.read_h5ad(SLOTA_H5AD, backed="r")
    r0, r1 = CONTEXT_ROWS["A"]
    Xa = slotA.X[r0:r1].tocsr()
    obs_a = pd.DataFrame({"target_gene": tgt_col, "context": "A"}, index=[f"A_{j}" for j in range(Xa.shape[0])])
    pp_a = OUT_DIR / "_part_A.h5ad"
    ad.AnnData(X=Xa, obs=obs_a, var=var).write_h5ad(pp_a)
    del Xa
    slotA.file.close()

    k200 = ad.read_h5ad(K200_H5AD, backed="r")
    r0, r1 = CONTEXT_ROWS["C"]
    Xc = k200.X[r0:r1].tocsr()
    obs_c = pd.DataFrame({"target_gene": tgt_col, "context": "C"}, index=[f"C_{j}" for j in range(Xc.shape[0])])
    pp_c = OUT_DIR / "_part_C.h5ad"
    ad.AnnData(X=Xc, obs=obs_c, var=var).write_h5ad(pp_c)
    del Xc
    k200.file.close()
    gc.collect()

    out_path = OUT_DIR / "prediction_v11_topline_fixed.h5ad"
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(pp_a), str(pp_b), str(pp_c)], str(out_path), axis=0)
    for p in (pp_a, pp_b, pp_c):
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
