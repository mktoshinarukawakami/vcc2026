"""k=200 variant of the B/claim~=0.95 rule, base = mctx-b095 (2026-10-07).
Reuses slot A's context A and B renders (their measured B/claim, 0.9524 and 0.9505, are already
within tolerance of 0.95 and were built with the SAME pb direction/CPM/SVD-4/vote/pseudocount/
neighbour-cap/seeds). Only context C is re-rendered, at the corrected m=1.6607 (from slot A's own
measured B=0.256591/claim=0.263920 at m=1.68, B/claim=0.9722 -> m_new = 1.68*sqrt(0.95/0.9722)).
"""
from __future__ import annotations
import gc, sys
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
M_C = 1.6607
SLOTA_H5AD = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_slotA-k200-m-perctx/prediction_v11_topline.h5ad"
OUT_DIR = REPO / "data" / "interim" / (
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200")


def pb_k0(ctx):
    return np.load(REPO / "data" / "interim" / f"v11_D_pb_{ctx}_nb50.npy"), None


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    var = pd.DataFrame(index=genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tgt_col = [p for p in perts for _ in range(bv.CELLS_PER_PERT)]
    part_paths = []
    report = [f"# k=200 variant of B/claim~=0.95 (base mctx-b095), context A/B reused from slot A, C rebuilt at m={M_C}\n"]
    out_md = REPO / "reports" / "mctx_b095_k200_build.md"
    out_md.write_text("\n".join(report))

    print("extracting context A and B from slot A h5ad (reused, not re-rendered)...", flush=True)
    slotA = ad.read_h5ad(SLOTA_H5AD, backed="r")
    for ctx in ("A", "B"):
        r0, r1 = CONTEXT_ROWS[ctx]
        Xc = slotA.X[r0:r1].tocsr()
        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(Xc.shape[0])])
        pp = OUT_DIR / f"_part_{ctx}.h5ad"
        ad.AnnData(X=Xc, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        print(f"  reused context {ctx}: {Xc.shape}", flush=True)
        del Xc
        gc.collect()
    slotA.file.close()
    report.append("\n## context A (reused from slot A): B=0.222632 claim=0.233762 B/claim=0.9524 (m=1.54)\n")
    report.append("\n## context B (reused from slot A): B=0.225797 claim=0.237551 B/claim=0.9505 (m=1.595, retry render)\n")
    out_md.write_text("\n".join(report))

    print("\ncomputing self_log2fc...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    c_ctrl_by_ctx = bv.compute_c_ctrl()

    rng_master = np.random.default_rng(SEED)
    # advance the rng exactly as the full A/B/C build would have (A and B consume rng draws
    # even though we reuse their rendered output) -- render_context calls rng_master.integers
    # once per target via its own internal rng streams, so replaying A and B's rng consumption
    # keeps context C's seed stream IDENTICAL to a from-scratch 3-context run.
    for ctx in ("A", "B"):
        for _ in perts:
            rng_master.integers(0, 2**31 - 1)

    ctx = "C"
    print(f"\n===== context {ctx} (rebuilt, m={M_C}) =====", flush=True)
    d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_{CPM_TAG}.npy")
    D_pb, _ = pb_k0(ctx)
    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    untested = ntc_cpm < 5.0
    print(f"  untested genes: {untested.sum()}/{n_genes}", flush=True)
    bulk_p_base = ntc_sum / ntc_sum.sum()
    X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                              cpm_amplitude=1.0, pseudobulk_amplitude=bv.PB_RATIO * M_C,
                              D_pseudobulk=D_pb)
    print(f"  rendered (reuse={reuse})", flush=True)

    rng_c = np.random.default_rng(SEED + 1000 + ord(ctx))
    pieces = []
    pb_max = 0.0
    lib_rel = []
    cpm_cos_list = []
    for i, t in enumerate(perts):
        block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
        mask = untested.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            mask[gi] = False
        new = collapse_untested(block, mask, K_COLLAPSE, rng_c)
        pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
        lib_rel.append(np.abs(new.sum(axis=1) / np.maximum(block.sum(axis=1), 1) - 1).max())
        cpm_b = (block / np.maximum(block.sum(axis=1, keepdims=True), 1) * 1e6).mean(axis=0)
        cpm_a = (new / np.maximum(new.sum(axis=1, keepdims=True), 1) * 1e6).mean(axis=0)
        cpm_cos_list.append(float(np.dot(cpm_a, cpm_b) / (np.linalg.norm(cpm_a) * np.linalg.norm(cpm_b) + 1e-30)))
        pieces.append(sp.csr_matrix(new.astype(np.int32)))
    X2 = sp.vstack(pieces, format="csr")
    del pieces, X
    gc.collect()
    print(f"  collapse done: pb max diff={pb_max:.3g}, max lib rel change={max(lib_rel):.4f}, "
          f"mean-of-CPM cos min={min(cpm_cos_list):.6f}", flush=True)

    cos = []
    for i, t in enumerate(perts):
        realized = np.asarray(X2[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
        realized /= max(realized.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_pb[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = bv.PB_RATIO * M_C * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        av, bvv = realized - bulk_p_base, Bt - bulk_p_base
        cos.append(float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30)))
    cos = np.array(cos)

    from cell_eval2 import moments as ce_moments  # noqa: E402
    codes = np.repeat(np.arange(300), 400)
    C_pred = ce_moments.jackknife_correction(X2, codes, 300, bv.TS)
    mu = np.zeros((300, n_genes))
    for i in range(300):
        mu[i] = bv.bulk_lognorm_means_sparse(X2[i * 400:(i + 1) * 400])
    B_m = bv.across_pert_budget(mu, excl_col, w)
    pred_term = np.minimum(C_pred, c_ctrl_by_ctx[ctx])
    claim_m = float((pred_term * w).sum())
    rho = min(1.0, B_m / claim_m) if claim_m > 0 else float("nan")
    raw_ratio = B_m / claim_m if claim_m > 0 else float("nan")
    print(f"  [{ctx}] diff-cos min={cos.min():.6f} B={B_m:.6f} claim={claim_m:.6f} "
          f"B/claim={raw_ratio:.4f} rho={rho:.4f}", flush=True)

    df = run_de(ctrl_X, X2, perts, genes)
    s, stats = npred_stats(df, perts)
    print(f"  [{ctx}] n_pred={stats}", flush=True)
    report.append(f"\n## context {ctx} (rebuilt, m={M_C})\n- collapse: pb max diff {pb_max:.3g}; max lib rel change {max(lib_rel):.4f}; "
                  f"mean-of-CPM cos min {min(cpm_cos_list):.6f}\n"
                  f"- diff-space cos min {cos.min():.6f}\n- B {B_m:.6f}, claim {claim_m:.6f}, "
                  f"B/claim {raw_ratio:.4f}, rho {rho:.4f}\n- n_pred {stats}\n")
    out_md.write_text("\n".join(report))

    if raw_ratio > 1.0:
        print("GATE FAILED: B/claim>1 in C, parts kept, not concatenated", flush=True)
        raise SystemExit(2)

    obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                       index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
    pp = OUT_DIR / f"_part_{ctx}.h5ad"
    ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(pp)
    part_paths.append(pp)
    del X2, ctrl_X, d_cpm, D_pb, mu, C_pred, df
    gc.collect()

    out_path = OUT_DIR / "prediction_v11_topline.h5ad"
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
