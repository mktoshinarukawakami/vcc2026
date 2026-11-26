"""2026-10-01 user spec: build TWO pb-only candidates on top of mamadooru's
CPM base (pc=1e5 D_final, cpm_amplitude ratio 1.0, unchanged), for today's
2 submission slots. Neither is submitted here -- report only, per
"提出の判断は私たちがします".

A ("norm115"): same pc=1e6 DIRECTION as mamadooru's hybrid, but per-target
   magnitude = 1.15x initial_d's (pc=1e5) anti_share(0.75) norm (~24,
   instead of mamadooru's exact-match ~21) -- testing whether the true
   MSE minimum (as a function of pb-delta norm) sits between mamadooru's
   ~21 and komugiko's ~28.7.

B ("voteagree_on_mamadooru"): pseudobulk source = the already-built
   source-agreement-shrink(0.5) D_final at pc=3e5
   (v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5{,_prom}.npy
   -- renamed 2026-10-01 after discovering these had silently overwritten
   mugi-cha's plain pc=3e5 D_final under a filename collision, see
   self_best_checksums.md), then anti_share(0.75) on top, pb_amplitude=0.2
   -- the ORIGINAL "Slot A" plan from 2026-09-30, unchanged, now explicitly
   framed as "on mamadooru's CPM base" (mamadooru's CPM was already pc=1e5
   unchanged, so this was always true).

Both: mean-of-CPM = pc=1e5 D_final, cpm_amplitude ratio 1.0 (byte-identical
recipe to mamadooru's CPM side). All array ops on context-sized blocks use
sparse .sum(axis=0), never .todense() on a full (120000, 18533) block --
the memory-blowup lesson from 2026-09-30.

CLI: uv run --no-sync python scripts/build_norm115_and_voteagree_pb.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from dual_moment_emitter import desired_profile  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
ANTI_LAMBDA = 0.75
PB_RATIO = 0.2 / 0.6
CELLS_PER_PERT = 400
POOL_K = 4
IPF_ITERATIONS = 100
SEED = 111101
CPM_TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments

sys.path.insert(0, str(REPO / "scripts"))
import os
os.environ.setdefault("V11_TAG_IN", CPM_TAG)
from build_v11_dualmoment_render import render_context  # noqa: E402

TS = 5e4


def bulk_lognorm_means_sparse(X) -> np.ndarray:
    P = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    S = P.sum()
    return np.log1p(TS * P / max(S, 1.0))


def across_pert_budget(mu: np.ndarray, excl_col: np.ndarray, w: np.ndarray) -> float:
    n_rows, n_genes = mu.shape
    dev = mu - mu.mean(axis=0)
    s1 = np.einsum("ij,i->j", dev, w)
    s2 = np.einsum("ij,ij,i->j", dev, dev, w)
    wsum = np.full(n_genes, float(w.sum()))
    cnt = np.full(n_genes, float(n_rows))
    for k, col in enumerate(excl_col):
        if col < 0:
            continue
        v = dev[k, col]
        s1[col] -= w[k] * v
        s2[col] -= w[k] * v * v
        wsum[col] -= w[k]
        cnt[col] -= 1.0
    ok = (cnt >= 2.0) & (wsum > 0.0)
    if not ok.any():
        return 0.0
    ss_g = s2[ok] - s1[ok] ** 2 / wsum[ok]
    return float(np.maximum(ss_g, 0.0).sum())


def build_D_pb_A(ctx):
    d1e5 = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
    d1e6 = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc1e+06_prom.npy")
    pb1e5, _ = rpt.anti_share(d1e5, ANTI_LAMBDA)
    pb1e6, _ = rpt.anti_share(d1e6, ANTI_LAMBDA)
    n1e5 = np.linalg.norm(pb1e5, axis=1)
    n1e6 = np.linalg.norm(pb1e6, axis=1)
    safe = n1e6 > 1e-12
    D_pb = np.zeros_like(pb1e6)
    D_pb[safe] = (pb1e6[safe] / n1e6[safe, None]) * (1.15 * n1e5[safe, None])
    D_pb[~safe] = 1.15 * pb1e5[~safe]
    return D_pb, np.linalg.norm(D_pb, axis=1)


def build_D_pb_B(ctx):
    d_va = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_prom.npy")
    pb, _ = rpt.anti_share(d_va, ANTI_LAMBDA)
    return pb, np.linalg.norm(pb, axis=1)


def compute_c_ctrl() -> dict[str, float]:
    """Same C_ctrl proxy as mse_correction_rho_check.py / rho_hybrid_check.py:
    median jackknife over real official control cells chunked into 400-cell
    pseudo-groups, per context."""
    out = {}
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        n_groups = ctrl_X.shape[0] // 400
        codes = np.repeat(np.arange(n_groups), 400)[:n_groups * 400]
        C = ce_moments.jackknife_correction(ctrl_X[:n_groups * 400], codes, n_groups, TS)
        valid = C[np.isfinite(C) & (C > 0)]
        out[ctx] = float(np.median(valid))
        print(f"[{ctx}] C_ctrl proxy: {out[ctx]:.4f}", flush=True)
        del ctrl, ctrl_X
        gc.collect()
    return out


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    print("computing C_ctrl proxy (for rho)...", flush=True)
    c_ctrl_by_ctx = compute_c_ctrl()

    tgt_col = [p for p in perts for _ in range(CELLS_PER_PERT)]
    var = pd.DataFrame(index=genes)

    for cand, builder, outdir, label in (
        ("A", build_D_pb_A,
         REPO / "data" / "interim" / "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbhybrid-pc1e6dir-norm115",
         "norm115"),
        ("B", build_D_pb_B,
         REPO / "data" / "interim" / "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbsrc-voteagree0.5pc3e5",
         "voteagree_on_mamadooru"),
    ):
        print(f"\n########## candidate {cand} ({label}) ##########", flush=True)
        outdir.mkdir(parents=True, exist_ok=True)
        rng_master = np.random.default_rng(SEED)
        part_paths = []
        norms_report = {}
        cos_report = {}
        rho_report = {}
        for ctx in ("A", "B", "C"):
            d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_{CPM_TAG}.npy")
            D_pb, pb_norms = builder(ctx)
            norms_report[ctx] = dict(median=float(np.median(pb_norms)), mean=float(np.mean(pb_norms)))
            print(f"  [{ctx}] pb-delta median norm = {norms_report[ctx]['median']:.4f}", flush=True)

            a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
            assert list(a.var_names) == genes
            ctrl_X = a.X.tocsr()
            bulk_p_base = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
            bulk_p_base /= bulk_p_base.sum()

            print(f"  [{ctx}] rendering ({a.shape} controls)...", flush=True)
            X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                      cpm_amplitude=1.0, pseudobulk_amplitude=PB_RATIO,
                                      D_pseudobulk=D_pb)
            print(f"  [{ctx}] done reuse={reuse}", flush=True)

            # diff-space cosine (sparse, per-target block)
            cos_list = []
            for i, t in enumerate(perts):
                block = X[i * 400:(i + 1) * 400]
                realized_pb = np.asarray(block.sum(axis=0)).ravel().astype(np.float64)
                realized_pb /= max(realized_pb.sum(), 1.0)
                gi = gene_pos.get(t)
                d_row_pb = D_pb[i].copy()
                if gi is not None:
                    d_row_pb[gi] = self_log2fc.get(t, 0.0)
                d_pb = PB_RATIO * d_row_pb
                clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
                Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
                av, bv = realized_pb - bulk_p_base, Bt - bulk_p_base
                cosv = float(np.dot(av, bv) / (np.linalg.norm(av) * np.linalg.norm(bv) + 1e-30))
                cos_list.append(cosv)
            cos = np.array(cos_list)
            cos_report[ctx] = dict(min=float(cos.min()), p10=float(np.percentile(cos, 10)), median=float(np.median(cos)))
            print(f"  [{ctx}] diff-space cosine: min={cos.min():.6f} p10={np.percentile(cos,10):.6f} "
                  f"median={np.median(cos):.6f}", flush=True)

            # rho (sparse jackknife)
            codes = np.repeat(np.arange(300), 400)
            C_pred = ce_moments.jackknife_correction(X, codes, 300, TS)
            mu = np.zeros((300, n_genes))
            for i in range(300):
                mu[i] = bulk_lognorm_means_sparse(X[i * 400:(i + 1) * 400])
            B_budget = across_pert_budget(mu, excl_col, w)
            pred_term = np.minimum(C_pred, c_ctrl_by_ctx[ctx])
            claim = float((pred_term * w).sum())
            rho = min(1.0, B_budget / claim) if claim > 0 else float("nan")
            rho_report[ctx] = dict(B=B_budget, claim=claim, rho=rho)
            print(f"  [{ctx}] B={B_budget:.6f} claim={claim:.6f} rho={rho:.6f}", flush=True)

            obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                               index=[f"{ctx}_{j}" for j in range(X.shape[0])])
            pp = outdir / f"_part_{ctx}.h5ad"
            ad.AnnData(X=X, obs=obs, var=var).write_h5ad(pp)
            part_paths.append(pp)
            del X, a, ctrl_X, d_cpm, D_pb, mu, C_pred
            gc.collect()

        out_path = outdir / "prediction_v11_topline.h5ad"
        print(f"  concat_on_disk -> {out_path.name} ...", flush=True)
        from anndata.experimental import concat_on_disk
        concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
        for p in part_paths:
            p.unlink()
        print(f"  written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)

        print(f"\n=== candidate {cand} ({label}) summary ===", flush=True)
        print(f"  pb-norm: {norms_report}", flush=True)
        print(f"  diff-space cosine: {cos_report}", flush=True)
        print(f"  rho(B only, need claim from C_ctrl proxy separately): {rho_report}", flush=True)

    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
