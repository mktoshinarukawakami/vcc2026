"""Candidate X full build (2026-10-04 user spec, frame A).

Fire-oneday-black base, CPM side unchanged (same D_cpm, same rng streams as
fire-oneday-black's own build so the only deltas are the two intended ones):
  1. pb norm x M  (PB_RATIO * M, M = min over contexts of min(1.5, sqrt(0.95 * claim_c / B_c)) with
     claim_c = 1.705 * current claim (small-test ratio for k=100 on untested genes) -- see
     reports/collapse_test_contextA.md; recomputed from measured post-render values afterwards)
  2. post-render collapse k=100 on UNTESTED genes (real control CPM < 5 per context), per target
     block, excluding the target's own gene column; pb column sums preserved exactly.

Checks per context: pb max abs diff vs pre-collapse, diff-space cosine min, mean-of-CPM cosine vs
fire-oneday-black, library-size change, B / claim / rho (B/claim <= 1 required, else report),
n_pred (pdex) distribution.

CLI (needs .venv-ce for pdex/cell_eval2):
  .venv-ce/bin/python3 scripts/candidate_x_build.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))

import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
from build_v11_dualmoment_render import render_context  # noqa: E402
from collapse_test_contextA import collapse_untested  # noqa: E402
from pair_swap_full_build_and_breakdown import run_de, npred_stats, CONTEXT_ROWS  # noqa: E402




def _pb_from(npy_name, ctx):
    d_va = np.load(REPO / "data" / "interim" / npy_name.format(ctx=ctx))
    pb, _ = rpt.anti_share(d_va, bv.ANTI_LAMBDA)
    n_pb = np.linalg.norm(pb, axis=1)
    target = 1.15 * bv.initial_d_norm(ctx)
    safe = n_pb > 1e-12
    D = np.zeros_like(pb)
    D[safe] = (pb[safe] / n_pb[safe, None]) * target[safe, None]
    D[~safe] = pb[~safe]
    return D, pb


def pb_k0(ctx):
    D = np.load(REPO / "data" / "interim" / f"v11_D_pb_{ctx}_nb50.npy")
    D = D.copy()
    D[K562_MISSING_IDX] *= LAMBDA
    D *= float(os.environ.get(f"S_{ctx}", "1.0"))
    return D, None

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
LAMBDA = float(os.environ.get("LAMBDA_K562MISS", "0.78"))
_tbl = pd.read_csv(REPO / "reports" / "signal_strength_table.csv")
_perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
_miss = set(_tbl.loc[_tbl["sources"] == 2, "target"])
K562_MISSING_IDX = np.array([i for i, p in enumerate(_perts) if p in _miss], dtype=int)
CPM_TAG = bv.CPM_TAG
SEED = bv.SEED
K_COLLAPSE = 100
CLAIM_RATIO_SMALL_TEST = 1.705  # reports/collapse_test_contextA.md, k=100
# fire-oneday-black pre-build values (reports, _tmp_rho_check_fireoneday.py run)
B_CUR = {"A": 0.094078, "B": 0.089220, "C": 0.091148}
CLAIM_CUR = {"A": 0.111626, "B": 0.124384, "C": 0.127671}
M_CAP = 1.5
OUT_DIR = REPO / "data" / "interim" / (
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_lambda078-k562missing-otafuku-base-" + os.environ.get("RTAG", "r1"))


def m_from_claims(claims: dict, Bs: dict) -> float:
    per_ctx = {c: min(M_CAP, float(np.sqrt(0.95 * claims[c] / Bs[c]))) for c in claims}
    return min(per_ctx.values()), per_ctx


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    var = pd.DataFrame(index=genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    claims_est = {c: CLAIM_RATIO_SMALL_TEST * CLAIM_CUR[c] for c in CLAIM_CUR}
    M, m_per_ctx = m_from_claims(claims_est, B_CUR)
    print(f"M = {M:.4f} (per context {m_per_ctx}) -- small-test estimate", flush=True)

    print("computing self_log2fc...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    c_ctrl_by_ctx = bv.compute_c_ctrl()

    rng_master = np.random.default_rng(SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tgt_col = [p for p in perts for _ in range(bv.CELLS_PER_PERT)]
    part_paths = []
    report = [f"# Candidate X build (k={K_COLLAPSE} on untested, pb x{M:.4f})\n",
              f"\nM estimate from small test: {M:.4f} per-context {m_per_ctx}\n"]
    out_md = REPO / "reports" / "candidate_x_build.md"
    out_md.write_text("\n".join(report))
    measured = {}

    for ctx in ("A", "B", "C"):
        print(f"\n===== context {ctx} =====", flush=True)
        d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_{CPM_TAG}_nb50.npy")
        D_pb, _ = pb_k0(ctx)
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
        untested = ntc_cpm < 5.0
        print(f"  untested genes: {untested.sum()}/{n_genes}", flush=True)

        bulk_p_base = ntc_sum / ntc_sum.sum()
        X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=1.0, pseudobulk_amplitude=bv.PB_RATIO * M,
                                  D_pseudobulk=D_pb)
        print(f"  rendered (reuse={reuse})", flush=True)

        rng_c = np.random.default_rng(SEED + 1000 + ord(ctx))
        pieces = []
        pb_max = 0.0
        lib_rel = []
        cpm_cos = []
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
            cpm_cos.append(float(np.dot(cpm_a, cpm_b) / (np.linalg.norm(cpm_a) * np.linalg.norm(cpm_b) + 1e-30)))
            pieces.append(sp.csr_matrix(new.astype(np.int32)))
        X2 = sp.vstack(pieces, format="csr")
        del pieces, X
        gc.collect()
        print(f"  collapse done: pb max diff={pb_max:.3g}, max lib rel change={max(lib_rel):.4f}, "
              f"mean-of-CPM cos min={min(cpm_cos):.6f}", flush=True)

        cos = []
        for i, t in enumerate(perts):
            realized = np.asarray(X2[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            realized /= max(realized.sum(), 1.0)
            d_pb = bv.PB_RATIO * M * D_pb[i]
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            av, bv_ = realized - bulk_p_base, Bt - bulk_p_base
            cos.append(float(np.dot(av, bv_) / (np.linalg.norm(av) * np.linalg.norm(bv_) + 1e-30)))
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
        measured[ctx] = dict(B=B_m, claim=claim_m, rho=rho, raw=raw_ratio, diff_cos_min=float(cos.min()))

        df = run_de(ctrl_X, X2, perts, genes)
        s, stats = npred_stats(df, perts)
        measured[ctx]["npred"] = stats
        print(f"  [{ctx}] diff-cos min={cos.min():.6f} B={B_m:.6f} claim={claim_m:.6f} "
              f"B/claim={raw_ratio:.4f} rho={rho:.4f} n_pred={stats}", flush=True)
        report.append(f"\n## context {ctx}\n- collapse: pb max diff {pb_max:.3g}; max lib rel change {max(lib_rel):.4f}; "
                      f"mean-of-CPM cos min {min(cpm_cos):.6f}\n"
                      f"- diff-space cos min {cos.min():.6f}\n- B {B_m:.6f}, claim {claim_m:.6f}, "
                      f"B/claim {raw_ratio:.4f}, rho {rho:.4f}\n- n_pred {stats}\n")
        out_md.write_text("\n".join(report))

        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
        pp = OUT_DIR / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X2, ctrl_X, d_cpm, D_pb, mu, C_pred, df
        gc.collect()

    worst_ratio = max(v["raw"] for v in measured.values())
    m_check, m_ctx_check = m_from_claims({c: measured[c]["claim"] for c in measured},
                                         {c: measured[c]["B"] for c in measured})
    report.append(f"\n## Post-render re-estimate of M\n- measured-claim M per context {m_ctx_check}, min {m_check:.4f} "
                  f"(applied {M:.4f})\n- worst raw B/claim across contexts: {worst_ratio:.4f} "
                  f"({'OK, <=1' if worst_ratio <= 1 else 'EXCEEDS 1 -- report, do not submit'})\n")
    out_md.write_text("\n".join(report))

    out_path = OUT_DIR / "prediction_v11_topline.h5ad"
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    print(f"post-render M re-estimate: {m_check:.4f} (applied {M:.4f}); worst B/claim {worst_ratio:.4f}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
