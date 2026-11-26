"""2026-09-30 user spec: settle the komugiko-regression disagreement with
DIRECT MEASUREMENTS, no submission slot needed.

User's counter-hypothesis to my "truth-aligned overscaling" explanation:
a 6-11% overshoot past the rho kink should cost only ~(overshoot)^2 * ||d||^2
in extra plug-in distance -- tiny -- while the claimed rho credit (going from
~0.45 to 1.0, i.e. roughly doubling the correction subtracted) should be much
larger. If rho were the dominant lever, komugiko's MSE should have improved
a lot; instead it got worse. Their read: the direct cost of raising amplitude
exceeds whatever rho buys, more fundamentally than "small kink overshoot."

This script does NOT resolve that by argument -- it produces the numbers
requested:
  1. socho's rho (pc=1e6, pb_amplitude=0.2) via direct rendering -- NOT yet
     measured (mugi-cha/initial_d WERE already measured directly in
     scripts/mse_correction_rho_check.py; this reuses socho's already-built,
     already-submitted h5ad, no re-render needed).
  2. A new hybrid pseudobulk delta: pc=1e6's anti_share(0.75) direction,
     rescaled PER TARGET to pc=1e5's anti_share(0.75) norm (mean-of-CPM
     untouched = pc1e5 D_final as always; pb_amplitude stays 0.2). This is
     rendered fresh (production scale, all 3 contexts, no vcc prep/submit)
     and its rho measured the same jackknife way.
  3. The pseudobulk-delta L2 norm (per target, median/mean per context) for
     all 4 configurations: pc1e5 (initial_d), pc3e5 (mugi-cha), pc1e6
     (socho), and the new hybrid -- decision rule (user's own words):
     hybrid norm ~= pc1e5 norm -> OK to build/submit; hybrid norm > pc1e5
     norm -> hold off.

HARD CONSTRAINT (user, 2026-09-30): no amplitude-raising submission until
this analysis is reviewed. This script only writes a diagnostic h5ad under
data/interim/_diag_* and reports/ CSVs -- no vcc prep, no vcc submit.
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
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"

import build_vcc_submission_v4 as v4  # noqa: E402
from dual_moment_emitter import desired_profile, dual_moment_counts, seed_for  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from build_v11_dualmoment_render import render_context, CELLS_PER_PERT  # noqa: E402

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments

TS = 5e4
SEED = 111101
ANTI_LAMBDA = 0.75
SOCHO_H5AD = (REPO / "data" / "interim" /
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbsrc-ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc1e+06_prom" /
    "prediction_v11_topline.h5ad")
DIAG_OUT = REPO / "data" / "interim" / "_diag_hybrid_pc1e6dir_pc1e5mag"
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}


def bulk_lognorm_means(X: np.ndarray) -> np.ndarray:
    P = X.sum(axis=0)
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


def rho_from_h5ad(path, excl_col, w, c_ctrl_by_ctx, n_genes, label):
    print(f"\n=== rho: {label} ===", flush=True)
    pred = ad.read_h5ad(path, backed="r")
    rows = []
    for ctx in ("A", "B", "C"):
        r0, r1 = CONTEXT_ROWS[ctx]
        X_ctx = np.asarray(pred.X[r0:r1].todense(), dtype=np.float64)
        codes = np.repeat(np.arange(300), 400)
        C_pred = ce_moments.jackknife_correction(X_ctx, codes, 300, TS)
        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bulk_lognorm_means(X_ctx[i * 400:(i + 1) * 400])
        c_ctrl = c_ctrl_by_ctx[ctx]
        pred_term = np.minimum(C_pred, c_ctrl)
        claim = float((pred_term * w).sum())
        B = across_pert_budget(mu, excl_col, w)
        rho = min(1.0, B / claim) if claim > 0 else float("nan")
        print(f"  [{ctx}] B={B:.6f}  claim={claim:.6f}  rho={rho:.6f}", flush=True)
        rows.append(dict(build=label, context=ctx, B=B, claim=claim, rho=rho))
        del X_ctx, mu, C_pred
        gc.collect()
    del pred
    gc.collect()
    return rows


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    # --- 1. load the 3 D_final variants, compute anti_share(0.75) pb deltas, report norms
    norm_rows = []
    hybrid_pb = {}
    for c in ("A", "B", "C"):
        d1e5 = np.load(REPO / "data" / "interim" / f"v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        d3e5 = np.load(REPO / "data" / "interim" / f"v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_prom.npy")
        d1e6 = np.load(REPO / "data" / "interim" / f"v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc1e+06_prom.npy")
        pb1e5, _ = rpt.anti_share(d1e5, ANTI_LAMBDA)
        pb3e5, _ = rpt.anti_share(d3e5, ANTI_LAMBDA)
        pb1e6, _ = rpt.anti_share(d1e6, ANTI_LAMBDA)

        n1e5 = np.linalg.norm(pb1e5, axis=1)
        n3e5 = np.linalg.norm(pb3e5, axis=1)
        n1e6 = np.linalg.norm(pb1e6, axis=1)

        safe = n1e6 > 1e-12
        hybrid = np.zeros_like(pb1e6)
        hybrid[safe] = (pb1e6[safe] / n1e6[safe, None]) * n1e5[safe, None]
        hybrid[~safe] = pb1e5[~safe]  # degenerate pc1e6 direction: fall back to pc1e5 row as-is
        nhyb = np.linalg.norm(hybrid, axis=1)
        hybrid_pb[c] = hybrid

        for tag, n in (("pc1e5(initial_d)", n1e5), ("pc3e5(mugi-cha)", n3e5),
                       ("pc1e6(socho)", n1e6), ("hybrid(dir=pc1e6,mag=pc1e5)", nhyb)):
            norm_rows.append(dict(context=c, config=tag, median_norm=float(np.median(n)),
                                  mean_norm=float(np.mean(n)), p90_norm=float(np.percentile(n, 90))))
        print(f"[{c}] median row-norm: pc1e5={np.median(n1e5):.5f} pc3e5={np.median(n3e5):.5f} "
              f"pc1e6={np.median(n1e6):.5f} hybrid={np.median(nhyb):.5f} "
              f"(degenerate pc1e6-direction rows: {int((~safe).sum())})", flush=True)
        del d1e5, d3e5, d1e6
        gc.collect()

    norms_df = pd.DataFrame(norm_rows)
    norms_csv = REPO / "reports" / "rho_hybrid_pb_norms.csv"
    norms_df.to_csv(norms_csv, index=False)
    print(f"\nwritten {norms_csv}", flush=True)

    # --- 2. C_ctrl proxy (same as mse_correction_rho_check.py)
    c_ctrl_by_ctx = {}
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = np.asarray(ctrl.X.todense(), dtype=np.float64)
        n_groups = ctrl_X.shape[0] // 400
        codes = np.repeat(np.arange(n_groups), 400)[:n_groups * 400]
        C = ce_moments.jackknife_correction(ctrl_X[:n_groups * 400], codes, n_groups, TS)
        valid = C[np.isfinite(C) & (C > 0)]
        c_ctrl_by_ctx[ctx] = float(np.median(valid))
        print(f"[{ctx}] C_ctrl proxy: {c_ctrl_by_ctx[ctx]:.4f}", flush=True)
        del ctrl, ctrl_X
        gc.collect()

    # --- 3. socho's rho, direct from its already-built, already-submitted h5ad
    all_rho_rows = []
    all_rho_rows += rho_from_h5ad(SOCHO_H5AD, excl_col, w, c_ctrl_by_ctx, n_genes, "socho_pc1e6")

    # --- 4. render the hybrid fresh (production scale, D_cpm=pc1e5 unchanged,
    # pb_amplitude=0.2, D_pseudobulk=hybrid) -- diagnostic only, no vcc prep/submit
    print("\nrendering hybrid construction (pc1e6 direction, pc1e5 magnitude, pb_amp=0.2)...", flush=True)
    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    DIAG_OUT.mkdir(parents=True, exist_ok=True)
    var = pd.DataFrame(index=genes)
    tgt_col = [p for p in perts for _ in range(CELLS_PER_PERT)]
    rng_master = np.random.default_rng(SEED)
    part_paths = []
    for ctx in ("A", "B", "C"):
        d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        print(f"context {ctx}: rendering ({a.shape} controls)...", flush=True)
        X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=1.0, pseudobulk_amplitude=(0.2 / 0.6),
                                  D_pseudobulk=hybrid_pb[ctx])
        print(f"context {ctx} done. reuse: {reuse} X={X.shape} nnz={X.nnz}", flush=True)
        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X.shape[0])])
        pp = DIAG_OUT / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X, a, ctrl_X, d_cpm
        gc.collect()
        print(f"  wrote {pp.name} ({pp.stat().st_size / 1e9:.1f}GB)", flush=True)

    out_path = DIAG_OUT / "prediction_hybrid.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)

    all_rho_rows += rho_from_h5ad(out_path, excl_col, w, c_ctrl_by_ctx, n_genes, "hybrid_dir1e6_mag1e5")

    rho_df = pd.DataFrame(all_rho_rows)
    rho_csv = REPO / "reports" / "rho_hybrid_check.csv"
    rho_df.to_csv(rho_csv, index=False)
    print(f"\nwritten {rho_csv}", flush=True)
    print(rho_df.to_string(index=False), flush=True)
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
