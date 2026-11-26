"""Re-measure rho on the actual rendered komugiko candidate (mugi-cha base,
per-context pb amplitude A=0.30/B=0.32/C=0.32), per user instruction:
verify via actual IPF rendering rather than trusting the sqrt(claim/B)
extrapolation alone.

CLI: uv run --no-sync python scripts/mse_correction_rho_verify_komugiko.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments

TS = 5e4
BUILD_PATH = (REPO / "data" / "interim" /
             "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbanti0.75_pbsrc-ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_prom_pbamp-A0.3-B0.32-C0.32" /
             "prediction_v11_topline.h5ad")
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}
AMPLITUDES = {"A": 0.30, "B": 0.32, "C": 0.32}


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


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    rows = []
    pred = ad.read_h5ad(BUILD_PATH, backed="r")
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = np.asarray(ctrl.X.todense(), dtype=np.float64)
        n_groups = ctrl_X.shape[0] // 400
        codes_ctrl = np.repeat(np.arange(n_groups), 400)[:n_groups * 400]
        C = ce_moments.jackknife_correction(ctrl_X[:n_groups * 400], codes_ctrl, n_groups, TS)
        valid = C[np.isfinite(C) & (C > 0)]
        c_ctrl = float(np.median(valid))
        del ctrl, ctrl_X
        gc.collect()

        r0, r1 = CONTEXT_ROWS[ctx]
        X_ctx = np.asarray(pred.X[r0:r1].todense(), dtype=np.float64)
        codes = np.repeat(np.arange(300), 400)
        C_pred = ce_moments.jackknife_correction(X_ctx, codes, 300, TS)

        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bulk_lognorm_means(X_ctx[i * 400:(i + 1) * 400])

        pred_term = np.minimum(C_pred, c_ctrl)
        claim = float((pred_term * w).sum())
        B = across_pert_budget(mu, excl_col, w)
        rho = min(1.0, B / claim) if claim > 0 else float("nan")
        raw_ratio = B / claim if claim > 0 else float("nan")

        print(f"[{ctx}] amplitude={AMPLITUDES[ctx]}  B={B:.6f}  claim={claim:.6f}  "
              f"c_ctrl={c_ctrl:.4f}  B/claim={raw_ratio:.6f}  rho={rho:.6f}", flush=True)
        rows.append(dict(context=ctx, amplitude=AMPLITUDES[ctx], B=B, claim=claim,
                         c_ctrl=c_ctrl, raw_ratio=raw_ratio, rho=rho))
        del X_ctx, mu, C_pred
        gc.collect()

    df = pd.DataFrame(rows)
    out = REPO / "reports" / "mse_correction_rho_verify_komugiko.csv"
    df.to_csv(out, index=False)
    print(f"\nwritten {out}", flush=True)
    print(df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
