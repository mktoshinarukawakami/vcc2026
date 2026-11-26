"""Finishes what scripts/rho_hybrid_check.py started: the parent process got
memory-fragmented after its own render step (24.9GB RSS baseline before even
allocating the jackknife's dense array, 21GB swapped -- likely arena
fragmentation from concat_on_disk/write_h5ad, not a genuine data-size
problem, since the identical per-context dense-array pattern completed fine
for socho in a fresh process). Killed that process and recompute rho for the
hybrid h5ad here, in a clean process, then merge with socho's already-logged
values (0.211003/0.180494/0.180982, data/interim/_logs/rho_hybrid_check.log)
into the final reports/rho_hybrid_check.csv. No re-render needed --
prediction_hybrid.h5ad is already on disk.
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
HYBRID_H5AD = REPO / "data" / "interim" / "_diag_hybrid_pc1e6dir_pc1e5mag" / "prediction_hybrid.h5ad"

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments

TS = 5e4
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}
C_CTRL = {"A": 14.4402, "B": 14.6743, "C": 16.3032}  # already measured, logged in rho_hybrid_check.log
SOCHO_ROWS = [
    dict(build="socho_pc1e6", context="A", B=0.024157, claim=0.114484, rho=0.211003),
    dict(build="socho_pc1e6", context="B", B=0.023189, claim=0.128474, rho=0.180494),
    dict(build="socho_pc1e6", context="C", B=0.023712, claim=0.131018, rho=0.180982),
]


def bulk_lognorm_means(X) -> np.ndarray:
    """X may be sparse (kept sparse on purpose -- .sum(axis=0) on a sparse
    matrix never densifies the full block, only the 1xG result)."""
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


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    rows = list(SOCHO_ROWS)
    pred = ad.read_h5ad(HYBRID_H5AD, backed="r")
    for ctx in ("A", "B", "C"):
        r0, r1 = CONTEXT_ROWS[ctx]
        X_ctx = pred.X[r0:r1].tocsr()  # stays sparse -- jackknife_correction chunks internally
        codes = np.repeat(np.arange(300), 400)
        C_pred = ce_moments.jackknife_correction(X_ctx, codes, 300, TS)
        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bulk_lognorm_means(X_ctx[i * 400:(i + 1) * 400])
        c_ctrl = C_CTRL[ctx]
        pred_term = np.minimum(C_pred, c_ctrl)
        claim = float((pred_term * w).sum())
        B = across_pert_budget(mu, excl_col, w)
        rho = min(1.0, B / claim) if claim > 0 else float("nan")
        print(f"[{ctx}] B={B:.6f}  claim={claim:.6f}  rho={rho:.6f}", flush=True)
        rows.append(dict(build="hybrid_dir1e6_mag1e5", context=ctx, B=B, claim=claim, rho=rho))
        del X_ctx, mu, C_pred
        gc.collect()
    del pred
    gc.collect()

    df = pd.DataFrame(rows)
    out_csv = REPO / "reports" / "rho_hybrid_check.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}", flush=True)
    print(df.to_string(index=False), flush=True)
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
