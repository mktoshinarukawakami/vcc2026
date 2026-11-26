"""MSE correction-cap rho check (2026-09-28 user spec, no reference needed,
no submission slot needed).

Implements the EXACT formula from cell_eval2's own source
(metrics/delta.py `mse_unbiased_capped` + `_across_pert_budget` +
`_row_weights`, issue #348), not a re-derivation from the user's
paraphrase -- read directly from
`.venv-ce/lib/python3.11/site-packages/cell_eval2/metrics/delta.py` to
confirm exact match with the user's transcription (it matches):

  Cdot_p   = delete-1 jackknife of the prediction's OWN cells for
             perturbation p (bulk_lognorm comparator, TS=5e4) --
             `moments.jackknife_correction`.
  C_p      = the analogous real-side quantity -- NO real reference
             available, approximated via C_ctrl: jackknife on real
             official control cells chunked into 400-cell pseudo-groups
             (median), the same proxy used for the dispersion checks
             earlier this session.
  w_p      = 1/G_p (G_p = 18533-1 if the target symbol resolves to a
             measured gene in our own panel, else 18533) -- `_row_weights`.
  pred_term_p = min(Cdot_p, C_p)                      (issue #247's cap)
  claim    = Sum_p w_p * pred_term_p                  = Sum(1/G)*Cdot(capped)
  B        = Sum_g Sum_{p in R_g} w_p (mu_pred[p,g] - wmean_g)^2
             (R_g = all 300 targets except the one whose OWN target gene
             is g; mu_pred[p,g] = log1p(TS * P_p,g / S_p), the
             bulk_lognorm pseudobulk mean)             -- `_across_pert_budget`
  rho      = min(1, B / claim)

Run for 3 existing builds (initial d pc=1e5, mugi-cha pc=3e5, katsudon
pb_amplitude=0.3), all 3 contexts, using their still-on-disk h5ad files
directly (no re-render).

CLI: uv run --no-sync python scripts/mse_correction_rho_check.py
"""
from __future__ import annotations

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
BUILDS = {
    "initial_d_pc1e5": REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75" /
        "prediction_v11_topline.h5ad",
    "mugicha_pc3e5": REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbsrc-ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_prom" /
        "prediction_v11_topline.h5ad",
    "katsudon_pbamp0.3": REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.3" /
        "prediction_v11_topline.h5ad",
}
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}


def bulk_lognorm_means(X: np.ndarray) -> np.ndarray:
    """mu_pred[g] for ONE group: log1p(TS * P_g / S), P_g = sum over cells, S = total."""
    P = X.sum(axis=0)
    S = P.sum()
    return np.log1p(TS * P / max(S, 1.0))


def across_pert_budget(mu: np.ndarray, excl_col: np.ndarray, w: np.ndarray) -> float:
    """Exact port of cell_eval2.metrics.delta._across_pert_budget.
    mu: [P, G] per-target bulk_lognorm means. excl_col: [P] int, -1 = no exclusion
    (target symbol doesn't resolve to a measured gene). w: [P] row weights (1/G_p)."""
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
    resolved = int((excl_col >= 0).sum())
    print(f"{resolved}/{len(perts)} targets resolve to a measured gene (G_p=G-1 for these)",
          flush=True)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    # C_ctrl proxy, per context: jackknife on real control cells chunked into 400-cell groups
    c_ctrl_by_ctx = {}
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = np.asarray(ctrl.X.todense(), dtype=np.float64)
        n_groups = ctrl_X.shape[0] // 400
        codes = np.repeat(np.arange(n_groups), 400)[:n_groups * 400]
        C = ce_moments.jackknife_correction(ctrl_X[:n_groups * 400], codes, n_groups, TS)
        valid = C[np.isfinite(C) & (C > 0)]
        c_ctrl_by_ctx[ctx] = float(np.median(valid))
        print(f"[{ctx}] C_ctrl proxy (median jackknife over {n_groups} 400-cell control groups): "
              f"{c_ctrl_by_ctx[ctx]:.4f}", flush=True)
        del ctrl, ctrl_X
        import gc
        gc.collect()

    rows = []
    for name, path in BUILDS.items():
        print(f"\n=== {name} ===", flush=True)
        pred = ad.read_h5ad(path, backed="r")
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
            sum_w_cctrl = float(w.sum() * c_ctrl)

            print(f"  [{ctx}] B={B:.6f}  claim(Sum w*min(Cdot,Cctrl))={claim:.6f}  "
                  f"Sum(w)*Cctrl={sum_w_cctrl:.6f}  rho={rho:.6f}", flush=True)
            rows.append(dict(build=name, context=ctx, B=B, claim=claim,
                             sum_w_cctrl=sum_w_cctrl, rho=rho,
                             median_Cdot=float(np.median(C_pred)), c_ctrl=c_ctrl))
            del X_ctx, mu, C_pred
            import gc
            gc.collect()
        del pred
        import gc
        gc.collect()

    df = pd.DataFrame(rows)
    out_csv = REPO / "reports" / "mse_correction_rho_check.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}", flush=True)
    print(df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
