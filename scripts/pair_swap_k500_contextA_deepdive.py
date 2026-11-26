"""2026-10-02 user spec, item 3: deep-dive K=500, context A ONLY.

(a) Of the untouched top-500 genes that did NOT stay/become significant
    (~38%): breakdown by expression tertile and by predicted |lfc| tertile.
(b) Of the touched genes that DID remain significant (~510/target):
    breakdown by expression tertile AND predicted |lfc| tertile, as a
    2D (expr x lfc) grid reporting the fraction significant in each cell
    -- disentangles "caught because highly expressed" from "caught
    because predicted delta is large" (rather than two separate
    marginals, which can't distinguish a real interaction from two
    independent main effects).
(c) Per-target Spearman rank correlation between confidence rank (the
    |delta_cpm| rank that decides top-K) and the REAL Wilcoxon p-value
    rank from this build's own DE table, restricted to gated genes;
    report the median across the 300 targets. If REACH sorts by p-value
    and our top-K is chosen by |delta|, a low correlation here means the
    two rankings disagree about which genes the "confident" set should
    contain.

Reuses pair_swap_full_build_and_breakdown.py's build_touch_mask/run_de.

CLI (needs .venv-ce for pdex):
  .venv-ce/bin/python3 scripts/pair_swap_k500_contextA_deepdive.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import build_touch_mask, run_de, GATE_CPM_MIN  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
K500_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK500" / \
    "prediction_v11_topline.h5ad"
K = 500


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}

    D_cpm = np.load(REPO / "data" / "interim" / "v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    base_gate = ntc_cpm >= GATE_CPM_MIN

    pred = ad.read_h5ad(K500_H5AD, backed="r")
    X_A = pred.X[0:120000].tocsr()

    print("running DE on K=500 context A (and saving the full table this time)...", flush=True)
    df = run_de(ctrl_X, X_A, perts, genes)
    df.write_parquet(REPO / "data" / "interim" / "_k500_contextA_de.parquet")
    print(f"DE table: {df.shape}", flush=True)

    # per-target: touch_mask, confidence_rank (1=most confident, among gated, self excluded)
    rows_a = []  # untouched top-K, not significant
    rows_b = []  # touched, significant
    rank_corrs = []
    sig_set = set(df.filter(pl.col("p_adj") < 0.05).select(["target", "feature"]).rows())
    pval_lookup = {(r["target"], r["feature"]): r["p_value"] for r in df.select(["target", "feature", "p_value"]).to_dicts()}

    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        gate = base_gate.copy()
        if gi is not None:
            gate[gi] = False
        gidx = np.flatnonzero(gate)
        d_abs = np.abs(D_cpm[i])
        order = gidx[np.argsort(-d_abs[gidx], kind="stable")]  # confidence rank, best first
        conf_rank = {g: r + 1 for r, g in enumerate(order)}
        touch_mask = build_touch_mask(D_cpm[i], gate, K)

        pvals_for_target = []
        confs_for_target = []
        for g in gidx:
            feat = genes[g]
            is_sig = (t, feat) in sig_set
            is_touched = touch_mask[g]
            expr = ntc_cpm[g]
            lfc_abs = d_abs[g]
            if not is_touched and not is_sig:
                rows_a.append((expr, lfc_abs))
            if is_touched and is_sig:
                rows_b.append((expr, lfc_abs))
            pv = pval_lookup.get((t, feat))
            if pv is not None and np.isfinite(pv):
                pvals_for_target.append(pv)
                confs_for_target.append(conf_rank[g])
        if len(pvals_for_target) >= 10:
            rho, _ = spearmanr(confs_for_target, pvals_for_target)
            if np.isfinite(rho):
                rank_corrs.append(rho)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1}/300", flush=True)

    report = ["# K=500 context-A deep dive (2026-10-02)\n"]

    def tertile_grid_1d(rows, label):
        arr = np.array(rows)
        if len(arr) == 0:
            return f"\n{label}: n=0\n"
        expr, lfc = arr[:, 0], arr[:, 1]
        et1, et2 = np.percentile(ntc_cpm[base_gate], [33.33, 66.67])
        lt1, lt2 = np.percentile(lfc, [33.33, 66.67])
        e_bins = np.where(expr < et1, "low", np.where(expr < et2, "mid", "high"))
        l_bins = np.where(lfc < lt1, "low", np.where(lfc < lt2, "mid", "high"))
        e_counts = {k: int((e_bins == k).sum()) for k in ("low", "mid", "high")}
        l_counts = {k: int((l_bins == k).sum()) for k in ("low", "mid", "high")}
        return (f"\n{label}: n={len(arr)}\n  by expression tertile: {e_counts}\n"
                f"  by predicted |lfc| tertile: {l_counts}\n")

    report.append(tertile_grid_1d(rows_a, "(a) untouched top-500, NOT significant"))
    report.append(tertile_grid_1d(rows_b, "(b) touched, SIGNIFICANT (marginals)"))

    # (b) 2D grid: expr tertile x lfc tertile -> fraction significant, among ALL touched genes (sig + not)
    print("\nbuilding 2D (expr x lfc) grid for touched genes...", flush=True)
    touched_all_expr, touched_all_lfc, touched_all_sig = [], [], []
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        gate = base_gate.copy()
        if gi is not None:
            gate[gi] = False
        touch_mask = build_touch_mask(D_cpm[i], gate, K)
        d_abs = np.abs(D_cpm[i])
        touched_idx = np.flatnonzero(touch_mask)
        for g in touched_idx:
            feat = genes[g]
            touched_all_expr.append(ntc_cpm[g])
            touched_all_lfc.append(d_abs[g])
            touched_all_sig.append((t, feat) in sig_set)
    touched_all_expr = np.array(touched_all_expr)
    touched_all_lfc = np.array(touched_all_lfc)
    touched_all_sig = np.array(touched_all_sig)
    et1, et2 = np.percentile(touched_all_expr, [33.33, 66.67])
    lt1, lt2 = np.percentile(touched_all_lfc, [33.33, 66.67])
    e_bins = np.where(touched_all_expr < et1, 0, np.where(touched_all_expr < et2, 1, 2))
    l_bins = np.where(touched_all_lfc < lt1, 0, np.where(touched_all_lfc < lt2, 1, 2))
    grid = np.zeros((3, 3))
    grid_n = np.zeros((3, 3))
    for e in range(3):
        for l in range(3):
            mask = (e_bins == e) & (l_bins == l)
            grid_n[e, l] = mask.sum()
            grid[e, l] = touched_all_sig[mask].mean() if mask.any() else np.nan
    labels = ["low", "mid", "high"]
    print("fraction significant, rows=expression tertile, cols=|lfc| tertile:", flush=True)
    report.append("\n(b) 2D grid, fraction significant among ALL touched genes "
                  "(rows=expression tertile, cols=predicted |lfc| tertile):\n")
    for e in range(3):
        line = f"  expr={labels[e]:5s}: " + "  ".join(f"lfc={labels[l]}:{grid[e,l]:.3f}(n={int(grid_n[e,l])})" for l in range(3))
        print(line, flush=True)
        report.append(line + "\n")

    median_rho = float(np.median(rank_corrs)) if rank_corrs else float("nan")
    print(f"\n(c) median per-target Spearman(confidence_rank, p_value) = {median_rho:.4f} "
          f"(n_targets={len(rank_corrs)})", flush=True)
    report.append(f"\n(c) median per-target Spearman(confidence_rank, p_value) = {median_rho:.4f} "
                  f"(n_targets={len(rank_corrs)})\n")

    out = REPO / "reports" / "pair_swap_k500_contextA_deepdive.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
