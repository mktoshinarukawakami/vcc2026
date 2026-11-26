"""2026-10-01 user spec, Step 1 ONLY (single variable, no submission build):
test a NEW post-render mechanism to fight IPF's under-dispersion (variance
ratio ~0.57, n_pred ~6,137/target vs real ~50-240) WITHOUT touching the
mean -- every prior mean-touching fix (hard cap, CPM-zero, tilt) failed.

PRE-CHECK (required before any code, done here as documentation): how this
differs from the two previously-rejected mechanisms.

- "sigma injection" (reports/coverage_sigma_injection.md): adds extra
  variance UNIFORMLY across ALL cells and ALL genes (a global noise knob),
  with NO per-gene selection and NO discretization. Its own report shows
  dPDS~0, dNMAE mildly worse, and per
  scripts/mass_concentration_emitter.py's own docstring: "this is NOT what
  sigma injection... fixes -- that keeps every cell's rank roughly where
  it was" -- for a zero-inflated gene (most cells at 0), adding a little
  noise to everyone does not break the "mostly zero, tied" rank structure
  that keeps DE from calling it, by design or failure mode.
- "mass concentration" (scripts/mass_concentration_emitter.py): for a
  caller-selected gene set, biases EACH gene's existing column total
  toward whichever cells ALREADY hold the largest values for THAT gene
  (a data-dependent "hot bucket"), smoothly from a neutral split toward a
  more extreme one as `push` rises. Its OBJECTIVE is to help genuinely
  delta-bearing genes separate MORE from control (increase apparent
  significance for real effects) -- the opposite goal of this check.
  Selection is by delta sign/caller-supplied mask, not by a confidence
  rank, and the redistribution is RANK-WEIGHTED (multinomial on existing
  value+1), not a random 50/50 split.

This mechanism is neither: it (1) selects genes OUTSIDE our own top-K
confidence rank (so LOW-confidence genes specifically, the ones we think
are driving spurious significance) -- the opposite selection criterion
and opposite goal (REDUCE apparent significance on genes we don't trust,
not increase it for genes we do); (2) uses a PURELY RANDOM 50/50 pairwise
split (no bias toward already-high cells) to inject variance in the most
extreme, simplest possible way while holding each pair's (and hence the
column's) sum EXACTLY fixed. Mechanistically and in objective, this is a
third, distinct approach. Cleared to proceed.

Confidence rank used as the practical proxy for "REACH's own ranking":
the production CPM-side D-matrix's own |delta| per target, descending,
restricted to the SAME gate z-ramp uses (CPM_ctrl >= GATE_CPM_MIN,
excluding the target's own gene) -- this is the dominant term of
z-ramp's own `score = |delta|^exponent / need` ranking and is directly
available without re-running z-ramp's internal NB/Wilcoxon simulation.
Flagged explicitly: if the user meant the exact z-ramp `score` (including
its `need`/m_g denominator), this is an approximation of it, not a
re-derivation.

K=500 (top-K by this rank are LEFT UNTOUCHED = "confident"); touched genes
= gate & (not in top-500). Mechanism: ONE random pairing of the 400 cells
per target (200 pairs), reused across every touched gene for that target;
for each (gene, pair), an INDEPENDENT 50/50 coin flip decides which side
of the pair gets 0 and which gets the full pair-sum.

Applied to the CURRENT self-best's own render ("fire oneday black",
context A only, 300 targets x 400 cells) -- a post-render test, independent
of which D/pb construction underlies it.

CLI: uv run --no-sync python scripts/pair_swap_variance_injection_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
FIRE_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" / \
    "prediction_v11_topline.h5ad"
CPM_D_PATH = REPO / "data" / "interim" / "v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy"
GATE_CPM_MIN = 5.0  # same convention as zramp_inflation.py's base_gate
TOP_K = 500
SEED = 20261001
TS = 5e4

try:
    import cell_eval2.moments as ce_moments
    from cell_eval2.de_compute import compute_de
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments
    from cell_eval2.de_compute import compute_de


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


def bulk_lognorm_means_sparse(X) -> np.ndarray:
    P = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    S = P.sum()
    return np.log1p(TS * P / max(S, 1.0))


def pair_swap_target(block: np.ndarray, touch_mask: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """block: (400, G) int counts for one target. touch_mask: (G,) bool.
    Returns a NEW array; column sums for touched genes are EXACTLY
    unchanged (verified by the caller, not assumed here)."""
    n_cells = block.shape[0]
    out = block.copy()
    perm = rng.permutation(n_cells)
    pairs = perm.reshape(n_cells // 2, 2)
    touched_genes = np.flatnonzero(touch_mask)
    if touched_genes.size == 0:
        return out
    sub = block[:, touched_genes].astype(np.int64)  # (400, n_touched)
    total_pair = sub[pairs[:, 0]] + sub[pairs[:, 1]]  # (200, n_touched)
    coin = rng.integers(0, 2, size=total_pair.shape)  # 0 or 1, which side gets the full sum
    new0 = np.where(coin == 0, total_pair, 0)
    new1 = np.where(coin == 1, total_pair, 0)
    out_sub = out[:, touched_genes]
    out_sub[pairs[:, 0]] = new0
    out_sub[pairs[:, 1]] = new1
    out[:, touched_genes] = out_sub
    return out


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)

    D_cpm = np.load(CPM_D_PATH)
    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_dense_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_dense_sum / max(ntc_dense_sum.sum(), 1.0) * 1e6
    base_gate = ntc_cpm >= GATE_CPM_MIN
    print(f"base_gate (CPM>=5): {int(base_gate.sum())}/{n_genes} genes", flush=True)

    pred = ad.read_h5ad(FIRE_H5AD, backed="r")
    X_A = pred.X[0:120000].tocsr()

    rng = np.random.default_rng(SEED)
    pieces_before, pieces_after = [], []
    n_touched_list = []
    max_pb_diff = 0.0
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        gate = base_gate.copy()
        if gi is not None:
            gate[gi] = False
        d_row = np.abs(D_cpm[i])
        gidx = np.flatnonzero(gate)
        order = gidx[np.argsort(-d_row[gidx], kind="stable")]
        top_k = set(order[:TOP_K].tolist())
        touch_mask = np.zeros(n_genes, dtype=bool)
        for g in gidx:
            if g not in top_k:
                touch_mask[g] = True
        n_touched_list.append(int(touch_mask.sum()))

        block = np.asarray(X_A[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
        block_after = pair_swap_target(block, touch_mask, rng)
        pb_before = block[:, touch_mask].sum(axis=0)
        pb_after = block_after[:, touch_mask].sum(axis=0)
        d = float(np.max(np.abs(pb_before - pb_after))) if touch_mask.any() else 0.0
        max_pb_diff = max(max_pb_diff, d)

        pieces_before.append(sp.csr_matrix(block.astype(np.int32)))
        pieces_after.append(sp.csr_matrix(block_after.astype(np.int32)))
        if (i + 1) % 50 == 0:
            print(f"  {i + 1}/{len(perts)}  touched_genes_median_so_far={np.median(n_touched_list):.0f}", flush=True)

    print(f"\nmedian touched genes/target: {np.median(n_touched_list):.0f} "
          f"(out of {int(base_gate.sum())} gated)", flush=True)
    print(f"MAX pseudobulk (column-sum) abs diff across ALL touched genes, ALL targets: "
          f"{max_pb_diff:.6e}  ({'EXACT 0 -- invariant holds' if max_pb_diff == 0.0 else 'NONZERO -- bug'})", flush=True)

    X_before = sp.vstack(pieces_before, format="csr")
    X_after = sp.vstack(pieces_after, format="csr")
    del pieces_before, pieces_after

    # --- variance ratio (dispersion_ratio-style, C_pred/C_ctrl jackknife median)
    codes = np.repeat(np.arange(300), 400)
    n_ctrl_groups = ctrl_X.shape[0] // 400
    ctrl_codes = np.repeat(np.arange(n_ctrl_groups), 400)[:n_ctrl_groups * 400]
    C_ctrl_vec = ce_moments.jackknife_correction(ctrl_X[:n_ctrl_groups * 400], ctrl_codes, n_ctrl_groups, TS)
    C_ctrl_med = float(np.median(C_ctrl_vec[np.isfinite(C_ctrl_vec) & (C_ctrl_vec > 0)]))

    C_pred_before = ce_moments.jackknife_correction(X_before, codes, 300, TS)
    C_pred_after = ce_moments.jackknife_correction(X_after, codes, 300, TS)
    ratio_before = float(np.median(C_pred_before[np.isfinite(C_pred_before) & (C_pred_before > 0)])) / C_ctrl_med
    ratio_after = float(np.median(C_pred_after[np.isfinite(C_pred_after) & (C_pred_after > 0)])) / C_ctrl_med
    print(f"\nvariance ratio (median C_pred/C_ctrl): before={ratio_before:.4f}  after={ratio_after:.4f}", flush=True)

    # --- rho (B/claim), before/after
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    w = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)

    def rho_for(X):
        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bulk_lognorm_means_sparse(X[i * 400:(i + 1) * 400])
        C_pred = ce_moments.jackknife_correction(X, codes, 300, TS)
        pred_term = np.minimum(C_pred, C_ctrl_med)
        claim = float((pred_term * w).sum())
        B = across_pert_budget(mu, excl_col, w)
        return B, claim, (min(1.0, B / claim) if claim > 0 else float("nan"))

    B_b, claim_b, rho_b = rho_for(X_before)
    B_a, claim_a, rho_a = rho_for(X_after)
    print(f"rho: before B={B_b:.6f} claim={claim_b:.6f} rho={rho_b:.6f}  |  "
          f"after B={B_a:.6f} claim={claim_a:.6f} rho={rho_a:.6f}", flush=True)

    # --- mean-of-CPM deviation (per-target pseudobulk CPM profile, before vs after)
    cos_list = []
    for i in range(300):
        pb_b = np.asarray(X_before[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
        pb_a = np.asarray(X_after[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
        pb_b = pb_b / max(pb_b.sum(), 1.0)
        pb_a = pb_a / max(pb_a.sum(), 1.0)
        cos_list.append(float(np.dot(pb_b, pb_a) / (np.linalg.norm(pb_b) * np.linalg.norm(pb_a) + 1e-30)))
    cos = np.array(cos_list)
    print(f"\nmean-of-CPM (pseudobulk profile) before-vs-after cosine: "
          f"min={cos.min():.8f} median={np.median(cos):.8f} "
          f"(library-size redistribution WITHIN each cell's OTHER genes is untouched, "
          f"but a cell's TOTAL changes when its own touched-gene values change, which "
          f"shifts CPM normalization slightly even though raw column sums don't move)", flush=True)

    # --- n_pred via the production pdex Wilcoxon (compute_de), full context A, all 300 targets
    print("\nrunning production DE (pdex) on the FULL context-A AnnData, before and after...", flush=True)
    var = pd.DataFrame(index=genes)
    tgt_col_ctrl = ["non-targeting"] * ctrl_X.shape[0]
    tgt_col_pred = [p for p in perts for _ in range(400)]

    def run_de(X_pred_part):
        obs = pd.DataFrame({"target_gene": pd.Categorical(tgt_col_ctrl + tgt_col_pred)})
        Xfull = sp.vstack([ctrl_X, X_pred_part], format="csr")
        a = ad.AnnData(X=Xfull, obs=obs, var=var)
        df = compute_de(
            a, backend="pdex", groupby="target_gene", reference="non-targeting",
            mean_calc="arithmetic", epsilon=1e-9, input_type="counts", target_sum=1e6,
            clip_value=None, filter_gene_min_cpm_cell=5.0, fdr_scope="per_pert", threads=16,
        )
        return df

    df_before = run_de(X_before)
    df_after = run_de(X_after)
    print(f"DE table columns: {list(df_before.columns)}", flush=True)

    padj_col = "p_adj"
    target_col = "target"

    import polars as pl
    npred_b = (df_before.filter(pl.col(padj_col) < 0.05).group_by(target_col).len()
               .rename({"len": "n_pred"}))
    npred_a = (df_after.filter(pl.col(padj_col) < 0.05).group_by(target_col).len()
               .rename({"len": "n_pred"}))
    all_targets = pl.DataFrame({target_col: perts})
    npred_b = all_targets.join(npred_b, on=target_col, how="left").fill_null(0)
    npred_a = all_targets.join(npred_a, on=target_col, how="left").fill_null(0)
    med_b = float(npred_b["n_pred"].median())
    med_a = float(npred_a["n_pred"].median())
    print(f"\n*** n_pred median per target: before={med_b:.1f}  after={med_a:.1f} "
          f"(target: <=1500) ***", flush=True)

    out = REPO / "reports" / "pair_swap_variance_injection_check.md"
    out.write_text(
        f"# Pair-swap variance injection, Step 1 (2026-10-01)\n\n"
        f"Base: fire oneday black, context A, K={TOP_K}, gate=CPM>=5.\n\n"
        f"Median touched genes/target: {np.median(n_touched_list):.0f} / {int(base_gate.sum())} gated\n\n"
        f"Pseudobulk (column-sum) invariant: max abs diff = {max_pb_diff:.6e}\n\n"
        f"Variance ratio (median C_pred/C_ctrl): before={ratio_before:.4f} after={ratio_after:.4f}\n\n"
        f"rho: before={rho_b:.6f} (B={B_b:.6f}, claim={claim_b:.6f})  "
        f"after={rho_a:.6f} (B={B_a:.6f}, claim={claim_a:.6f})\n\n"
        f"mean-of-CPM cosine (before vs after): min={cos.min():.8f} median={np.median(cos):.8f}\n\n"
        f"n_pred median/target: before={med_b:.1f} after={med_a:.1f} (target <=1500)\n"
    )
    print(f"\nwritten {out}", flush=True)
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
