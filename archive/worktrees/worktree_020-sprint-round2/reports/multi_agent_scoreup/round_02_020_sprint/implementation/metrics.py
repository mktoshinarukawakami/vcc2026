"""Sealed-evaluation metrics (numpy only). Every definition is stated in PROTOCOL.md section 5.

Conventions: P = predicted effect, T = true effect, both float[N, G] in the evaluation space, rows = evaluation
targets of one fold (same order), N >= 2. `feat` = bool[N, G] per-row feature mask (global gene mask minus the
row's own target gene); `panel_feat` = bool[G] (global gene mask minus EVERY evaluation target's gene).
Zero-norm vectors have cosine 0 by definition.
"""
from __future__ import annotations

import numpy as np

from .common import TOP_K_SIGN

EPS = 1e-30


REL_ZERO = 1e-9


def center(X: np.ndarray) -> np.ndarray:
    """Subtract the across-target (row) mean per gene, within the evaluation set. Rows whose centred norm is
    below REL_ZERO x the largest uncentred row norm are set exactly to 0 (float residue of a shared-only row)."""
    X = np.asarray(X, dtype=np.float64)
    C = X - X.mean(axis=0, keepdims=True)
    scale = np.linalg.norm(X, axis=1).max() if X.size else 0.0
    C[np.linalg.norm(C, axis=1) <= REL_ZERO * scale] = 0.0
    return C


def row_cosine(A: np.ndarray, B: np.ndarray, feat: np.ndarray) -> np.ndarray:
    A = np.where(feat, A, 0.0)
    B = np.where(feat, B, 0.0)
    na, nb = np.linalg.norm(A, axis=1), np.linalg.norm(B, axis=1)
    num = (A * B).sum(axis=1)
    out = np.zeros(A.shape[0])
    ok = (na > 0) & (nb > 0)
    out[ok] = num[ok] / (na[ok] * nb[ok])
    return out


def centered_cosine(P, T, feat) -> np.ndarray:
    """Per-target cosine of center(P)_i and center(T)_i over feat_i."""
    return row_cosine(center(P), center(T), feat)


def raw_cosine(P, T, feat) -> np.ndarray:
    return row_cosine(np.asarray(P, float), np.asarray(T, float), feat)


def strong_quartile_index(T, feat) -> np.ndarray:
    """Rows in the top quartile of the TRUE raw response norm ||T_i|| over feat_i: the ceil(N/4) largest,
    ties broken by row order (stable)."""
    n = np.linalg.norm(np.where(feat, np.asarray(T, float), 0.0), axis=1)
    k = int(np.ceil(len(n) / 4.0))
    order = np.argsort(-n, kind="stable")
    return np.sort(order[:k])


def strong_quartile_cosine(P, T, feat) -> float:
    """Median centered cosine (centering over the FULL evaluation set) over the strong quartile."""
    cc = centered_cosine(P, T, feat)
    return float(np.median(cc[strong_quartile_index(T, feat)]))


def topk_sign_agreement(P, T, feat, k: int = TOP_K_SIGN, centered: bool = True) -> np.ndarray:
    """Per target: among feat genes with T != 0, the k with largest |T| (stable by gene index on ties);
    fraction with sign(P) == sign(T). sign(P) == 0 counts as a disagreement. centered=True uses center(P),
    center(T) (gate version); centered=False uses the raw effects (diagnostic)."""
    Pm = center(P) if centered else np.asarray(P, float)
    Tm = center(T) if centered else np.asarray(T, float)
    out = np.zeros(Pm.shape[0])
    for i in range(Pm.shape[0]):
        cand = np.flatnonzero(feat[i] & (Tm[i] != 0))
        if cand.size == 0:
            out[i] = np.nan
            continue
        top = cand[np.argsort(-np.abs(Tm[i, cand]), kind="stable")[:k]]
        out[i] = float(np.mean(np.sign(Pm[i, top]) == np.sign(Tm[i, top])))
    return out


def mse_proxy(P, T, feat, scale: str = "optimal") -> dict:
    """Energy-weighted pseudobulk MSE proxy (ratio of sums, like the official N_p / D_p sums):
        mse(s) = sum_i sum_{g in feat_i} (s P_ig - T_ig)^2 / sum_i sum_{g in feat_i} T_ig^2
    scale='optimal': s* = max(0, <P,T>_F / <P,P>_F) -- ONE global non-negative scalar per fold (stands in for the
    production per-context amplitude m; never per target); scale='unit': s = 1.
    Zero prediction -> 1.0. Also returns the energy-weighted cosine <P,T>_F / (|P|_F |T|_F)."""
    P = np.where(feat, np.asarray(P, float), 0.0)
    T = np.where(feat, np.asarray(T, float), 0.0)
    pp, tt, pt = float((P * P).sum()), float((T * T).sum()), float((P * T).sum())
    if tt <= 0:
        return {"mse": np.nan, "scale": np.nan, "ew_cosine": np.nan}
    if scale == "optimal":
        s = max(0.0, pt / pp) if pp > 0 else 0.0
    elif scale == "unit":
        s = 1.0
    else:
        raise ValueError(scale)
    mse = float(((s * P - T) ** 2).sum() / tt)
    ewc = pt / np.sqrt(pp * tt) if pp > 0 else 0.0
    return {"mse": mse, "scale": s, "ew_cosine": float(ewc)}


def retrieval_scores(P, T, panel_feat, centered: bool) -> dict:
    """PDS-style retrieval: cosine distance d_ij = 1 - cos(P_i, T_j) over panel_feat (one fixed column set for
    the whole N x N matrix). 0-based midrank rank_i = #{j != i: d_ij < d_ii} + 0.5 #{j != i: d_ij == d_ii};
    score_i = 1 - rank_i / (N - 1). Returns per-target scores, their mean, top-1 rate."""
    Pm = center(P) if centered else np.asarray(P, float)
    Tm = center(T) if centered else np.asarray(T, float)
    Pm = Pm[:, panel_feat]
    Tm = Tm[:, panel_feat]
    n = Pm.shape[0]
    if n < 2:
        raise ValueError("retrieval needs >= 2 targets")
    pn, tn = np.linalg.norm(Pm, axis=1), np.linalg.norm(Tm, axis=1)
    Pu = np.divide(Pm, pn[:, None], out=np.zeros_like(Pm), where=pn[:, None] > 0)
    Tu = np.divide(Tm, tn[:, None], out=np.zeros_like(Tm), where=tn[:, None] > 0)
    S = Pu @ Tu.T
    D = 1.0 - S
    diag = np.diag(D)[:, None]
    off = ~np.eye(n, dtype=bool)
    closer = ((D < diag) & off).sum(axis=1)
    ties = ((D == diag) & off).sum(axis=1)
    rank = closer + 0.5 * ties
    score = 1.0 - rank / (n - 1)
    return {"per_target": score, "mean": float(score.mean()), "top1": float(np.mean(rank == 0))}


def pds_like(P, T, panel_feat) -> dict:
    """Mimic of cell-eval2 `pds_cosine` (vcc2026 profile): uncentered effects vs the real control, cosine
    distance, rank denominator n-1, midrank ties, panel-wide target-gene exclusion."""
    return retrieval_scores(P, T, panel_feat, centered=False)


def same_target_retrieval(P, T, panel_feat) -> dict:
    """Centered variant (standing rule): rank of the true target among the fold's evaluation targets."""
    return retrieval_scores(P, T, panel_feat, centered=True)


def nonfinite_count(X) -> int:
    return int((~np.isfinite(np.asarray(X, dtype=np.float64))).sum())


def axis_mask_exact(pred_genes, ref_genes, pred_targets, query_targets, pred_shape, mask_sha, ref_mask_sha) -> dict:
    """Exact equality of gene axis (order), row order, shape and the gene-mask SHA-256."""
    ga = np.asarray(pred_genes).astype(str)
    gb = np.asarray(ref_genes).astype(str)
    checks = {
        "genes_equal": bool(ga.shape == gb.shape and np.array_equal(ga, gb)),
        "targets_equal": list(map(str, pred_targets)) == list(map(str, query_targets)),
        "shape_ok": tuple(pred_shape) == (len(query_targets), len(gb)),
        "mask_sha_equal": mask_sha == ref_mask_sha,
    }
    checks["exact"] = all(checks.values())
    return checks


def build_feature_masks(gene_mask: np.ndarray, genes, targets) -> tuple[np.ndarray, np.ndarray]:
    """feat[i] = gene_mask minus own target gene; panel_feat = gene_mask minus all evaluation-target genes."""
    gpos = {g: i for i, g in enumerate(np.asarray(genes).astype(str))}
    feat = np.repeat(np.asarray(gene_mask, bool)[None, :], len(targets), axis=0)
    panel = np.asarray(gene_mask, bool).copy()
    for i, t in enumerate(targets):
        j = gpos.get(str(t))
        if j is not None:
            feat[i, j] = False
            panel[j] = False
    return feat, panel


def all_metrics(P, T, feat, panel_feat) -> dict:
    """Fold-level statistics (medians over targets for per-target metrics)."""
    cc = centered_cosine(P, T, feat)
    rc = raw_cosine(P, T, feat)
    sg = topk_sign_agreement(P, T, feat, centered=True)
    sgr = topk_sign_agreement(P, T, feat, centered=False)
    m_opt = mse_proxy(P, T, feat, "optimal")
    m_unit = mse_proxy(P, T, feat, "unit")
    m_ctr = mse_proxy(center(P), center(T), feat, "optimal")
    st = same_target_retrieval(P, T, panel_feat)
    pl = pds_like(P, T, panel_feat)
    sq = strong_quartile_index(T, feat)
    return {
        "n_targets": int(P.shape[0]),
        "centered_cosine": float(np.median(cc)),
        "centered_cosine_mean": float(np.mean(cc)),
        "strong_quartile_cosine": float(np.median(cc[sq])),
        "strong_quartile_raw_cosine": float(np.median(rc[sq])),
        "raw_cosine": float(np.median(rc)),
        "top100_sign": float(np.nanmedian(sg)),
        "top100_sign_raw": float(np.nanmedian(sgr)),
        "mse_proxy": m_opt["mse"],
        "mse_proxy_scale": m_opt["scale"],
        "ew_cosine": m_opt["ew_cosine"],
        "mse_proxy_unit": m_unit["mse"],
        "mse_proxy_centered": m_ctr["mse"],
        "same_target_retrieval": st["mean"],
        "same_target_top1": st["top1"],
        "pds_like": pl["mean"],
        "pds_like_top1": pl["top1"],
    }
