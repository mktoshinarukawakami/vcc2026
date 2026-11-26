"""Leave-one-line-out CV of the transfer weights for the PDS-topline sign vote
(2026-08-30). Element 2, weight-learning half.

For a given evaluated harness line (Jurkat / RPE1) the active source set is
LINE_SOURCES[line] (the evaluated line already excluded -- it is NEVER a fold
here, never touched). We LOO over the SOURCE lines: hold one out, build the
weighted-vote delta from the rest, and score it with a PDS proxy against the
held-out line's own measured delta. Objective = mean held-out PDS over folds.

PDS proxy (mirrors cell_eval2.metrics.discrimination defaults: cosine distance,
score = 1 - rank/n, target genes excluded panel-wide). It is computed in
pseudobulk log2FC space, NOT cell_eval2's bulk_lognorm space -- adequate for
ranking ~5 scalar weights, documented as such. Not a leaderboard predictor.

Output: reports/pds_topline_weights_<LINE>.json
  {"weights": {...}, "cv_pds_learned": x, "cv_pds_equal": y, "per_fold": {...}}

CLI: python3 scripts/pds_topline_weights.py [Jurkat RPE1]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from renderer_pds_topline import LINE_SOURCES, load_sources  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

import anndata as ad  # noqa: E402


def _pds_from_P(P, An, excl):
    """P: (n x G) predicted delta; An: (n x G) pre-normalised actual (excl cols
    already zeroed). cosine-distance rank retrieval, score = 1 - midrank/n."""
    if len(excl):
        P = P.copy()
        P[:, excl] = 0.0
    Pn = P / (np.linalg.norm(P, axis=1, keepdims=True) + 1e-12)
    dist = 1.0 - Pn @ An.T
    n = dist.shape[0]
    diag = np.diag(dist)[:, None]
    less = (dist < diag).sum(axis=1)
    equal = (dist == diag).sum(axis=1)
    rank = less + (equal - 1) / 2.0
    return float((1.0 - rank / n).mean())


def vote_delta_fast(fold, w):
    """w aligned to fold['other_names']. Vectorised twin of
    renderer_pds_topline.combine_vote over the fold's precomputed tensors."""
    w = np.asarray(w, dtype=np.float64)
    w = w / w.sum()
    wc = w[None, :, None]                              # (1,k,1)
    sg = fold["sg"]                                    # (T,k,G) int8
    cov = fold["cov"]                                  # (T,k) float
    score = (sg * wc).sum(axis=1)                      # (T,G)
    win = np.sign(score)                               # (T,G)
    agree = (sg == win[:, None, :]) & (cov[:, :, None] > 0) & (win[:, None, :] != 0)
    denom = np.maximum((cov * w[None, :]).sum(axis=1)[:, None], 1e-12)
    mag = (agree * wc * fold["absst"]).sum(axis=1) / denom
    return win * mag


def cv_objective(weights, src_names, folds):
    widx = {s: i for i, s in enumerate(src_names)}
    vals = []
    for f in folds:
        w_fold = np.array([weights[widx[s]] for s in f["other_names"]])
        vals.append(_pds_from_P(vote_delta_fast(f, w_fold), f["An"], f["excl"]))
    return float(np.mean(vals))


def build_folds(line, sources, gene_pos, n_genes):
    src_names = list(sources.keys())
    folds = []
    for held in src_names:
        others = [s for s in src_names if s != held]
        held_d = sources[held]
        tl = [t for t in held_d if any(t in sources[o] for o in others)]
        if len(tl) < 10:
            print(f"  [{line}] fold held={held}: only {len(tl)} usable targets, skipped", flush=True)
            continue
        T, k = len(tl), len(others)
        st = np.zeros((T, k, n_genes), dtype=np.float32)
        cov = np.zeros((T, k), dtype=np.float64)
        for j, o in enumerate(others):
            od = sources[o]
            for i, t in enumerate(tl):
                if t in od:
                    st[i, j] = od[t]
                    cov[i, j] = 1.0
        actual = np.stack([held_d[t] for t in tl], axis=0).astype(np.float64)
        excl = np.array(sorted({gene_pos[t] for t in tl if t in gene_pos}), dtype=int)
        A = actual.copy()
        if len(excl):
            A[:, excl] = 0.0
        An = A / (np.linalg.norm(A, axis=1, keepdims=True) + 1e-12)
        folds.append({"held": held, "other_names": others, "sg": np.sign(st).astype(np.int8),
                      "absst": np.abs(st), "cov": cov, "An": An, "excl": excl, "n": T})
        print(f"  [{line}] fold held={held}: {T} targets x {k} sources", flush=True)
    return folds


def optimise(src_names, folds, seed=0):
    rng = np.random.default_rng(seed)
    n_src = len(src_names)
    best_w, best_v = None, -np.inf
    starts = [np.ones(n_src)] + [rng.dirichlet(np.ones(n_src)) for _ in range(6)]
    for si, w0 in enumerate(starts):
        w0 = w0 / w0.sum()
        res = minimize(lambda w: -cv_objective(np.abs(w) + 1e-9, src_names, folds), w0,
                       method="Nelder-Mead",
                       options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 400})
        w = np.abs(res.x) + 1e-9
        w = w / w.sum()
        v = cv_objective(w, src_names, folds)
        print(f"    start {si}: cv_pds={v:.4f} w={np.round(w, 3)}", flush=True)
        if v > best_v:
            best_v, best_w = v, w
    return best_w, best_v


def main() -> None:
    lines = sys.argv[1:] or ["Jurkat", "RPE1"]
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    for line in lines:
        real = ad.read_h5ad(REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / line / "real.h5ad")
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets_all = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        src_names = LINE_SOURCES[line]
        n_genes = len(genes)
        print(f"\n=== {line}: LOO CV over {src_names} ===")
        sources = load_sources(src_names, targets_all, genes, axis_pos)

        folds = build_folds(line, sources, gene_pos, n_genes)
        equal_w = np.ones(len(src_names))
        cv_equal = cv_objective(equal_w, src_names, folds)
        best_w, cv_best = optimise(src_names, folds)
        print(f"  [{line}] cv_pds equal={cv_equal:.4f}  learned={cv_best:.4f}", flush=True)

        use_w = best_w if cv_best >= cv_equal else equal_w / equal_w.sum()
        used_learned = cv_best >= cv_equal
        widx = {s: i for i, s in enumerate(src_names)}
        per_fold = {}
        for f in folds:
            w_eq = np.array([equal_w[widx[s]] for s in f["other_names"]])
            w_ln = np.array([best_w[widx[s]] for s in f["other_names"]])
            per_fold[f["held"]] = {
                "equal": _pds_from_P(vote_delta_fast(f, w_eq), f["An"], f["excl"]),
                "learned": _pds_from_P(vote_delta_fast(f, w_ln), f["An"], f["excl"]),
            }
        out = {
            "line": line,
            "weights": {s: float(v) for s, v in zip(src_names, use_w)},
            "learned_weights": {s: float(v) for s, v in zip(src_names, best_w)},
            "cv_pds_learned": cv_best,
            "cv_pds_equal": cv_equal,
            "used_learned": bool(used_learned),
            "per_fold": per_fold,
            "note": "pseudobulk-log2FC-space PDS proxy, not cell_eval2 bulk_lognorm; ranks scalars only",
        }
        path = REPO_ROOT / "reports" / f"pds_topline_weights_{line}.json"
        path.write_text(json.dumps(out, indent=2))
        print(f"  written {path}")
        print(f"  weights: { {s: round(float(v), 4) for s, v in zip(src_names, use_w)} }")


if __name__ == "__main__":
    main()
