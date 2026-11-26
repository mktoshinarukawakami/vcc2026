"""Task 2 (2026-09-08, user instruction): sign-accuracy x coverage curve for
the co-expression channel, and how the optimal transfer/co-expression weight
tracks distance from the transcription source.

Motivation (user's framing): the cell channel of the VCC score pays roughly
as `(2*acc - 1) * coverage`. A tiny high-accuracy tier barely moves the
metric; a broad mediocre tier can move it much more:

    93.6% x  1%  -> (2*.936-1) * .01 = 0.009
    75%   x 20%  -> (2*.75 -1) * .20 = 0.100   (11x better)

A prior pass hit 93.6% sign accuracy at |r|>0.10 but only ~1% coverage
(67-109 genes/pert) and moved nothing. This script sweeps |r| finely to
look for a point that is actually worth wiring in.

Signals evaluated, per (target t, gene g) over each hold-out line's OWN real
significant DE pairs (p_adj<0.05, target != feature; real_sign = sign lfc):

  (1) transfer      : sign of the transferred pseudobulk delta.
                      variants: orion-pooled (HCT116+HEK293T), and a
                      2-source vote orion+K562-GWPS ("Orion+K562", the
                      current production backbone's delta suppliers).
  (2) coexpression  : predicted_sign(g) = -sign(r(t,g)), r = Pearson corr
                      of t vs g across the hold-out line's OWN NTC cells
                      (log1p CPM). No perturbation data used -> production
                      -usable for any context we get control cells for.
  (3) integration   : (a) agreement gate  (transfer_sign if == coexpr_sign
                          else abstain), and
                      (b) weighted sign vote  sign((1-w)*transfer_sign +
                          w*coexpr_sign) over a w grid (full coverage).

|r| thresholds: 0.20 / 0.10 / 0.05 / 0.02 / 0.01 / none.

Reported per (signal, threshold):
  - sign accuracy and n evaluated
  - coverage as genes/perturbation (mean over targets, computed over ALL
    axis genes, g != t -- production-relevant, not just the real-sig subset)
  - coverage as a fraction of all axis genes, AND as a fraction of the
    line's real-significant pair count
  - yield_realsig = (2*acc - 1) * (n_eval / n_realsig)   <- the decision
    metric; the point that maximises it is what we want
  - yield_allgenes = (2*acc - 1) * (genes_per_pert / n_axis_genes)

Distance from transcription source: 1 - Pearson r (and 1 - cosine) between
the hold-out line's own NTC CPM profile (log1p) and Orion's pooled NTC CPM
profile, on the shared axis. Then, per line, the weight w* that maximises
yield_realsig for the weighted-vote integration -- giving a (distance, w*)
pair per line that a D/E/F context can interpolate once its control
profile is in hand.

CLI: uv run --no-sync python scripts/coexpr_accuracy_coverage_curve.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import anndata as ad  # noqa: E402
from coexpression_sign_predict import compute_target_rows_corr  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "coexpr_accuracy_coverage_curve.md"
K562_GWPS_DELTA = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"
THRESHOLDS = [0.20, 0.10, 0.05, 0.02, 0.01, 0.0]
W_GRID = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
LINES = [
    ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
     REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
    ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
     REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
]


def load_k562_gwps_delta(targets: list[str]) -> dict[str, np.ndarray]:
    d = pd.read_parquet(K562_GWPS_DELTA)
    want = set(targets)
    out: dict[str, np.ndarray] = {}
    for r in d.itertuples(index=False):
        if r.target_gene in want:
            out[r.target_gene] = np.asarray(r.delta, dtype=np.float64)
    return out


def orion_ntc_cpm(axis_ids: list[str]) -> np.ndarray:
    """Orion pooled non-targeting CPM on the canonical axis."""
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    ntc = pb[pb["target_gene"] == "non-targeting"]
    axis_pos = {g: i for i, g in enumerate(axis_ids)}
    # orion pseudobulk counts are on orion's own axis; resolve via the canonical
    # axis the same way compute_signals_ensembl does (it aligns to resolve_active_axis).
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    acc = np.zeros(len(axis_ids), dtype=np.float64)
    for r in ntc.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        # counts are aligned to axis.ensembl_ids (the pseudobulk builder writes
        # on the active axis); axis_ids IS axis.ensembl_ids here.
        if counts.shape[0] == len(axis_ids):
            acc += counts
    total = acc.sum()
    return acc / max(total, 1.0) * 1e6


def profile_distance(a_cpm: np.ndarray, b_cpm: np.ndarray) -> dict:
    """Distance between two CPM profiles on a shared axis. log1p, genes where
    BOTH are > 0.1 CPM (avoid the shared-zero mass dominating the corr)."""
    keep = (a_cpm > 0.1) & (b_cpm > 0.1)
    la = np.log1p(a_cpm[keep])
    lb = np.log1p(b_cpm[keep])
    r = float(np.corrcoef(la, lb)[0, 1])
    cos = float(la @ lb / (np.linalg.norm(la) * np.linalg.norm(lb)))
    l1 = float(np.abs(la / la.sum() - lb / lb.sum()).sum())
    return {"n_genes": int(keep.sum()), "pearson_r": r, "one_minus_r": 1 - r,
            "cosine": cos, "one_minus_cos": 1 - cos, "l1_norm_logcpm": l1}


def build_pair_frame(label: str, de_path: Path, real_path: Path, axis) -> tuple[pd.DataFrame, dict]:
    axis_ids = axis.ensembl_ids
    gene_pos_axis = {g: i for i, g in enumerate(axis_ids)}

    de = pd.read_parquet(de_path)
    sig = de[(de["p_adj"] < 0.05) & (de["target"] != de["feature"])][
        ["target", "feature", "log2_fold_change"]]
    targets = sig["target"].unique().tolist()

    delta_orion, _z, _s = compute_signals_ensembl(axis_ids, targets)
    k562 = load_k562_gwps_delta(targets)

    real = ad.read_h5ad(real_path)
    genes = list(real.var_names)
    local_pos = {g: i for i, g in enumerate(genes)}
    r_rows = compute_target_rows_corr(real, targets, genes)

    # hold-out NTC CPM profile on the canonical axis (for distance)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.float64)
    local_bulk = ntc_X.sum(0)
    holdout_cpm_axis = np.zeros(len(axis_ids))
    for g, li in local_pos.items():
        ai = gene_pos_axis.get(g)
        if ai is not None:
            holdout_cpm_axis[ai] = local_bulk[li]
    holdout_cpm_axis = holdout_cpm_axis / max(holdout_cpm_axis.sum(), 1.0) * 1e6

    # ---- per real-significant pair: assemble all signals ----
    rows = []
    for t, g, lfc in sig.itertuples(index=False):
        ai, li = gene_pos_axis.get(g), local_pos.get(g)
        if ai is None or li is None:
            continue
        rs = np.sign(lfc)
        if rs == 0:
            continue
        do = delta_orion.get(t)
        ov = do[ai] if do is not None else 0.0
        kv = k562[t][ai] if t in k562 else 0.0
        rr = r_rows.get(t)
        rval = rr[li] if rr is not None else 0.0
        rows.append((t, g, rs,
                     np.sign(ov) if ov != 0 else np.nan,
                     np.sign(kv) if kv != 0 else np.nan,
                     -np.sign(rval) if rval != 0 else np.nan,
                     abs(rval)))
    pf = pd.DataFrame(rows, columns=["target", "gene", "real_sign", "orion_sign",
                                     "k562_sign", "coexpr_sign", "abs_r"])

    # transfer 2-source vote: orion + k562 (each ±1 or nan); sum-sign, nan if both nan
    tv = pf[["orion_sign", "k562_sign"]].to_numpy()
    s = np.nansum(tv, axis=1)
    allnan = np.all(np.isnan(tv), axis=1)
    pf["transfer_vote_sign"] = np.where(allnan, np.nan, np.sign(s))
    pf.loc[pf["transfer_vote_sign"] == 0, "transfer_vote_sign"] = np.nan  # orion/k562 disagree 1v1

    meta = {"targets": targets, "n_realsig": len(pf), "n_targets": len(targets),
            "genes": genes, "local_pos": local_pos, "gene_pos_axis": gene_pos_axis,
            "delta_orion": delta_orion, "k562": k562, "r_rows": r_rows,
            "holdout_cpm_axis": holdout_cpm_axis, "n_axis_genes": len(axis_ids)}
    return pf, meta


def coverage_genes_per_pert(meta: dict, thr: float, sign_fn) -> tuple[float, float]:
    """Mean over targets of #{g != t : |r(t,g)| >= thr and sign_fn gives a
    non-nan call}, computed over ALL local genes. Returns (genes_per_pert,
    frac_of_axis_genes)."""
    genes = meta["genes"]
    local_pos = meta["local_pos"]
    gene_pos_axis = meta["gene_pos_axis"]
    r_rows = meta["r_rows"]
    delta_orion = meta["delta_orion"]
    k562 = meta["k562"]
    n_local = len(genes)
    local_to_axis = np.array([gene_pos_axis.get(g, -1) for g in genes])
    valid = local_to_axis >= 0

    counts = []
    for t in meta["targets"]:
        rr = r_rows.get(t)
        if rr is None:
            continue
        rmask = np.abs(rr) >= thr
        si = local_pos.get(t)
        if si is not None:
            rmask = rmask.copy()
            rmask[si] = False
        # non-nan sign call
        call = sign_fn(t, local_to_axis, valid, rr)
        counts.append(int((rmask & np.isfinite(call) & (call != 0)).sum()))
    gpp = float(np.mean(counts)) if counts else float("nan")
    return gpp, gpp / meta["n_axis_genes"]


def sign_fns(meta: dict):
    """Return dict name -> fn(t, local_to_axis, valid, r_row) -> per-local-gene
    signed prediction array (nan where no call)."""
    delta_orion = meta["delta_orion"]
    k562 = meta["k562"]

    def orion(t, l2a, valid, rr):
        out = np.full(l2a.shape[0], np.nan)
        do = delta_orion.get(t)
        if do is not None:
            out[valid] = np.sign(do[l2a[valid]])
        out[out == 0] = np.nan
        return out

    def transfer_vote(t, l2a, valid, rr):
        do = delta_orion.get(t)
        o = np.full(l2a.shape[0], np.nan)
        if do is not None:
            o[valid] = np.sign(do[l2a[valid]])
        k = np.full(l2a.shape[0], np.nan)
        if t in k562:
            k[valid] = np.sign(k562[t][l2a[valid]])
        st = np.nansum(np.stack([o, k]), axis=0)
        both = np.isnan(o) & np.isnan(k)
        v = np.where(both, np.nan, np.sign(st))
        v[v == 0] = np.nan
        return v

    def coexpr(t, l2a, valid, rr):
        v = -np.sign(rr)
        v[v == 0] = np.nan
        return v

    def agree(t, l2a, valid, rr):
        tv = transfer_vote(t, l2a, valid, rr)
        cv = coexpr(t, l2a, valid, rr)
        return np.where(tv == cv, tv, np.nan)

    def weighted(w):
        def f(t, l2a, valid, rr):
            tv = transfer_vote(t, l2a, valid, rr)
            cv = coexpr(t, l2a, valid, rr)
            tv0 = np.nan_to_num(tv)
            cv0 = np.nan_to_num(cv)
            s = (1 - w) * tv0 + w * cv0
            v = np.sign(s)
            v[(np.isnan(tv) & np.isnan(cv)) | (v == 0)] = np.nan
            return v
        return f

    return {"orion": orion, "transfer_vote": transfer_vote, "coexpr": coexpr,
            "agree": agree, "weighted": weighted}


def pair_acc(pf: pd.DataFrame, thr: float, pred_col_or_fn) -> tuple[float, int]:
    sel = pf[pf["abs_r"] >= thr]
    if callable(pred_col_or_fn):
        pred = pred_col_or_fn(sel)
    else:
        pred = sel[pred_col_or_fn]
    m = np.isfinite(pred) & (pred != 0)
    if m.sum() == 0:
        return float("nan"), 0
    return float((pred[m] == sel["real_sign"][m]).mean()), int(m.sum())


def weighted_pred(pf_sel: pd.DataFrame, w: float) -> np.ndarray:
    tv = pf_sel["transfer_vote_sign"].to_numpy()
    cv = pf_sel["coexpr_sign"].to_numpy()
    s = (1 - w) * np.nan_to_num(tv) + w * np.nan_to_num(cv)
    v = np.sign(s)
    v[(np.isnan(tv) & np.isnan(cv)) | (v == 0)] = np.nan
    return v


def main() -> None:
    axis = resolve_active_axis()
    orion_cpm = orion_ntc_cpm(axis.ensembl_ids)

    out = ["# Task 2: co-expression sign-accuracy x coverage curve\n",
           "yield_realsig = (2*acc - 1) * (n_eval / n_realsig). "
           "The point maximising it is the target.\n"]
    dist_rows = []

    for label, de_path, real_path in LINES:
        print(f"=== {label} ===", flush=True)
        pf, meta = build_pair_frame(label, de_path, real_path, axis)
        fns = sign_fns(meta)
        n_rs = meta["n_realsig"]
        dist = profile_distance(meta["holdout_cpm_axis"], orion_cpm)
        print(f"  {n_rs} real-sig pairs, {meta['n_targets']} targets; "
              f"dist to Orion NTC: 1-r={dist['one_minus_r']:.4f} 1-cos={dist['one_minus_cos']:.4f}",
              flush=True)

        out.append(f"\n## {label}\n")
        out.append(f"- real-significant pairs: {n_rs}; targets: {meta['n_targets']}; "
                   f"axis genes: {meta['n_axis_genes']}")
        out.append(f"- distance to Orion NTC profile (shared {dist['n_genes']} genes >0.1 CPM): "
                   f"1-pearson_r = **{dist['one_minus_r']:.4f}**, 1-cosine = {dist['one_minus_cos']:.4f}, "
                   f"L1(norm log-CPM) = {dist['l1_norm_logcpm']:.4f}\n")

        # ---- fixed signals x threshold ----
        out.append("| signal | \\|r\\|>= | acc | n_eval | genes/pert | cov %axis | cov %realsig | "
                   "yield_realsig | yield_allgenes |")
        out.append("|---|---|---|---|---|---|---|---|---|")
        signal_cols = [("transfer:orion", "orion_sign", fns["orion"]),
                       ("transfer:orion+K562", "transfer_vote_sign", fns["transfer_vote"]),
                       ("coexpr", "coexpr_sign", fns["coexpr"]),
                       ("integ:agree", None, fns["agree"])]
        for name, col, covfn in signal_cols:
            for thr in THRESHOLDS:
                if col is not None:
                    acc, n_eval = pair_acc(pf, thr, col)
                else:  # agree: compute from pf columns
                    def _agree_pred(sel):
                        tv = sel["transfer_vote_sign"].to_numpy()
                        cv = sel["coexpr_sign"].to_numpy()
                        return np.where(tv == cv, tv, np.nan)
                    acc, n_eval = pair_acc(pf, thr, _agree_pred)
                gpp, cov_axis = coverage_genes_per_pert(meta, thr, covfn)
                yr = (2 * acc - 1) * (n_eval / n_rs) if np.isfinite(acc) else float("nan")
                ya = (2 * acc - 1) * cov_axis if np.isfinite(acc) else float("nan")
                out.append(f"| {name} | {thr:g} | {acc:.4f} | {n_eval} | {gpp:.1f} | "
                           f"{cov_axis*100:.2f}% | {n_eval/n_rs*100:.2f}% | {yr:.4f} | {ya:.4f} |")

        # ---- weighted integration: w grid x threshold, find best yield_realsig ----
        out.append(f"\n### {label}: weighted vote  sign((1-w)*transfer + w*coexpr)\n")
        out.append("| w | \\|r\\|>= | acc | n_eval | cov %realsig | yield_realsig |")
        out.append("|---|---|---|---|---|---|")
        best = (-1.0, None)
        for w in W_GRID:
            for thr in THRESHOLDS:
                acc, n_eval = pair_acc(pf, thr, lambda s, w=w: weighted_pred(s, w))
                yr = (2 * acc - 1) * (n_eval / n_rs) if np.isfinite(acc) else float("nan")
                if np.isfinite(yr) and yr > best[0]:
                    best = (yr, (w, thr, acc, n_eval))
                if thr in (0.0, 0.05, 0.10):
                    out.append(f"| {w:g} | {thr:g} | {acc:.4f} | {n_eval} | "
                               f"{n_eval/n_rs*100:.2f}% | {yr:.4f} |")
        out.append(f"\n**best yield_realsig = {best[0]:.4f}** at w={best[1][0]:g}, "
                   f"|r|>={best[1][1]:g} (acc={best[1][2]:.4f}, n_eval={best[1][3]}, "
                   f"{best[1][3]/n_rs*100:.2f}% of real-sig)\n")

        # w* at the no-threshold operating point (full coverage) too
        w_star_full = max(W_GRID, key=lambda w: (2 * pair_acc(pf, 0.0, lambda s, w=w: weighted_pred(s, w))[0] - 1)
                          * (pair_acc(pf, 0.0, lambda s, w=w: weighted_pred(s, w))[1] / n_rs))
        acc_wsf, n_wsf = pair_acc(pf, 0.0, lambda s: weighted_pred(s, w_star_full))
        dist_rows.append({"line": label, "one_minus_r": dist["one_minus_r"],
                          "one_minus_cos": dist["one_minus_cos"],
                          "w_star_bestyield": best[1][0], "thr_bestyield": best[1][1],
                          "w_star_fullcov": w_star_full,
                          "acc_fullcov": acc_wsf,
                          "yield_fullcov": (2 * acc_wsf - 1) * (n_wsf / n_rs)})

    # ---- distance vs optimal weight ----
    out.append("\n## Distance from transcription source vs optimal weight\n")
    dd = pd.DataFrame(dist_rows)
    _cols = list(dd.columns)
    out.append("| " + " | ".join(_cols) + " |")
    out.append("|" + "|".join(["---"] * len(_cols)) + "|")
    for _, _r in dd.iterrows():
        out.append("| " + " | ".join(
            f"{_r[c]:.4f}" if isinstance(_r[c], (int, float, np.floating)) else str(_r[c])
            for c in _cols) + " |")
    out.append("")
    if len(dd) == 2:
        d0, d1 = dd.iloc[0], dd.iloc[1]
        slope = (d1["w_star_fullcov"] - d0["w_star_fullcov"]) / \
                (d1["one_minus_r"] - d0["one_minus_r"] + 1e-12)
        intercept = d0["w_star_fullcov"] - slope * d0["one_minus_r"]
        out.append(f"\nLinear w*(dist) through the two lines (full-coverage operating point, "
                   f"distance = 1 - pearson_r of NTC log-CPM profiles):\n")
        out.append(f"    w*  =  {slope:.4f} * (1 - r)  +  {intercept:.4f}\n")
        out.append("A D/E/F context: compute 1 - pearson_r of its NTC log-CPM profile vs Orion's, "
                   "plug in, clip to [0, 1]. Two anchor points only -- treat as a first guess, "
                   "not a fitted law.")

    REPORT_PATH.write_text("\n".join(out))
    dd.to_csv(REPO_ROOT / "reports" / "coexpr_accuracy_coverage_curve_distance.csv", index=False)
    print(f"\nwritten {REPORT_PATH}", flush=True)


if __name__ == "__main__":
    main()
