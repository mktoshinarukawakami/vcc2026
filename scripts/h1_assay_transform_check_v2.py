"""Phase 1, re-evaluated with CENTERED metrics (2026-09-29 user spec,
follow-up). Options 2 (scalar+intercept) and 3 (low-rank) are DROPPED:
the user's diagnosis (confirmed by the earlier discrimination-collapse
check) is that both effectively just add/fit the ACROSS-TARGET SHARED
response, which real delta also carries a lot of -- so raw cosine/sign
-agreement rose only because matching the shared component is easy and
already close to the scoring spec's baseline point `b` (predicting the
mean response), not because target-specific accuracy improved. That is
also exactly why discrimination collapsed.

**Standing rule, going forward: any delta-transform evaluation must use
CENTERED metrics** -- subtract the across-target (gene-wise) mean from
both the transformed prediction and the real delta, WITHIN the
evaluation set, before computing cosine / sign-agreement / discrimination.
This isolates the target-specific signal the shared/common component
would otherwise inflate for free.

Re-evaluates option 1 ONLY (per-gene scalar, NO intercept), refit on
CENTERED training data (own fold's target-wise mean, no eval leakage) so
the shared component doesn't contaminate the per-gene ratio either. Sweeps
the ridge-toward-1 shrinkage strength at 3 levels. Both directions of the
150/150 split.

Decision: proceed to phase 2 (pseudobulk-only application) only if
centered cosine, sign-agreement, AND discrimination ALL improve in BOTH
directions. If any one drops, this assay-transform line is closed. No
new common-component removal is added on top -- anti_share=0.75 already
in self-best, further removal already failed 3 times this session.

CLI: uv run --no-sync python scripts/h1_assay_transform_check_v2.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from h1_assay_transform_check import load_real_h1_delta, build_raw_vote_delta  # noqa: E402

SEED = 111101
LAMBDAS = [0.1, 1.0, 10.0]


def center(M):
    m = M.mean(axis=0, keepdims=True)
    return M - m, m


def fit_scalar_centered(Xc_tr, Yc_tr, lam):
    Sxy = (Xc_tr * Yc_tr).sum(0)
    Sxx = (Xc_tr * Xc_tr).sum(0)
    return (Sxy + lam) / (Sxx + lam)


def median_cosine(A, B):
    num = (A * B).sum(1)
    den = np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-30
    return num / den


def sign_agreement_centered(X_new_c, Y_c, targets_subset, de_df, gene_pos):
    de_sig = de_df[de_df["is_significant"]]
    idx_by_target = {t: i for i, t in enumerate(targets_subset)}
    total, agree = 0, 0
    for t, rows in de_sig.groupby("target_gene"):
        i = idx_by_target.get(t)
        if i is None:
            continue
        for _, r in rows.iterrows():
            gi = gene_pos.get(r["gene"])
            if gi is None:
                continue
            total += 1
            if np.sign(X_new_c[i, gi]) == np.sign(Y_c[i, gi]):
                agree += 1
    return agree / total if total else float("nan")


def discrimination_acc(X_new_c, Y_c):
    n = X_new_c.shape[0]
    Xn = X_new_c / (np.linalg.norm(X_new_c, axis=1, keepdims=True) + 1e-30)
    Yn = Y_c / (np.linalg.norm(Y_c, axis=1, keepdims=True) + 1e-30)
    sim = Yn @ Xn.T
    pred_idx = sim.argmax(axis=1)
    return float((pred_idx == np.arange(n)).mean())


def main() -> None:
    targets, Y = load_real_h1_delta()
    X, genes, gene_pos = build_raw_vote_delta(targets)
    de_df = pd.read_parquet(REPO / "data" / "processed" / "de_tables" / "vcc2025_H1_none_n50_d20000_s0.parquet")

    rng = np.random.default_rng(SEED)
    order = rng.permutation(len(targets))
    fold_a, fold_b = order[:150], order[150:]

    results = []
    for fold_name, train_idx, test_idx in (("A->B", fold_a, fold_b), ("B->A", fold_b, fold_a)):
        X_tr, Y_tr = X[train_idx], Y[train_idx]
        X_te, Y_te = X[test_idx], Y[test_idx]
        test_targets = [targets[i] for i in test_idx]

        # centered baseline (no transform), eval-set-own centering
        X_te_c0, _ = center(X_te)
        Y_te_c0, _ = center(Y_te)
        base_cos = np.median(median_cosine(X_te_c0, Y_te_c0))
        base_sign = sign_agreement_centered(X_te_c0, Y_te_c0, test_targets, de_df, gene_pos)
        base_disc = discrimination_acc(X_te_c0, Y_te_c0)
        print(f"\n=== fold {fold_name} ===", flush=True)
        print(f"  CENTERED BASELINE (no transform): cos_median={base_cos:.4f} "
              f"sign_agree={base_sign:.4f} disc_acc={base_disc:.4f}", flush=True)
        results.append(dict(fold=fold_name, lam=None, method="centered_baseline",
                            cos_median=base_cos, sign_agree=base_sign, disc_acc=base_disc))

        # fit on CENTERED training data (train-fold-own mean, no eval leakage)
        Xc_tr, _ = center(X_tr)
        Yc_tr, _ = center(Y_tr)
        for lam in LAMBDAS:
            g = fit_scalar_centered(Xc_tr, Yc_tr, lam)
            X_new_te = X_te * g[None, :]  # apply to RAW test X (transform itself needs no centering to apply)
            X_new_te_c, _ = center(X_new_te)
            cos = np.median(median_cosine(X_new_te_c, Y_te_c0))
            sign = sign_agreement_centered(X_new_te_c, Y_te_c0, test_targets, de_df, gene_pos)
            disc = discrimination_acc(X_new_te_c, Y_te_c0)
            print(f"  [scalar, lam={lam}] cos_median={cos:.4f} sign_agree={sign:.4f} disc_acc={disc:.4f}",
                  flush=True)
            results.append(dict(fold=fold_name, lam=lam, method="scalar_centered_fit",
                                cos_median=cos, sign_agree=sign, disc_acc=disc))

    df_out = pd.DataFrame(results)
    out = REPO / "reports" / "h1_assay_transform_check_v2_centered.csv"
    df_out.to_csv(out, index=False)
    print(f"\nwritten {out}", flush=True)
    print(df_out.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
