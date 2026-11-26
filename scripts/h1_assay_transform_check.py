"""Phase 1 (2026-09-29 user spec): learn and validate an assay transform
(3' v3 -> 10x Flex) on H1 data, no rendering, no reference beyond H1's own
real measurements, no submission slot.

Hypothesis: our delta sources (Orion HCT116/HEK293T, K562-GWPS) are ALL
3' v3, but VCC2026's contexts A/B/C are 10x Flex -- and we've separately
measured that even the SAME cell line (K562) shows correlation dropping to
0.22-0.31 across that assay difference. Top teams' repeatedly-mentioned
"H1 program weights / gene-program transfer weights learned on the 2025
H1 Flex data" is hypothesized to be exactly this assay correction -- we
use H1 as a VOTE SOURCE but have never used it as TRAINING DATA to learn
an assay transform.

X = our current pipeline's RAW VOTE delta (K562-GWPS + Orion HCT116/HEK293T,
    ratio 3:1:1, reference pseudo_count=3e5 -- matches mugi-cha's
    pseudobulk-target construction) for H1's OWN 300 targets, on the
    canonical 18102-gene axis. Deliberately BEFORE ctrl_cov_deflate/
    z-ramp/clip/promoter-override/anti_share -- those are all
    context-specific rendering steps tied to a particular real context's
    control cells, not meaningful in the abstract "H1 gene space"; this
    uses the platform-agnostic, purely-source-driven vote as the cleanest
    comparison point for an assay-mismatch hypothesis. Documented here as
    a deliberate scope choice, not an oversight.
Y = REAL H1 delta (Flex), computed from data/processed/vcc2025/pseudobulk.parquet's
    raw counts (target vs non-targeting control, CPM log2FC).

Split: H1's 300 targets into two folds of 150 (fixed seed), 2-fold CV --
fit on one half, evaluate on the other, in both directions. Evaluation-
fold information NEVER touches training in either fold.

Transforms (simplest first), fit per training fold, applied to the other:
  1. per-gene scalar g_g, ridge-shrunk toward 1: g_g = (S_xy + lam)/(S_xx + lam)
  2. per-gene scalar + intercept: OLS per gene (2 params, 150 samples)
  3. low-rank linear map Y ~= X @ W, rank in {8,16,32}: SVD of X_train's
     leading right-singular directions (the dominant "gene program" axes
     in OUR predicted delta space), ridge-regress Y_train in that reduced
     space, map back -- W is rank<=r by construction.

Evaluation on the HELD-OUT fold, before vs after each transform:
  (a) median per-target cosine(transformed X, real Y) -- PDS/MSE proxy
  (b) sign-agreement rate on genes real DE calls significant for that
      target (data/processed/de_tables/vcc2025_H1_none_n50_d20000_s0.parquet,
      n=50 chosen for widest target coverage, 148/301) -- NMAE/FID/REACH proxy
  (c) target self-discrimination: for each held-out target's real Y, is
      the closest (by cosine) transformed-X among ALL held-out targets
      the correct one? -- PDS proxy

CLI: uv run --no-sync python scripts/h1_assay_transform_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

PC = 3e5  # matches mugi-cha's pseudobulk-target source pseudo-count
SEED = 111101
RIDGE_LAMBDA_SCALAR = 1.0
RIDGE_LAMBDA_LOWRANK = 1.0
RANKS = [8, 16, 32]


def load_real_h1_delta():
    df = pd.read_parquet(REPO / "data" / "processed" / "vcc2025" / "pseudobulk.parquet")
    ctrl_row = df[df["target_gene"] == "non-targeting"].iloc[0]
    ctrl_counts = np.asarray(ctrl_row["counts"], dtype=np.float64)
    ctrl_cpm = ctrl_counts / max(ctrl_counts.sum(), 1.0) * 1e6
    targets_df = df[df["target_gene"] != "non-targeting"].reset_index(drop=True)
    targets = targets_df["target_gene"].tolist()
    n_genes = len(ctrl_counts)
    Y = np.zeros((len(targets), n_genes))
    for i, row in targets_df.iterrows():
        c = np.asarray(row["counts"], dtype=np.float64)
        cpm = c / max(c.sum(), 1.0) * 1e6
        Y[i] = np.log2((cpm + 1.0) / (ctrl_cpm + 1.0))
    return targets, Y


def build_raw_vote_delta(targets):
    axis = resolve_active_axis()
    genes = list(axis.ensembl_ids)
    axis_pos = {g: i for i, g in enumerate(genes)}
    gene_pos = axis_pos
    target_ens = targets  # H1 pseudobulk's target_gene IS already ensembl

    k562 = rpt.load_sources(["replogle_K562gwps"], target_ens, genes, axis_pos,
                            pseudo_count=PC)["replogle_K562gwps"]
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
    hct = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
    hek = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
    del arrs

    print(f"coverage: K562={len(k562)}/{len(targets)} HCT116={len(hct)}/{len(targets)} "
          f"HEK293T={len(hek)}/{len(targets)}", flush=True)

    sources = {"orion_HCT116": hct, "orion_HEK293T": hek, "replogle_K562gwps": k562}
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, 4)
    D, covered = rpt.combine_vote(targets, sv, len(genes),
                                  {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0})
    print(f"combine_vote covered: {int(np.sum(covered))}/{len(targets)}", flush=True)
    return D, genes, gene_pos


def fit_scalar(X_tr, Y_tr, lam):
    Sxy = (X_tr * Y_tr).sum(0)
    Sxx = (X_tr * X_tr).sum(0)
    g = (Sxy + lam) / (Sxx + lam)
    return g  # apply: X_new = X * g


def fit_scalar_intercept(X_tr, Y_tr):
    n = X_tr.shape[0]
    xm = X_tr.mean(0)
    ym = Y_tr.mean(0)
    xc = X_tr - xm
    yc = Y_tr - ym
    Sxx = (xc * xc).sum(0)
    Sxy = (xc * yc).sum(0)
    g = np.divide(Sxy, Sxx, out=np.ones_like(Sxx), where=Sxx > 1e-12)
    b = ym - g * xm
    return g, b  # apply: X_new = X * g + b


def fit_lowrank(X_tr, Y_tr, rank, lam):
    U, S, Vt = np.linalg.svd(X_tr, full_matrices=False)
    r = min(rank, Vt.shape[0])
    Vr = Vt[:r].T  # (G, r)
    Z_tr = X_tr @ Vr  # (n, r)
    # ridge in reduced space: B = (Z^T Z + lam I)^-1 Z^T Y
    ZtZ = Z_tr.T @ Z_tr
    B = np.linalg.solve(ZtZ + lam * np.eye(r), Z_tr.T @ Y_tr)  # (r, G)
    W = Vr @ B  # (G, G), rank <= r
    return W  # apply: X_new = X @ W


def median_cosine(A, B):
    num = (A * B).sum(1)
    den = np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-30
    return num / den


def sign_agreement(X_new, Y, targets_subset, de_df, gene_pos, genes):
    de_sig = de_df[de_df["is_significant"]]
    total, agree = 0, 0
    for i, t in enumerate(targets_subset):
        rows = de_sig[de_sig["target_gene"] == t]
        if len(rows) == 0:
            continue
        for _, r in rows.iterrows():
            gi = gene_pos.get(r["gene"])
            if gi is None:
                continue
            total += 1
            if np.sign(X_new[i, gi]) == np.sign(r["log2fc"]):
                agree += 1
    return agree / total if total else float("nan")


def discrimination_acc(X_new, Y):
    n = X_new.shape[0]
    Xn = X_new / (np.linalg.norm(X_new, axis=1, keepdims=True) + 1e-30)
    Yn = Y / (np.linalg.norm(Y, axis=1, keepdims=True) + 1e-30)
    sim = Yn @ Xn.T  # [n_real, n_pred]
    pred_idx = sim.argmax(axis=1)
    return float((pred_idx == np.arange(n)).mean())


def main() -> None:
    targets, Y = load_real_h1_delta()
    print(f"H1 real delta loaded: {len(targets)} targets, {Y.shape[1]} genes", flush=True)
    X, genes, gene_pos = build_raw_vote_delta(targets)
    assert X.shape == Y.shape, (X.shape, Y.shape)

    de_df = pd.read_parquet(REPO / "data" / "processed" / "de_tables" / "vcc2025_H1_none_n50_d20000_s0.parquet")

    rng = np.random.default_rng(SEED)
    order = rng.permutation(len(targets))
    fold_a, fold_b = order[:150], order[150:]

    results = []
    for fold_name, train_idx, test_idx in (("A->B", fold_a, fold_b), ("B->A", fold_b, fold_a)):
        X_tr, Y_tr = X[train_idx], Y[train_idx]
        X_te, Y_te = X[test_idx], Y[test_idx]
        test_targets = [targets[i] for i in test_idx]

        baseline_cos = median_cosine(X_te, Y_te)
        baseline_sign = sign_agreement(X_te, Y_te, test_targets, de_df, gene_pos, genes)
        baseline_disc = discrimination_acc(X_te, Y_te)
        print(f"\n=== fold {fold_name} (train n={len(train_idx)}, test n={len(test_idx)}) ===", flush=True)
        print(f"  BASELINE (no transform): cos_median={np.median(baseline_cos):.4f} "
              f"sign_agree={baseline_sign:.4f} disc_acc={baseline_disc:.4f}", flush=True)
        results.append(dict(fold=fold_name, method="baseline", cos_median=float(np.median(baseline_cos)),
                            sign_agree=baseline_sign, disc_acc=baseline_disc))

        g1 = fit_scalar(X_tr, Y_tr, RIDGE_LAMBDA_SCALAR)
        X_new = X_te * g1[None, :]
        cos1 = median_cosine(X_new, Y_te)
        sign1 = sign_agreement(X_new, Y_te, test_targets, de_df, gene_pos, genes)
        disc1 = discrimination_acc(X_new, Y_te)
        print(f"  [1] per-gene scalar (ridge->1, lam={RIDGE_LAMBDA_SCALAR}): "
              f"cos_median={np.median(cos1):.4f} sign_agree={sign1:.4f} disc_acc={disc1:.4f}", flush=True)
        results.append(dict(fold=fold_name, method="scalar", cos_median=float(np.median(cos1)),
                            sign_agree=sign1, disc_acc=disc1))

        g2, b2 = fit_scalar_intercept(X_tr, Y_tr)
        X_new2 = X_te * g2[None, :] + b2[None, :]
        cos2 = median_cosine(X_new2, Y_te)
        sign2 = sign_agreement(X_new2, Y_te, test_targets, de_df, gene_pos, genes)
        disc2 = discrimination_acc(X_new2, Y_te)
        print(f"  [2] per-gene scalar+intercept: cos_median={np.median(cos2):.4f} "
              f"sign_agree={sign2:.4f} disc_acc={disc2:.4f}", flush=True)
        results.append(dict(fold=fold_name, method="scalar_intercept", cos_median=float(np.median(cos2)),
                            sign_agree=sign2, disc_acc=disc2))

        for r in RANKS:
            W = fit_lowrank(X_tr, Y_tr, r, RIDGE_LAMBDA_LOWRANK)
            X_new3 = X_te @ W
            cos3 = median_cosine(X_new3, Y_te)
            sign3 = sign_agreement(X_new3, Y_te, test_targets, de_df, gene_pos, genes)
            disc3 = discrimination_acc(X_new3, Y_te)
            print(f"  [3, rank={r}] low-rank ridge: cos_median={np.median(cos3):.4f} "
                  f"sign_agree={sign3:.4f} disc_acc={disc3:.4f}", flush=True)
            results.append(dict(fold=fold_name, method=f"lowrank_r{r}", cos_median=float(np.median(cos3)),
                                sign_agree=sign3, disc_acc=disc3))

    df_out = pd.DataFrame(results)
    out = REPO / "reports" / "h1_assay_transform_check.csv"
    df_out.to_csv(out, index=False)
    print(f"\nwritten {out}", flush=True)
    print(df_out.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
