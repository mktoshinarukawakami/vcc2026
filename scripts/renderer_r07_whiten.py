"""|r|>0.07 verification + Gram whitening combo (2026-08-28), per explicit
user instruction, final round before candidate submission files.

Four axes, composed as COND flags:
  WHITEN: Gram-whiten the (n_targets x n_genes) kappa-scaled delta matrix
    (scripts/renderer_gram_whiten.py's method) -- ON for all 4 conditions
    here (whitening is the confirmed baseline going forward).
  TIER1_KAPPA_ON: tier1 = |r|>=0.07 AND orion-coexpr agree -> kappa=0.30
    (vs base kappa=0.01 elsewhere). OFF means uniform kappa=0.01 everywhere
    (whitening still applied to that uniform matrix).
  ALPHA_TARGET: "z" (|z|>=2, the original stage-2 design) or "r" (|r|>=0.07
    alone, no agreement required -- variance-compression/significance
    population). Pre-checked (not rerun here): |r|>=0.07 alone gives
    Jurkat mean=1229/median=1220 genes/pert (comfortably >= n_real
    mean=701/median=201) and RPE-1 mean=541/median=335 (median well above
    n_real's median=114, mean somewhat below n_real's mean=741 which is
    skewed by a few very-high-response perturbations) -- judged adequate
    without the |z|>=2 union fallback; actual n_pred (Wilcoxon-recomputed)
    reported per condition to confirm empirically.

Composition order: build (targets x genes) kappa-scaled delta matrix using
the per-gene kappa_vec (tier1 vs base, if TIER1_KAPPA_ON) -> Gram-whiten
that matrix (row-norm-preserving) -> render per-perturbation with the
ALPHA_TARGET-selected variance-compression population -> self-KD -> library
restore -> stochastic round (group_alloc dropped, per prior instruction).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from coexpression_sign_predict import compute_target_rows_corr  # noqa: E402
from renderer_gram_whiten import gram_whiten  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "c1"  # c1|c2|c3|c4
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

BASE_KAPPA = 0.01
TIER1_KAPPA = 0.30
R_THRESH = 0.07
Z_ALPHA_THRESH = 2.0
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)

TIER1_KAPPA_ON = COND in ("c2", "c4")
ALPHA_TARGET = "r" if COND in ("c3", "c4") else "z"

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"r07w_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_r07w_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def build_prediction(real: ad.AnnData, targets: list[str], genes: list[str], gene_pos: dict,
                      delta: dict, z: dict, self_log2fc: dict, r_rows: dict, seed: int):
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    # --- build (n_targets x n_genes) kappa-scaled delta matrix, self-zeroed ---
    D = np.zeros((len(targets), len(genes)))
    tier1_masks = {}
    for i, t in enumerate(targets):
        d = delta[t]
        if TIER1_KAPPA_ON:
            rarr = r_rows.get(t)
            if rarr is not None:
                abs_r = np.abs(rarr)
                coexpr_sign = -np.sign(rarr)
                orion_sign = np.sign(d)
                tier1_mask = (abs_r >= R_THRESH) & (orion_sign != 0) & (orion_sign == coexpr_sign)
            else:
                tier1_mask = np.zeros(len(genes), dtype=bool)
            kappa_vec = np.where(tier1_mask, TIER1_KAPPA, BASE_KAPPA)
            tier1_masks[t] = tier1_mask
        else:
            kappa_vec = np.full(len(genes), BASE_KAPPA)
            tier1_masks[t] = np.zeros(len(genes), dtype=bool)
        dd = np.clip(d * kappa_vec, *CLIP)
        gi = gene_pos.get(t)
        if gi is not None:
            dd = dd.copy()
            dd[gi] = 0.0
        D[i] = dd

    D = gram_whiten(D)  # WHITEN always on for this script

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream = D[i]
        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        if ALPHA_TARGET == "z":
            alpha_pop = np.abs(z[pert]) >= Z_ALPHA_THRESH
        else:
            rarr = r_rows.get(pert)
            alpha_pop = (np.abs(rarr) >= R_THRESH) if rarr is not None else np.zeros(len(genes), dtype=bool)
        alpha_mask = alpha_pop & non_self_mask
        alpha = np.where(alpha_mask, ALPHA_HIGH, 0.0)
        group_mean = natural.mean(axis=0, keepdims=True)
        modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = stochastic_round(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)
    print(f"[{LINE}/{COND}] computing control co-expression r rows for {len(targets)} targets...")
    r_rows = compute_target_rows_corr(real, targets, genes)
    print(f"[{LINE}/{COND}] TIER1_KAPPA_ON={TIER1_KAPPA_ON} ALPHA_TARGET={ALPHA_TARGET} seeds={SEEDS}")

    real_de = pd.read_parquet(DE_PATH)
    n_real = real_de[real_de["p_adj"] < 0.05].groupby("target").size()

    rows = []
    npred_reported = False
    for seed in SEEDS:
        pred = build_prediction(real, targets, genes, gene_pos, delta, z, self_log2fc, r_rows, seed)
        pred_path = OUT_DIR / f"pred_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_DIR)
        row = {"seed": seed}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f}")

        if not npred_reported:
            de_pred = compute_de_vcc2026(pred, groupby="target_gene").to_pandas()
            n_pred = de_pred[de_pred["p_adj"] < 0.05].groupby("target")["feature"].count()
            cmp = pd.DataFrame({"n_pred": n_pred, "n_real": n_real}).fillna(0)
            row["_n_pred_mean"] = float(cmp["n_pred"].mean())
            row["_n_pred_median"] = float(cmp["n_pred"].median())
            row["_n_real_mean"] = float(cmp["n_real"].mean())
            row["_n_real_median"] = float(cmp["n_real"].median())
            npred_reported = True
            print(f"    n_pred: mean={row['_n_pred_mean']:.1f} median={row['_n_pred_median']:.1f} "
                  f"vs n_real: mean={row['_n_real_mean']:.1f} median={row['_n_real_median']:.1f}")
        pred_path.unlink()

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_r07w_{LINE}_{COND}.csv", index=False)
    lines = [f"# |r|>0.07 + whiten combo: {LINE} / {COND} "
             f"(TIER1_KAPPA_ON={TIER1_KAPPA_ON}, ALPHA_TARGET={ALPHA_TARGET})\n",
             df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    if "_n_pred_mean" in df.columns:
        r0 = df.iloc[0]
        lines.append(f"\nn_pred (first seed): mean={r0['_n_pred_mean']:.1f}, median={r0['_n_pred_median']:.1f}")
        lines.append(f"n_real: mean={r0['_n_real_mean']:.1f}, median={r0['_n_real_median']:.1f}")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
