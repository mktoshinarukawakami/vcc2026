"""Slot-B candidates (2026-08-28), per explicit user instruction after c2/c3/c4
were rejected -- key lesson from c3's failure: |r| predicts SIGN accuracy but
NOT "moves enough to be significant" (RPE-1's n_pred collapsed to 252 vs
n_real=725 when |r|>0.07 alone was used as the significance target). |r|
should be used ONLY for sign correction, never for choosing what to make
significant.

c5: on top of c1 exactly (whitening, kappa=0.01 uniform, alpha-compression
via |z|>=2 unchanged) -- for tier1 genes (|r|>=0.07 AND sign(RAW orion
delta) == coexpr sign), FORCE the post-whitening matrix's sign to match
that agreed/validated sign (magnitude from whitening is kept, only sign is
corrected). Rationale: Gram whitening is a cross-perturbation linear
transform and CAN flip a gene's sign relative to the original per-
perturbation raw delta for genes with strong shared/common-mode structure;
tier1 is an independently-validated-reliable population (per
reports/coexpr_r_threshold_table.md, ~80%+ combo accuracy), so its sign
should not be overridden by whitening. kappa/scale is untouched --
correction is sign-only, should not move NMAE much.

c1_kXXX: whitening-only (c1's exact design) at alternate uniform kappa
values (0.005, 0.02) -- fallback pool per user instruction, in case c5
doesn't beat c1.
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

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "c5"  # c5|c1_k005|c1_k02
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

R_THRESH = 0.07
Z_ALPHA_THRESH = 2.0
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)
KAPPA = {"c5": 0.01, "c1_k005": 0.005, "c1_k02": 0.02}[COND]
SIGNFIX = COND == "c5"

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"c5pool_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_c5pool_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def build_prediction(real: ad.AnnData, targets: list[str], genes: list[str], gene_pos: dict,
                      delta: dict, z: dict, self_log2fc: dict, r_rows: dict, seed: int) -> ad.AnnData:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    D = np.zeros((len(targets), len(genes)))
    for i, t in enumerate(targets):
        dd = np.clip(delta[t] * KAPPA, *CLIP)
        gi = gene_pos.get(t)
        if gi is not None:
            dd = dd.copy()
            dd[gi] = 0.0
        D[i] = dd
    D_white = gram_whiten(D)

    if SIGNFIX:
        n_flipped = 0
        for i, t in enumerate(targets):
            rarr = r_rows.get(t)
            if rarr is None:
                continue
            orion_raw_sign = np.sign(delta[t])
            coexpr_sign = -np.sign(rarr)
            tier1_mask = (np.abs(rarr) >= R_THRESH) & (orion_raw_sign != 0) & (orion_raw_sign == coexpr_sign)
            gi = gene_pos.get(t)
            if gi is not None:
                tier1_mask = tier1_mask.copy()
                tier1_mask[gi] = False
            wsign = np.sign(D_white[i])
            need_flip = tier1_mask & (wsign != 0) & (wsign != orion_raw_sign)
            D_white[i, need_flip] = orion_raw_sign[need_flip] * np.abs(D_white[i, need_flip])
            n_flipped += int(need_flip.sum())
        print(f"  [{LINE}] sign-corrected {n_flipped} (target,gene) entries where whitening flipped a tier1 sign")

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

        downstream = D_white[i]
        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        alpha_mask = (np.abs(z[pert]) >= Z_ALPHA_THRESH) & non_self_mask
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
    r_rows = compute_target_rows_corr(real, targets, genes) if SIGNFIX else {}
    print(f"[{LINE}] COND={COND} KAPPA={KAPPA} SIGNFIX={SIGNFIX} seeds={SEEDS}")

    rows = []
    for seed in SEEDS:
        pred = build_prediction(real, targets, genes, gene_pos, delta, z, self_log2fc, r_rows, seed)
        pred_path = OUT_DIR / f"pred_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_DIR)
        pred_path.unlink()
        row = {"seed": seed}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_c5pool_{LINE}_{COND}.csv", index=False)
    lines = [f"# Slot-B candidate: {LINE} / {COND} (kappa={KAPPA}, signfix={SIGNFIX})\n",
             df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
