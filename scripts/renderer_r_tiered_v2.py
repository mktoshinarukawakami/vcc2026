"""|r|-tiered renderer v2 (2026-08-28), correcting two design mistakes in
scripts/renderer_r_tiered.py per explicit user instruction:

  mistake 1: significance/variance-compression was narrowed to tier1
    (67-109 genes/pert, ~1% of the transcriptome) instead of the old
    z-branch's |z|>=2 population (~1300+ genes/pert) -- this alone crashed
    fid (0.441/0.200 -> 0.32/0.04). Sign-quality and how-many-genes-get-
    called-significant are separate concerns and were wrongly conflated.
  mistake 2: tier1's kappa was swept (0.10-0.30) without checking it only
    covers ~1% of genes -- no wonder the sweep showed near-zero response.

v2 separates the THREE axes independently, per instruction:
  (1) significance/variance-compression target: back to |z|>=2 (unchanged
      from the original stage-2 z-branch design) -- restores fid.
  (2) sign: tier1 (|r|>=0.10 AND orion-coexpr agree) -> the AGREED sign
      (= orion's own sign by construction); everything else -> orion's own
      sign (unchanged, same as baseline throughout).
  (3) kappa (magnitude): tier1 -> TOP_KAPPA (swept 0.20/0.30); everything
      else -> 0.01 (same as baseline).

Net effect vs the original stage-2 baseline: IDENTICAL except that the
~1% of genes in tier1 get a much larger kappa (0.20/0.30 instead of 0.01).
No "tier2" this time (the OR-without-agreement condition from v1 is
dropped -- user's corrected 3-axis design only has two kappa values).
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
TOP_KAPPA = float(sys.argv[2]) if len(sys.argv) > 2 else 0.20
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

BASE_KAPPA = 0.01
R_THRESH = 0.10
Z_ALPHA_THRESH = 2.0  # significance/variance-compression axis -- back to old z-branch design
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"rtieredv2_{TOP_KAPPA}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_rtieredv2_{LINE}_{TOP_KAPPA}.md"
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

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        d = delta[pert]
        zg = z[pert]
        orion_sign = np.sign(d)
        rarr = r_rows.get(pert)
        if rarr is not None:
            abs_r = np.abs(rarr)
            coexpr_sign = -np.sign(rarr)
        else:
            abs_r = np.zeros(len(genes))
            coexpr_sign = np.zeros(len(genes))

        # (3) kappa axis: tier1 (|r|>=thresh & agree) -> TOP_KAPPA, else BASE_KAPPA.
        # (2) sign axis is IMPLICIT here: tier1's sign is already orion_sign (agreement
        # required, so orion_sign==coexpr_sign there by construction) -- multiplying
        # `d` (orion's own delta) by kappa uses orion's sign automatically, no separate
        # sign-substitution needed.
        tier1_mask = (abs_r >= R_THRESH) & (orion_sign != 0) & (orion_sign == coexpr_sign)
        kappa_vec = np.where(tier1_mask, TOP_KAPPA, BASE_KAPPA)
        downstream = np.clip(d * kappa_vec, *CLIP)

        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        # (1) significance/variance-compression axis: back to |z|>=2, INDEPENDENT of tier1/kappa.
        alpha_mask = (np.abs(zg) >= Z_ALPHA_THRESH) & non_self_mask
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
    print(f"[{LINE}] computing control co-expression r rows for {len(targets)} targets...")
    r_rows = compute_target_rows_corr(real, targets, genes)
    print(f"[{LINE}] TOP_KAPPA={TOP_KAPPA} seeds={SEEDS}")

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
    df.to_csv(REPO_ROOT / "reports" / f"renderer_rtieredv2_{LINE}_{TOP_KAPPA}.csv", index=False)
    lines = [f"# |r|-tiered v2: {LINE}, TOP_KAPPA={TOP_KAPPA} (z-branch alpha restored, sign unchanged)\n",
             df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
