"""|r|-tiered renderer (2026-08-28), per explicit user instruction:
replaces orion |z|-based tiering (abandoned -- capped at ~66-78% sign
accuracy, and |z| is not production-computable for A-F anyway since it
needs perturbation data we never receive) with control-only co-expression
|r|-based tiering (production-legal: computed from the recipient's own
control cells only).

  Tier 1: |r|>0.10 AND orion-coexpr sign AGREE -> kappa=TOP_KAPPA (swept:
          0.10/0.20/0.30), alpha=0.7 variance compression (significance-
          reliable tier, same mechanism as the old design's top tier).
          Sign = the agreed sign = orion's own sign by construction;
          magnitude = |orion delta| (unchanged) -- agreement is a GATING
          condition, not a different value.
  Tier 2: |r|>0.10 OR orion |z|>3 (either alone, agreement NOT required)
          -> kappa=0.05, natural (uncompressed) variance.
  Tier 3: everything else -> kappa=0.01 (base rate, SAME as baseline for
          this tier -- NOT copied; the |z|<1-copy design was rejected after
          it was shown to remove 44% of all real-significant genes' signal).

Priority: tier1 > tier2 > tier3 (checked in that order; a gene can satisfy
tier1's OR tier2's condition simultaneously -- tier1 wins).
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
TOP_KAPPA = float(sys.argv[2]) if len(sys.argv) > 2 else 0.10
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

MID_KAPPA = 0.05
BASE_KAPPA = 0.01
R_THRESH = 0.10
Z_THRESH = 3.0
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"rtiered_{TOP_KAPPA}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_rtiered_{LINE}_{TOP_KAPPA}.md"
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
        abs_z = np.abs(zg)
        orion_sign = np.sign(d)
        rarr = r_rows.get(pert)
        if rarr is not None:
            abs_r = np.abs(rarr)
            coexpr_sign = -np.sign(rarr)
        else:
            abs_r = np.zeros(len(genes))
            coexpr_sign = np.zeros(len(genes))

        tier1_mask = (abs_r >= R_THRESH) & (orion_sign != 0) & (orion_sign == coexpr_sign)
        tier2_mask = (~tier1_mask) & ((abs_r >= R_THRESH) | (abs_z >= Z_THRESH))
        tier3_mask = ~(tier1_mask | tier2_mask)

        kappa_vec = np.full(len(genes), BASE_KAPPA)
        kappa_vec[tier2_mask] = MID_KAPPA
        kappa_vec[tier1_mask] = TOP_KAPPA
        downstream = np.clip(d * kappa_vec, *CLIP)

        natural = base.astype(np.float64).copy()
        apply_mask = non_self_mask  # all tiers apply SOME kappa (tier3 = base rate, not copy)
        natural[:, apply_mask] *= 2.0 ** downstream[apply_mask][None, :]

        alpha = np.where(tier1_mask & non_self_mask, ALPHA_HIGH, 0.0)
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
    df.to_csv(REPO_ROOT / "reports" / f"renderer_rtiered_{LINE}_{TOP_KAPPA}.csv", index=False)
    lines = [f"# |r|-tiered kappa: {LINE}, TOP_KAPPA={TOP_KAPPA}\n", df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
