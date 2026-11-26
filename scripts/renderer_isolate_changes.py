"""Isolate the two changes bundled into the (rejected) tiered-kappa design
(2026-08-28), per explicit user instruction: kappa=0.30 at |z|>3 was
rejected, but that run ALSO changed |z|<1 from "apply kappa=0.01 unshrunk"
(the stage-2 z-branch design) to "literal copy, no delta at all" -- two
changes at once, cause of the fid drop unconfirmed. This isolates them:

  cond A (copy_low_z=True,  high_z_kappa=None): ONLY the |z|<1 copy change,
    everything else (1-2, 2-3, >3 tiers) stays at the stage-2 baseline's
    flat kappa=0.01.
  cond B (copy_low_z=False, high_z_kappa=X):    ONLY the high-z kappa boost
    (|z|>3 -> kappa=X instead of 0.01), |z|<1 (and 1-2, 2-3) stay at the
    normal unshrunk kappa=0.01 treatment (NOT proportionally scaled this
    time -- isolating this change alone, per instruction).

alpha=0.7 variance-compression for |z|>=2 is kept UNCHANGED throughout
(matches the stage-2 baseline exactly; not part of either isolated change).
copy_low_z=False, high_z_kappa=None reproduces the stage-2 baseline exactly
(not rerun here -- reuse the existing 5-seed reports/seed_variance_*.md).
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "copy_only"  # copy_only|kappa05|kappa10
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

BASE_KAPPA = 0.01
CLIP = (-3.0, 3.0)
ALPHA_HIGH = 0.7
COPY_LOW_Z = COND == "copy_only"
HIGH_Z_KAPPA = {"copy_only": None, "kappa05": 0.05, "kappa10": 0.10}[COND]

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"isolate_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_isolate_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"

SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def per_gene_kappa_mask(zg: np.ndarray):
    abs_z = np.abs(zg)
    kappa_vec = np.full_like(zg, BASE_KAPPA)
    if HIGH_Z_KAPPA is not None:
        kappa_vec[abs_z >= 3.0] = HIGH_Z_KAPPA
    apply_mask = np.ones_like(zg, dtype=bool)
    if COPY_LOW_Z:
        apply_mask[abs_z < 1.0] = False  # copy tier: no fold-change applied
    top_mask = abs_z >= 2.0  # alpha-compression tier, unchanged from stage-2 baseline
    return kappa_vec, apply_mask, top_mask


def build_prediction(real: ad.AnnData, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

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

        kappa_vec, apply_mask, top_mask = per_gene_kappa_mask(z[pert])
        apply_mask &= non_self_mask
        top_mask &= non_self_mask
        downstream = np.clip(delta[pert] * kappa_vec, *CLIP)

        natural = base.astype(np.float64).copy()
        natural[:, apply_mask] *= 2.0 ** downstream[apply_mask][None, :]

        alpha = np.where(top_mask, ALPHA_HIGH, 0.0)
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


def compute_npred_vs_nreal(pred: ad.AnnData, real_de: pd.DataFrame) -> pd.DataFrame:
    """Recomputes Wilcoxon DE on the rendered prediction (same recipe as
    CLAUDE.md) and compares n_pred (p_adj<0.05 count) to n_real per target."""
    from vcc2026.de.recompute import compute_de_vcc2026
    de = compute_de_vcc2026(pred, groupby="target_gene").to_pandas()
    n_pred = de[de["p_adj"] < 0.05].groupby("target")["feature"].count()
    n_real = real_de[real_de["p_adj"] < 0.05].groupby("target")["feature"].count()
    df = pd.DataFrame({"n_pred": n_pred, "n_real": n_real}).fillna(0)
    return df


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    print(f"[{LINE}/{COND}] copy_low_z={COPY_LOW_Z} high_z_kappa={HIGH_Z_KAPPA} seeds={SEEDS}")

    rows = []
    npred_df = None
    for seed in SEEDS:
        pred = build_prediction(real, seed=seed)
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
              f"fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f}")

        if COND == "copy_only" and npred_df is None:
            print("  computing n_pred vs n_real (copy_only condition, first seed only)...")
            real_de = pd.read_parquet(DE_PATH)
            npred_df = compute_npred_vs_nreal(pred, real_de)
        pred_path.unlink()

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_isolate_{LINE}_{COND}.csv", index=False)
    lines = [f"# Isolated change: {LINE} / {COND} (copy_low_z={COPY_LOW_Z}, high_z_kappa={HIGH_Z_KAPPA})\n"]
    lines.append(df.to_string(index=False))
    lines.append("")
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")

    if npred_df is not None:
        lines.append("\n## n_pred vs n_real (copy_only condition)\n")
        lines.append(f"mean n_pred={npred_df['n_pred'].mean():.1f}, "
                     f"mean n_real={npred_df['n_real'].mean():.1f}, "
                     f"n_pred<n_real for {int((npred_df['n_pred']<npred_df['n_real']).sum())}/{len(npred_df)} targets")
        npred_df.to_csv(REPO_ROOT / "reports" / f"npred_vs_nreal_{LINE}_{COND}.csv")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
