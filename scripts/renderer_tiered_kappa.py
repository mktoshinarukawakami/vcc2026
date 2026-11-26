"""Tiered-kappa renderer (2026-08-28), per explicit user instruction following
measurement B's conclusion: quantization is NOT the dominant SNR problem
(group_alloc only gave ~8%) -- the dominant noise is intrinsic 400-cell
bootstrap sampling variance, which cannot be reduced (denominator is fixed),
so the fix is to raise the numerator (signal) where the transfer signal is
actually reliable (per measurement A: z-confidence gating generalizes to the
official 300-panel almost exactly as it did on the essential-gene panel).

Tiered kappa (replaces the single global kappa + continuous/soft z-branch):
  |z| > 3   -> kappa=0.30 (default; 0.50 for the "tiered_high" condition),
               PLUS the same alpha=0.7 variance-compression toward the group
               mean used in the previous z-branch design (this tier is meant
               to be reliably significant, consistent with the earlier
               lo=1/hi=2 design's intent -- NOT explicitly re-specified this
               round, kept for continuity, flagged here for correction if
               wrong)
  2<=|z|<3  -> kappa=0.15, natural (uncompressed) bootstrap variance
  1<=|z|<2  -> kappa=0.05, natural bootstrap variance
  |z| < 1   -> NO delta applied at all -- literal copy of the bootstrapped
               control cell's own value (not delta=0-then-rounded; the
               source count is already an integer, so multiplying by 1.0
               and passing through either rounding scheme is a no-op --
               implemented by simply excluding these genes from the
               fold-change step entirely, matching "copy, don't multiply by
               a computed-but-zero factor").

round_fn is selectable (stochastic_round baseline vs group_alloc_round,
per user: "group_alloc は併用してください... 改善8%でも無害です").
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
from group_alloc_round import group_alloc_round  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "tiered"  # tiered|tiered_galloc|tiered_high
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11]

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"tiered_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_tiered_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

CLIP = (-3.0, 3.0)
ALPHA_HIGH = 0.7
TOP_KAPPA = 0.50 if COND == "tiered_high" else 0.30
TIERS = [  # (lo, hi, kappa or None=copy)
    (3.0, np.inf, TOP_KAPPA),
    (2.0, 3.0, 0.15),
    (1.0, 2.0, 0.05),
    (0.0, 1.0, None),
]
GROUP_ALLOC = COND in ("tiered_galloc", "tiered_high")
ROUND_FN = group_alloc_round if GROUP_ALLOC else stochastic_round

SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def tiered_downstream_and_mask(d: np.ndarray, zg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Returns (downstream_log2fc, top_tier_mask) for one target's full gene
    axis. downstream_log2fc is 0 for the |z|<1 (copy) tier -- caller must
    exclude those positions from the fold-change multiplication entirely
    (not just leave the exponent at 0, per the "copy don't compute" spec)."""
    abs_z = np.abs(zg)
    downstream = np.zeros_like(d)
    apply_mask = np.zeros_like(d, dtype=bool)  # genes that get ANY fold-change applied
    top_mask = np.zeros_like(d, dtype=bool)
    for lo, hi, kappa in TIERS:
        sel = (abs_z >= lo) & (abs_z < hi)
        if kappa is None:
            continue  # copy tier: leave apply_mask False, downstream 0
        downstream[sel] = np.clip(d[sel] * kappa, *CLIP)
        apply_mask[sel] = True
        if kappa == TOP_KAPPA:
            top_mask[sel] = True
    return downstream, apply_mask, top_mask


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

        downstream, apply_mask, top_mask = tiered_downstream_and_mask(delta[pert], z[pert])
        apply_mask &= non_self_mask
        top_mask &= non_self_mask

        natural = base.astype(np.float64).copy()
        natural[:, apply_mask] *= 2.0 ** downstream[apply_mask][None, :]
        # |z|<1 (copy tier) and any other non-applied non-self gene: left exactly as `base`.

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

        final = ROUND_FN(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    print(f"[{LINE}/{COND}] TOP_KAPPA={TOP_KAPPA} group_alloc={GROUP_ALLOC} seeds={SEEDS}")

    rows = []
    for seed in SEEDS:
        print(f"  seed={seed}...")
        pred = build_prediction(real, seed=seed)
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
        print(f"    avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f} "
              f"reach={row.get('de_wilcoxon_direction_reach_raw'):.4f} jac={row.get('de_wilcoxon_sig_jaccard'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_tiered_{LINE}_{COND}.csv", index=False)
    lines = [f"# Tiered kappa: {LINE} / {COND} (TOP_KAPPA={TOP_KAPPA}, group_alloc={GROUP_ALLOC})\n"]
    lines.append(df.to_string(index=False))
    lines.append("")
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
