"""Stage 2 (2026-08-28), on top of the stage-1 no-Poisson renderer
(scripts/renderer_no_poisson.py, confirmed: zero-delta MSE raw 1.61->1.08
Jurkat, 1.37->1.03 RPE-1). Per explicit user instruction: replace the
continuous magnitude shrink `z^2/(z^2+lambda)` (which crushes low-|z| genes'
sign toward zero-then-noise, per reports/sign_multisource_agreement.md's
bonus finding) with a significance BRANCH on |z|, not a magnitude shrink:

  |z| >= hi     : apply full kappa*delta AND compress within-group variance
                  (blend each cell's value toward the deterministic group
                  mean by ALPHA_HIGH) so the Wilcoxon re-call reliably lands
                  significant -- this is orion's 70-77% sign-accuracy band.
  lo <= |z| < hi: apply full kappa*delta, natural (uncompressed) bootstrap
                  variance -- direction preserved, not pushed to significant.
  |z| < lo      : apply full kappa*delta, UNSHRUNK (previously crushed near
                  zero by the continuous shrink) -- contributes directly to
                  pds_cosine (rank-based, doesn't need per-gene significance).

No bin any longer attenuates magnitude by z; z only controls variance/
significance. Threshold pairs (lo, hi) swept per instruction: (1,2), (1,3),
(2,3). ALPHA_HIGH fixed at 0.7 for this pass (not swept, to keep this stage
scoped -- revisit if the harness numbers make it worth tuning).

Reports full real-bundle scoring (avg_score / all 6 vcc2026 metrics, not just
MSE raw) since stage 2's success criterion is overall harness score, not a
single metric.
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

OUT_DIR_JURKAT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "z_branching"
OUT_DIR_RPE1 = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "z_branching"
REPORT_PATH = REPO_ROOT / "reports" / "renderer_z_branching.md"

LINES = {
    "Jurkat": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle",
        "out": OUT_DIR_JURKAT,
    },
    "RPE1": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "bundle",
        "out": OUT_DIR_RPE1,
    },
}
THRESHOLD_PAIRS = [(1.0, 2.0), (1.0, 3.0), (2.0, 3.0)]
ALPHA_HIGH = 0.7
KAPPA = 0.01
CLIP = (-3.0, 3.0)


def build_prediction_z_branch(real: ad.AnnData, kappa: float, clip: tuple[float, float],
                               lo: float, hi: float, alpha_high: float, seed: int) -> ad.AnnData:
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

        d, zg = delta[pert], z[pert]
        # NO magnitude shrink -- z only decides the variance/significance branch below.
        downstream_log2fc = np.clip(d * kappa, *clip)

        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]

        # per-gene variance-compression alpha from |z|: high-z genes get blended
        # toward the deterministic group mean (compressed variance -> reliably
        # significant); medium/low-z genes keep full natural bootstrap variance.
        abs_z = np.abs(zg)
        alpha = np.where(abs_z >= hi, alpha_high, 0.0)
        alpha[~non_self_mask] = 0.0  # never touch the self-target column here

        group_mean = natural.mean(axis=0, keepdims=True)  # deterministic, zero-variance target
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


SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def run_condition(label: str, real: ad.AnnData, cfg: dict, lo: float, hi: float) -> dict:
    pred = build_prediction_z_branch(real, kappa=KAPPA, clip=CLIP, lo=lo, hi=hi,
                                      alpha_high=ALPHA_HIGH, seed=hash((label, lo, hi)) % (2**31 - 1))
    pred_path = cfg["out"] / f"pred_{label}.h5ad"
    pred.write_h5ad(pred_path)
    scored = score_against_bundle(label, pred_path, cfg["real"], cfg["bundle"], cfg["out"])
    pred_path.unlink()
    row = {}
    for m in SCORE_METRICS:
        sub = scored[scored["metric"] == m]
        if len(sub):
            row[f"{m}_fb"] = float(sub["from_baseline"].iloc[0])
            row[f"{m}_fr"] = float(sub["from_replicate"].iloc[0])
    return row


def main() -> None:
    lines = ["# Stage 2: z-confidence branching (variance, not magnitude) on top of no-Poisson\n"]
    lines.append(f"kappa={KAPPA}, ALPHA_HIGH={ALPHA_HIGH} (fixed, not swept). Threshold pairs (lo,hi) "
                 f"swept: {THRESHOLD_PAIRS}. All conditions use the stage-1 no-Poisson renderer "
                 "(bootstrap -> apply delta -> restore library size -> stochastic round), magnitude "
                 "shrink REMOVED entirely, z controls only per-gene variance compression.\n")

    results = {}
    for line_label, cfg in LINES.items():
        print(f"=== {line_label} ===")
        cfg["out"].mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(cfg["real"])
        for lo, hi in THRESHOLD_PAIRS:
            cond_label = f"lo{lo}_hi{hi}"
            print(f"  {cond_label}...")
            row = run_condition(cond_label, real, cfg, lo, hi)
            results[(line_label, cond_label)] = row
            print(f"    avg_score(fr)={row.get('avg_score_fr')}  nmae(fr)={row.get('de_wilcoxon_lfc_nmae_fr')}  "
                  f"pds(fr)={row.get('pds_cosine_fr')}  reach(fr)={row.get('de_wilcoxon_direction_reach_raw_fr')}")

    for line_label in LINES:
        lines.append(f"## {line_label}\n")
        lines.append("| (lo,hi) | avg_score(fr) | nmae(fr) | mse(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for lo, hi in THRESHOLD_PAIRS:
            cond_label = f"lo{lo}_hi{hi}"
            row = results[(line_label, cond_label)]
            lines.append(f"| ({lo},{hi}) | {row.get('avg_score_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_lfc_nmae_fr', float('nan')):.4f} | "
                         f"{row.get('expr_mse_unbiased_capped_norm_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_direction_fidelity_yield_raw_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_direction_reach_raw_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_sig_jaccard_fr', float('nan')):.4f} | "
                         f"{row.get('pds_cosine_fr', float('nan')):.4f} |")
        lines.append("")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
