"""Stage 2 follow-up (2026-08-28), per explicit user instructions after
reports/renderer_z_branching.md:

1. kappa=0.05 at the selected (lo=1,hi=2) threshold, on BOTH lines -- tests
   whether the much-lower noise floor (stage 1) tolerates a stronger signal
   now, before it's used as submission slot B. NOT previously harness-tested
   at this kappa.
2. Hard-cut variant: |z|<lo -> delta=0 (instead of full unshrunk magnitude).
   User's correction accepted: pds_cosine is scale-invariant to a UNIFORM
   scalar, so a "soft floor" (uniformly shrinking the low-z band) cannot move
   it; only a RELATIVE change (cutting some genes to exactly zero while
   leaving others alone) changes the vector's direction and can move cosine
   similarity. Tests the coverage/precision trade-off directly via harness
   rather than assuming it.

Same renderer as scripts/renderer_z_branching.py (bootstrap w/ replacement,
apply kappa*delta unshrunk except for the z-branch variance-alpha, library-
size restore, stochastic round) with one addition: `hard_cut_lo` flag zeroes
the low-z band's delta entirely instead of leaving it unshrunk.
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

OUT_DIR_JURKAT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "z_branching_v2"
OUT_DIR_RPE1 = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "z_branching_v2"
REPORT_PATH = REPO_ROOT / "reports" / "renderer_z_branching_v2.md"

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
LO, HI = 1.0, 2.0
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)
CONDITIONS = [
    ("k001_soft", 0.01, False),
    ("k005_soft", 0.05, False),
    ("k001_hardcut", 0.01, True),
    ("k005_hardcut", 0.05, True),
]


def build_prediction(real: ad.AnnData, kappa: float, hard_cut_lo: bool, seed: int) -> ad.AnnData:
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
        abs_z = np.abs(zg)
        downstream_log2fc = np.clip(d * kappa, *CLIP)
        if hard_cut_lo:
            downstream_log2fc = np.where(abs_z < LO, 0.0, downstream_log2fc)

        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]

        alpha = np.where(abs_z >= HI, ALPHA_HIGH, 0.0)
        alpha[~non_self_mask] = 0.0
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


SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def main() -> None:
    lines = ["# Stage 2 follow-up: kappa=0.05 + hard-cut low-z variant\n"]
    lines.append(f"Threshold (lo={LO},hi={HI}), ALPHA_HIGH={ALPHA_HIGH}. 'soft' = low-z band kept "
                 "unshrunk (as in renderer_z_branching.md); 'hardcut' = low-z band (|z|<lo) forced "
                 "to delta=0 entirely.\n")

    results = {}
    for line_label, cfg in LINES.items():
        print(f"=== {line_label} ===")
        cfg["out"].mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(cfg["real"])
        for cond_label, kappa, hard_cut in CONDITIONS:
            print(f"  {cond_label}...")
            pred = build_prediction(real, kappa=kappa, hard_cut_lo=hard_cut,
                                     seed=hash((line_label, cond_label)) % (2**31 - 1))
            pred_path = cfg["out"] / f"pred_{cond_label}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(cond_label, pred_path, cfg["real"], cfg["bundle"], cfg["out"])
            pred_path.unlink()
            row = {}
            for m in SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[f"{m}_fr"] = float(sub["from_replicate"].iloc[0])
            results[(line_label, cond_label)] = row
            print(f"    avg_score(fr)={row.get('avg_score_fr'):.4f}  pds(fr)={row.get('pds_cosine_fr'):.4f}  "
                  f"nmae(fr)={row.get('de_wilcoxon_lfc_nmae_fr'):.4f}")

    for line_label in LINES:
        lines.append(f"## {line_label}\n")
        lines.append("| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |")
        lines.append("|---|---|---|---|---|---|---|")
        for cond_label, kappa, hard_cut in CONDITIONS:
            row = results[(line_label, cond_label)]
            lines.append(f"| {cond_label} (kappa={kappa}) | {row.get('avg_score_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_lfc_nmae_fr', float('nan')):.4f} | "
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
