"""Jurkat lower-kappa sweep (2026-08-28), per user instruction: avg_score is
monotonically decreasing from kappa=0.01 through 0.15 in the top-tier sweep,
suggesting Jurkat's optimum may be BELOW 0.01. Tests kappa in {0.005, 0.0075}
with the exact stage-2 baseline design (uniform kappa, z-branch lo=1/hi=2/
alpha_high=0.7) -- same renderer as reports/seed_variance_Jurkat.md's
kappa=0.01 baseline, just a smaller kappa.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from renderer_z_branching import build_prediction_z_branch  # noqa: E402

LINE = "Jurkat"
KAPPA = float(sys.argv[1]) if len(sys.argv) > 1 else 0.005
SEEDS = [int(s) for s in sys.argv[2].split(",")] if len(sys.argv) > 2 else [11, 22, 33]
LO, HI, ALPHA_HIGH, CLIP = 1.0, 2.0, 0.7, (-3.0, 3.0)

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"lowk_{KAPPA}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_lowk_{LINE}_{KAPPA}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    rows = []
    for seed in SEEDS:
        pred = build_prediction_z_branch(real, kappa=KAPPA, clip=CLIP, lo=LO, hi=HI,
                                          alpha_high=ALPHA_HIGH, seed=seed)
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
        print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_lowk_{LINE}_{KAPPA}.csv", index=False)
    lines = [f"# Jurkat low-kappa sweep: kappa={KAPPA}\n", df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
