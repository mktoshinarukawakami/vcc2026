"""Seed-variance quantification (2026-08-28), TOP PRIORITY per explicit user
instruction: the gram-whitening test's "no_whiten" control (same design as
renderer_z_branching.py's (lo=1,hi=2) run) landed at pds_cosine=0.168 vs the
original run's 0.023 -- a 7x swing from rendering-seed alone. Every config
comparison made so far (threshold sweep, kappa sweep, hard-cut, whitening)
used ONE seed per condition, so none of those rankings are trustworthy until
the noise floor is known.

Selected best config (locked: kappa=0.01, lo=1, hi=2, ALPHA_HIGH=0.7,
no-Poisson renderer), run with 5 different rendering seeds per line. Reports
mean/std of all 6 metrics + avg_score (from_replicate). Decision rule going
forward (user's own rule): a difference smaller than 2*std is noise, not a
real effect.

Takes the full 184/185-target eval panel (not subsampled) to avoid the risk
of a target-subsample requiring a freshly-built real-bundle anchor (adds a
new discrepancy source) -- accepted as the safer choice over the panel-size
speedup the user suggested as an option, run in background so wall-clock
isn't blocking.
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
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from renderer_z_branching import build_prediction_z_branch  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "seed_variance"
REPORT_PATH = REPO_ROOT / "reports" / f"seed_variance_{LINE}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

LO, HI, ALPHA_HIGH, KAPPA, CLIP = 1.0, 2.0, 0.7, 0.01, (-3.0, 3.0)
SEEDS = [11, 22, 33, 44, 55]
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)

    rows = []
    for seed in SEEDS:
        print(f"[{LINE}] seed={seed}...")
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
        print(f"  avg_score={row.get('avg_score'):.4f}  pds={row.get('pds_cosine'):.4f}  "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"seed_variance_{LINE}.csv", index=False)

    lines = [f"# Seed variance: {LINE}, locked config (kappa=0.01, lo=1, hi=2, ALPHA_HIGH=0.7)\n"]
    lines.append(f"5 rendering seeds: {SEEDS}. Same real.h5ad/bundle throughout -- only the "
                 "renderer's own RNG (bootstrap draw + self-KD jitter + stochastic rounding) varies.\n")
    lines.append(df.to_string(index=False))
    lines.append("")
    lines.append("| metric | mean | std | 2*std |")
    lines.append("|---|---|---|---|")
    for m in SCORE_METRICS:
        mean, std = df[m].mean(), df[m].std()
        lines.append(f"| {m} | {mean:.4f} | {std:.4f} | {2*std:.4f} |")
    lines.append("")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
