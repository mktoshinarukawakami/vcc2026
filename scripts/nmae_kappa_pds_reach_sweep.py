"""Kappa/PDS/REACH sweep (2026-08-27), per instruction after the sign-accuracy
diagnosis: since transfer delta's sign is ~coinflip (48.7%) and even
oracle-sign-corrected magnitude only reaches NMAE=0.867, there is no path to
improve NMAE via the delta signal itself. New goal: get raw NMAE close to
1.0 (scaled 0) by turning kappa DOWN, while keeping PDS (cosine, scale-
invariant in theory) and REACH as high as possible. Find the kappa with
raw NMAE < 1.02 that maximizes PDS.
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
from nmae_focus_kappa_sweep import build_plain_prediction  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "kappa_pds_reach"
REPORT_PATH = REPO_ROOT / "reports" / "nmae_kappa_pds_reach_sweep.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"

KAPPAS = [0.01, 0.02, 0.05, 0.10, 0.15]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)

    rows = []
    for kappa in KAPPAS:
        print(f"kappa={kappa}...")
        pred = build_plain_prediction(real, kappa=kappa, clip=(-3.0, 3.0), seed=90909)
        pred_path = OUT_DIR / f"pred_k{kappa}.h5ad"
        pred.write_h5ad(pred_path)
        label = f"kappa_{kappa}"
        score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
        run_dir = OUT_DIR / f"run_{label}"
        agg = pd.read_csv(run_dir / "agg_results.csv")
        mean_row = agg[agg["statistic"] == "mean"].iloc[0]
        rows.append({
            "kappa": kappa,
            "nmae_raw": mean_row["de_wilcoxon_lfc_nmae"],
            "pds_cosine": mean_row["pds_cosine"],
            "reach_raw": mean_row["de_wilcoxon_direction_reach_raw"],
            "fid_raw": mean_row["de_wilcoxon_direction_fidelity_yield_raw"],
            "sig_jaccard_raw": mean_row["de_wilcoxon_sig_jaccard"],
        })
        pred_path.unlink()
        print(f"  nmae={rows[-1]['nmae_raw']:.4f} pds={rows[-1]['pds_cosine']:.4f} "
              f"reach={rows[-1]['reach_raw']:.4f} fid={rows[-1]['fid_raw']:.4f}")

    df = pd.DataFrame(rows)
    lines = ["# Kappa / PDS / REACH sweep (Jurkat real bundle)\n"]
    lines.append("Goal: raw NMAE < 1.02 (near scaled-0 floor) while maximizing PDS.\n")
    lines.append(df.to_string(index=False))
    lines.append("")

    eligible = df[df["nmae_raw"] < 1.02]
    if len(eligible):
        best = eligible.loc[eligible["pds_cosine"].idxmax()]
        lines.append(f"**Selected: kappa={best['kappa']}, raw NMAE={best['nmae_raw']:.4f}, "
                     f"PDS={best['pds_cosine']:.4f}, REACH={best['reach_raw']:.4f}, "
                     f"FID={best['fid_raw']:.4f}**\n")
    else:
        lines.append("**No kappa in the tested range reached raw NMAE < 1.02.**\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
