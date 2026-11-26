"""NMAE-focused investigation (2026-08-27), per explicit instruction: no
floor/sharpening/Layer3 confounds, plain v4-style renderer only (bootstrap *
z-shrunk kappa-scaled delta, Poisson), real cell-eval2 bundle scoring for
every data point (rule: never submit anything not measured on the harness).

1. Reference vs predicted |lfc| distribution (median/p90/p99) for real-
   significant genes, at kappa=0.15 (representative point) -- where are we
   over-predicting?
2. Kappa sweep {0.02, 0.05, 0.1, 0.15, 0.2, 0.3}, raw NMAE via the real
   Jurkat bundle (score_against_bundle, not a hand-rolled approximation).
3. LFC clip sweep ([-1,1]/[-2,2]/[-3,3]) at the best kappa from (2).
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
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "nmae_focus"
REPORT_PATH = REPO_ROOT / "reports" / "nmae_focus_kappa_sweep.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"
JURKAT_DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"
LAMBDA = 1.0


def build_plain_prediction(real: ad.AnnData, kappa: float, clip: tuple[float, float], seed: int) -> ad.AnnData:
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
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d * shrink * kappa, *clip)

        modified = base.copy()
        modified[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]
        final = rng.poisson(modified).astype(np.float64)

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

        rows.append(final.astype(np.int64))
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def get_raw_nmae(label: str, pred_path: Path) -> float:
    s = score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
    run_dir = OUT_DIR / f"run_{label}"
    agg = pd.read_csv(run_dir / "agg_results.csv")
    return float(agg[agg["statistic"] == "mean"]["de_wilcoxon_lfc_nmae"].iloc[0])


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)
    real_de = pd.read_parquet(JURKAT_DE_PATH)
    real_sig = real_de[real_de["p_adj"] < 0.05]

    lines = ["# NMAE-focused investigation: reference vs predicted lfc, kappa sweep, clip sweep\n"]

    print("=== 1: distribution comparison at kappa=0.15 ===")
    pred015 = build_plain_prediction(real, kappa=0.15, clip=(-3.0, 3.0), seed=24680)
    pred015.write_h5ad(OUT_DIR / "pred_dist_check.h5ad")
    pred_de = compute_de_vcc2026(pred015, groupby="target_gene").to_pandas()
    merged = real_sig.merge(pred_de, on=["target", "feature"], suffixes=("_real", "_pred"), how="left")
    merged["log2_fold_change_pred"] = merged["log2_fold_change_pred"].fillna(0.0)
    (OUT_DIR / "pred_dist_check.h5ad").unlink()

    lines.append("## 1. Reference vs predicted |lfc| distribution (real-significant genes, kappa=0.15)\n")
    lines.append("real |lfc|: " + str(merged["log2_fold_change_real"].abs().quantile([0.5, 0.9, 0.99]).to_dict()))
    lines.append("pred |lfc|: " + str(merged["log2_fold_change_pred"].abs().quantile([0.5, 0.9, 0.99]).to_dict()))
    ratio = merged["log2_fold_change_pred"].abs() / merged["log2_fold_change_real"].abs().replace(0, np.nan)
    lines.append(f"pred/real |lfc| ratio: median={ratio.median():.3f}, p90={ratio.quantile(0.9):.3f}")
    over = merged[merged["log2_fold_change_pred"].abs() > merged["log2_fold_change_real"].abs() * 2]
    lines.append(f"genes where |pred_lfc| > 2x|real_lfc|: {len(over)}/{len(merged)} "
                 f"({100*len(over)/max(len(merged),1):.1f}%)\n")
    merged.to_csv(REPO_ROOT / "reports" / "nmae_focus_lfc_comparison.csv", index=False)

    print("\n=== 2: kappa sweep (clip=[-3,3]) ===")
    kappa_results = []
    for kappa in [0.02, 0.05, 0.1, 0.15, 0.2, 0.3]:
        print(f"kappa={kappa}...")
        pred = build_plain_prediction(real, kappa=kappa, clip=(-3.0, 3.0), seed=11111)
        pred_path = OUT_DIR / f"pred_k{kappa}.h5ad"
        pred.write_h5ad(pred_path)
        nmae = get_raw_nmae(f"kappa_{kappa}", pred_path)
        pred_path.unlink()
        kappa_results.append({"kappa": kappa, "nmae_raw": nmae})
        print(f"  raw NMAE = {nmae:.4f}")

    kdf = pd.DataFrame(kappa_results)
    lines.append("## 2. Kappa sweep (clip=[-3,3]), raw NMAE via real Jurkat bundle\n")
    lines.append(kdf.to_string(index=False))
    lines.append("")
    best_kappa = kdf.loc[kdf["nmae_raw"].idxmin(), "kappa"]
    best_nmae = kdf["nmae_raw"].min()
    lines.append(f"**Best: kappa={best_kappa}, raw NMAE={best_nmae:.4f}**\n")

    print(f"\n=== 3: clip sweep at kappa={best_kappa} ===")
    clip_results = []
    for clip in [(-1.0, 1.0), (-2.0, 2.0), (-3.0, 3.0)]:
        print(f"clip={clip}...")
        pred = build_plain_prediction(real, kappa=float(best_kappa), clip=clip, seed=22222)
        pred_path = OUT_DIR / f"pred_clip{clip[1]}.h5ad"
        pred.write_h5ad(pred_path)
        nmae = get_raw_nmae(f"clip_{clip[1]}", pred_path)
        pred_path.unlink()
        clip_results.append({"clip": clip, "nmae_raw": nmae})
        print(f"  raw NMAE = {nmae:.4f}")

    cdf = pd.DataFrame(clip_results)
    lines.append(f"## 3. Clip sweep at kappa={best_kappa}\n")
    lines.append(cdf.to_string(index=False))
    lines.append("")

    overall_best_nmae = min(best_nmae, cdf["nmae_raw"].min())
    lines.append(f"## Verdict\n")
    lines.append(f"Overall best raw NMAE found: {overall_best_nmae:.4f} "
                 f"({'BELOW' if overall_best_nmae < 0.95 else 'still ABOVE'} the 0.95 target)\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
