"""Confirm kappa=0.01/0.02 on RPE-1's real bundle (Context B analogue), so the
final submission kappa choice isn't based on Jurkat alone. Reuses the same
plain-renderer + score_against_bundle pattern as nmae_kappa_pds_reach_sweep.py.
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

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "kappa_confirm"
REPORT_PATH = REPO_ROOT / "reports" / "nmae_kappa_rpe1_confirm.md"
RPE1_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"
RPE1_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "bundle"
LAMBDA = 1.0
KAPPAS = [0.01, 0.02, 0.05]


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


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading RPE-1 v2 real data...")
    real = ad.read_h5ad(RPE1_REAL_PATH)

    rows = []
    for kappa in KAPPAS:
        print(f"kappa={kappa}...")
        pred = build_plain_prediction(real, kappa=kappa, clip=(-3.0, 3.0), seed=70707)
        pred_path = OUT_DIR / f"pred_k{kappa}.h5ad"
        pred.write_h5ad(pred_path)
        label = f"kappa_{kappa}"
        score_against_bundle(label, pred_path, RPE1_REAL_PATH, RPE1_BUNDLE_DIR, OUT_DIR)
        run_dir = OUT_DIR / f"run_{label}"
        agg = pd.read_csv(run_dir / "agg_results.csv")
        mean_row = agg[agg["statistic"] == "mean"].iloc[0]
        rows.append({
            "kappa": kappa,
            "nmae_raw": mean_row["de_wilcoxon_lfc_nmae"],
            "pds_cosine": mean_row["pds_cosine"],
            "reach_raw": mean_row["de_wilcoxon_direction_reach_raw"],
            "fid_raw": mean_row["de_wilcoxon_direction_fidelity_yield_raw"],
        })
        pred_path.unlink()
        print(f"  nmae={rows[-1]['nmae_raw']:.4f} pds={rows[-1]['pds_cosine']:.4f}")

    df = pd.DataFrame(rows)
    lines = ["# Kappa confirmation on RPE-1 real bundle (Context B analogue)\n"]
    lines.append(df.to_string(index=False))
    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
