"""Verification 3 (2026-08-28): quantify how much of the V5 submission's raw
MSE (leaderboard: ours 1.959 vs 1st place 0.959 vs 1.0 for a pure "no change"
prediction) comes from the RENDERER's own resampling noise, independent of
whether the transferred delta signal is right or wrong.

"MSE raw" here = `expr_mse_unbiased_capped_norm`'s MEAN row from cell-eval2's
`run` step output (agg_results.csv) -- i.e. the same column
nmae_kappa_pds_reach_sweep.py/nmae_kappa_rpe1_confirm.py already read as
"nmae_raw" for the NMAE metric (pre score/--scale step). Cross-checked against
the leaderboard convention the user described (predict-no-change ~= 1.0,
worse-than-noise-floor prediction > 1.0): at kappa=0.01 (current V5 config)
this column already reads 1.647 (Jurkat) / 1.385 (RPE-1) locally -- see
existing run dirs, reused here without rerunning -- consistent in direction
and order of magnitude with the real leaderboard's 1.959.

Condition A: delta==0 AND self_log2fc==0 (pure Poisson-resample of the NTC
bootstrap base, zero perturbation signal of any kind) -- the literal "no
delta applied" floor requested. Condition A2: delta==0 but self_log2fc kept
(target-only knockdown, kappa=0 in the production renderer) -- isolates how
much of Condition A's floor is inflated further once real per-cell KD
heterogeneity noise is added, still with zero downstream signal.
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

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "renderer_noise"
OUT_DIR_RPE1 = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "renderer_noise"
REPORT_PATH = REPO_ROOT / "reports" / "renderer_noise_floor.md"

LINES = {
    "Jurkat": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle",
        "out": OUT_DIR,
        "kappa001_run": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "kappa_pds_reach" / "run_kappa_0.01",
    },
    "RPE1": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "bundle",
        "out": OUT_DIR_RPE1,
        "kappa001_run": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "kappa_confirm" / "run_kappa_0.01",
    },
}

RAW_COLS = ["expr_mse_unbiased", "expr_mse_unbiased_capped", "expr_mse_unbiased_capped_norm",
            "de_wilcoxon_lfc_nmae"]


def build_condition_a(real: ad.AnnData, seed: int, keep_self: bool) -> ad.AnnData:
    """delta==0, self_log2fc==0 unless keep_self. Same resample/rng structure
    as nmae_focus_kappa_sweep.build_plain_prediction so the ONLY difference
    from the kappa=0.01 production run is the signal itself."""
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    if keep_self:
        _, _, self_log2fc = compute_signals_ensembl(genes, targets)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        final = rng.poisson(base).astype(np.float64)

        if keep_self:
            gi = gene_pos.get(pert)
            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

        rows.append(final.astype(np.int64))
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def get_raw_row(label: str, pred_path: Path, cfg: dict) -> dict:
    score_against_bundle(label, pred_path, cfg["real"], cfg["bundle"], cfg["out"])
    run_dir = cfg["out"] / f"run_{label}"
    agg = pd.read_csv(run_dir / "agg_results.csv")
    mean_row = agg[agg["statistic"] == "mean"].iloc[0]
    return {c: float(mean_row[c]) for c in RAW_COLS}


def main() -> None:
    lines = ["# Renderer noise floor: raw MSE with zero delta applied (Condition A)\n"]
    lines.append("'MSE raw' = `expr_mse_unbiased_capped_norm` mean from cell-eval2's `run` step "
                  "(agg_results.csv, pre score/--scale) -- the same column already read as "
                  "'nmae_raw' for the NMAE metric by nmae_kappa_pds_reach_sweep.py, applied here to "
                  "the MSE column. Real leaderboard reference (user-supplied): V5 submission "
                  "MSE raw=1.959, 1st place=0.959, a 'predict no change' baseline ~=1.0.\n")

    results = {}
    for label, cfg in LINES.items():
        print(f"=== {label} ===")
        cfg["out"].mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(cfg["real"])

        print("  Condition A: zero delta, zero self_log2fc (pure resample noise)...")
        predA = build_condition_a(real, seed=13579, keep_self=False)
        pathA = cfg["out"] / "pred_condA.h5ad"
        predA.write_h5ad(pathA)
        rowA = get_raw_row("condA", pathA, cfg)
        pathA.unlink()

        print("  Condition A2: zero downstream delta, self-KD kept (kappa=0)...")
        predA2 = build_condition_a(real, seed=24681, keep_self=True)
        pathA2 = cfg["out"] / "pred_condA2.h5ad"
        predA2.write_h5ad(pathA2)
        rowA2 = get_raw_row("condA2", pathA2, cfg)
        pathA2.unlink()

        kappa001_agg = pd.read_csv(cfg["kappa001_run"] / "agg_results.csv")
        mean_row = kappa001_agg[kappa001_agg["statistic"] == "mean"].iloc[0]
        row_k001 = {c: float(mean_row[c]) for c in RAW_COLS}

        results[label] = {"A": rowA, "A2": rowA2, "kappa0.01 (current V5 config)": row_k001}
        print(f"  A(no signal)={rowA['expr_mse_unbiased_capped_norm']:.4f}  "
              f"A2(self-KD only)={rowA2['expr_mse_unbiased_capped_norm']:.4f}  "
              f"kappa0.01={row_k001['expr_mse_unbiased_capped_norm']:.4f}")

    for label, res in results.items():
        lines.append(f"## {label}\n")
        lines.append("| condition | expr_mse_unbiased_capped_norm (\"MSE raw\") | expr_mse_unbiased | de_wilcoxon_lfc_nmae |")
        lines.append("|---|---|---|---|")
        for cond_label, row in res.items():
            lines.append(f"| {cond_label} | {row['expr_mse_unbiased_capped_norm']:.4f} | "
                          f"{row['expr_mse_unbiased']:.6f} | {row['de_wilcoxon_lfc_nmae']:.4f} |")
        lines.append("")

    lines.append("## Interpretation\n")
    lines.append("Condition A isolates the renderer's OWN resampling noise (Poisson resample of a "
                  "bootstrapped NTC baseline; the exact same resample step used at every kappa) with "
                  "zero perturbation signal of any kind -- if Condition A's MSE raw is already well "
                  "above ~1.0, that gap is pure rendering-noise cost, unrelated to delta sign/magnitude "
                  "accuracy, and no amount of fixing the transfer signal (verifications 1/2) can close "
                  "it. Condition A2 isolates how much of that gap is specifically the always-applied "
                  "self-target knockdown's per-cell jitter (`SELF_PER_CELL_SD`) vs the bare resample. "
                  "The gap from A/A2 up to kappa=0.01 is the added cost of the (currently ~60% sign-"
                  "accurate) downstream transfer signal itself.\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
