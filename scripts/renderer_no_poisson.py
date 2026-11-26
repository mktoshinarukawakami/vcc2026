"""Stage 1 (2026-08-28), per explicit user instruction after
reports/renderer_noise_floor.md: the deployed renderer bootstraps 400 real
control cells (already-real sampling variance) and THEN re-Poisson-samples
the delta-modified mean -- double-counting sampling noise. Remove the Poisson
step:

  1. bootstrap 400 cells from NTC (real variance already present here)
  2. apply 2**delta_g per gene (log2FC convention, same as existing code)
  3. renormalize each cell back to its ORIGINAL total UMI (library-size
     compositional-artifact fix, per [[vcc2026_submission_design]] point 3)
  4. stochastic rounding to integers (no Poisson) -- preserves expectation
     exactly; the only extra variance is quantization noise, not a second
     sampling draw.

Gate: with delta COMPLETELY zero (no downstream signal, no self-target
knockdown -- same "Condition A" as renderer_noise_floor.py, now on the new
renderer), does MSE raw drop from 1.61/1.37 (Poisson) to <=1.1? Also reports
kappa=0.01 with the new renderer for context, but the zero-delta number is
the actual gate.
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

OUT_DIR_JURKAT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "no_poisson"
OUT_DIR_RPE1 = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "no_poisson"
REPORT_PATH = REPO_ROOT / "reports" / "renderer_no_poisson.md"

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
RAW_COLS = ["expr_mse_unbiased", "expr_mse_unbiased_capped", "expr_mse_unbiased_capped_norm",
            "de_wilcoxon_lfc_nmae"]
LAMBDA = 1.0


def stochastic_round(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    floor = np.floor(x)
    frac = x - floor
    bump = rng.random(x.shape) < frac
    return (floor + bump).astype(np.int64)


def build_prediction_no_poisson(real: ad.AnnData, kappa: float, clip: tuple[float, float],
                                 seed: int, apply_downstream: bool, apply_self: bool) -> ad.AnnData:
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
        base = ntc_X[idx].copy()  # bootstrap: real sampling variance already present
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        modified = base.astype(np.float64).copy()
        if apply_downstream:
            d, zg = delta[pert], z[pert]
            shrink = (zg**2) / (zg**2 + LAMBDA)
            downstream_log2fc = np.clip(d * shrink * kappa, *clip)
            modified[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]

        if apply_self and gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        # step 3: renormalize to each cell's ORIGINAL total UMI (library-size restore)
        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        # step 4: stochastic rounding, NOT Poisson
        final = stochastic_round(modified, rng)

        rows.append(final)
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
    lines = ["# Stage 1: remove double-Poisson-resampling from the renderer\n"]
    lines.append("bootstrap -> apply 2**delta -> restore library size -> stochastic round "
                  "(no Poisson). Gate: zero-delta MSE raw <= 1.1 (was 1.61/1.37 with Poisson, "
                  "reports/renderer_noise_floor.md).\n")

    results = {}
    for label, cfg in LINES.items():
        print(f"=== {label} ===")
        cfg["out"].mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(cfg["real"])

        print("  zero-delta (no downstream, no self-KD) -- THE GATE...")
        pred0 = build_prediction_no_poisson(real, kappa=0.0, clip=(-3.0, 3.0), seed=13579,
                                             apply_downstream=False, apply_self=False)
        p0 = cfg["out"] / "pred_zero.h5ad"
        pred0.write_h5ad(p0)
        row0 = get_raw_row("zero", p0, cfg)
        p0.unlink()

        print("  kappa=0.01, self-KD on (current production magnitude, for context)...")
        pred1 = build_prediction_no_poisson(real, kappa=0.01, clip=(-3.0, 3.0), seed=24681,
                                             apply_downstream=True, apply_self=True)
        p1 = cfg["out"] / "pred_k001.h5ad"
        pred1.write_h5ad(p1)
        row1 = get_raw_row("k001", p1, cfg)
        p1.unlink()

        results[label] = {"zero-delta (GATE)": row0, "kappa=0.01 (context)": row1}
        print(f"  zero-delta MSE raw={row0['expr_mse_unbiased_capped_norm']:.4f}  "
              f"kappa0.01 MSE raw={row1['expr_mse_unbiased_capped_norm']:.4f}")

    prior = {"Jurkat": 1.6142, "RPE1": 1.3707}  # Condition A, Poisson renderer, renderer_noise_floor.md
    for label, res in results.items():
        lines.append(f"## {label}\n")
        lines.append("| condition | MSE raw (expr_mse_unbiased_capped_norm) | expr_mse_unbiased | de_wilcoxon_lfc_nmae |")
        lines.append("|---|---|---|---|")
        for cond_label, row in res.items():
            lines.append(f"| {cond_label} | {row['expr_mse_unbiased_capped_norm']:.4f} | "
                          f"{row['expr_mse_unbiased']:.6f} | {row['de_wilcoxon_lfc_nmae']:.4f} |")
        lines.append("")
        gate_val = res["zero-delta (GATE)"]["expr_mse_unbiased_capped_norm"]
        lines.append(f"Prior (Poisson) zero-delta MSE raw was {prior[label]:.4f}. "
                     f"New (no-Poisson) zero-delta MSE raw is {gate_val:.4f} "
                     f"({'PASS' if gate_val <= 1.1 else 'FAIL'} the <=1.1 gate).\n")

    all_pass = all(res["zero-delta (GATE)"]["expr_mse_unbiased_capped_norm"] <= 1.1 for res in results.values())
    lines.append(f"## Verdict: {'PASS' if all_pass else 'FAIL'}\n")
    if all_pass:
        lines.append("Both lines cleared the <=1.1 gate. Proceed to stage 2 (z-confidence "
                     "branching) on top of this renderer.\n")
    else:
        lines.append("Gate not cleared on at least one line -- do not proceed to stage 2 or submit "
                     "until the remaining gap is understood.\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
