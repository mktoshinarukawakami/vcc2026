"""Noise-floor decomposition (2026-08-29), per explicit user instruction
following the shrinkage sweep's finding that MSE raw never crosses the
"predicting the control" no-skill line (1.0) even at shrinkage=0.1 (measured
1.171/1.073, essentially the delta=0 floor already established in
reports/renderer_no_poisson.md: 1.0789/1.0325). Decomposes that floor (and,
separately, the operating-point config's extra MSE cost) into three sources:

  (1) bootstrap sampling variance: delta=0, no self-injection (the exact
      "GATE" condition from renderer_no_poisson.py), only the draw seed
      varies -- measures how much of the floor's LEVEL is bootstrap noise,
      and its own seed-to-seed spread.
  (2) stochastic-rounding quantization error: full operating-point pipeline
      (3-source GWPS-bulk delta at shrinkage=1.0, self-target injection ON)
      but WITHOUT the final integerization step -- floats straight into the
      scorer. Not submittable; isolates quantization's contribution on top
      of the floor.
  (3) compositional total-restore renormalization: same operating-point
      pipeline but WITHOUT the library-size restore step -- isolates how
      much of the MSE cost is the renormalization itself (a no-op at
      delta=0 by construction, so only meaningful at nonzero delta).

(2) and (3) are measured at the ACTUAL submitted operating point
(shrinkage=1.0, 3-source GWPS-bulk K562, tw=0, alpha=1.3) rather than at
delta=0, since both ablations are literal no-ops when there is no signal to
round or renormalize -- see the module's report for this interpretation
flagged explicitly, in case the user meant something else.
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
import renderer_transfer_backbone as rtb  # noqa: E402
import renderer_transfer_backbone_gwps as gwps  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "noise_decomp"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
RAW_COLS = ["expr_mse_unbiased", "expr_mse_unbiased_capped", "expr_mse_unbiased_capped_norm",
            "de_wilcoxon_lfc_nmae"]


def stochastic_round(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    floor = np.floor(x)
    frac = x - floor
    bump = rng.random(x.shape) < frac
    return (floor + bump).astype(np.int64)


def build_prediction(real: ad.AnnData, genes: list[str], gene_pos: dict, targets: list[str],
                      D: np.ndarray | None, self_log2fc: dict | None, seed: int,
                      skip_round: bool, skip_renorm: bool) -> ad.AnnData:
    """General renderer covering the floor case (D=None, self_log2fc=None) and
    the full operating-point pipeline with optional ablations."""
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        modified = base.astype(np.float64).copy()
        if D is not None:
            downstream = D[i]
            modified[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        if self_log2fc is not None and gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        if not skip_renorm:
            original_total = base.sum(axis=1)
            new_total = modified.sum(axis=1)
            restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
            modified *= restore_factor[:, None]

        if skip_round:
            final = modified  # float straight through, NOT submittable, diagnostic only
        else:
            final = stochastic_round(modified, rng)

        rows.append(final)
        target_col += [pert] * n

    dtype = np.float64 if skip_round else np.int64
    X = np.vstack([r.astype(dtype) for r in rows])
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def get_raw_row(label: str, pred_path: Path, allow_fractional: bool = False) -> dict:
    import shutil
    import subprocess
    run_dir = OUT_ROOT / f"run_{label}"
    if allow_fractional:
        # cell-eval2 CLI rejects fractional values under --input-type counts by default
        # (ValueError: "declared input_type='counts' but values are fractional") -- the
        # pred-side-only escape hatch is cfg.allow_fractional_counts, settable via --set.
        # Verified empirically before wiring this in (see chat: /tmp/float_test_run2).
        subprocess.run(["uv", "run", "cell-eval2", "run", "-ap", str(pred_path), "-ar", str(REAL_PATH),
                         "-o", str(run_dir), "--preset", "vcc2026", "--pert-col", "target_gene",
                         "--control", "non-targeting", "--input-type", "counts",
                         "--set", "allow_fractional_counts=true"], check=True, cwd=REPO_ROOT)
    else:
        score_against_bundle(label, pred_path, REAL_PATH, BUNDLE_DIR, OUT_ROOT)
    agg = pd.read_csv(run_dir / "agg_results.csv")
    mean_row = agg[agg["statistic"] == "mean"].iloc[0]
    row = {c: float(mean_row[c]) for c in RAW_COLS}
    shutil.rmtree(run_dir)
    return row


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

    print(f"[{LINE}] building operating-point (3-source GWPS-bulk, shrink=1.0) delta matrix...")
    hct116 = rtb.build_three_source_deltas(targets, genes, axis_pos)["HCT116"]
    hek293t = rtb.build_three_source_deltas(targets, genes, axis_pos)["HEK293T"]
    k562_gwps = gwps.load_gwps_bulk_k562(targets, genes, axis_pos)
    sources = {"HCT116": hct116, "HEK293T": hek293t, "K562": k562_gwps}
    D_op, _covered = rtb.combine_and_decompose(targets, sources, len(genes), 3, 0.0, 1.3, 1.0, "abs_sum_n")

    rows = []

    # (1) bootstrap sampling variance: delta=0, no self, 5 seeds
    print("\n=== (1) bootstrap sampling variance (delta=0, no self-injection, 5 seeds) ===")
    for seed in [11, 22, 33, 44, 55]:
        pred = build_prediction(real, genes, gene_pos, targets, None, None, seed,
                                 skip_round=False, skip_renorm=False)
        pred_path = OUT_ROOT / f"pred_floor_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        raw = get_raw_row(f"floor_s{seed}", pred_path)
        pred_path.unlink()
        row = {"condition": "1_bootstrap_floor", "seed": seed, **raw}
        rows.append(row)
        print(f"  seed={seed} mse_raw={raw['expr_mse_unbiased_capped_norm']:.4f}", flush=True)

    # baseline: full operating-point pipeline (for comparison), 3 seeds
    print("\n=== baseline: full operating-point pipeline (shrink=1.0, 3 seeds) ===")
    for seed in [11, 22, 33]:
        pred = build_prediction(real, genes, gene_pos, targets, D_op, self_log2fc, seed,
                                 skip_round=False, skip_renorm=False)
        pred_path = OUT_ROOT / f"pred_full_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        raw = get_raw_row(f"full_s{seed}", pred_path)
        pred_path.unlink()
        row = {"condition": "0_full_pipeline", "seed": seed, **raw}
        rows.append(row)
        print(f"  seed={seed} mse_raw={raw['expr_mse_unbiased_capped_norm']:.4f}", flush=True)

    # (2) quantization error: full pipeline minus rounding, 3 seeds
    print("\n=== (2) quantization error (skip stochastic rounding, float straight through) ===")
    for seed in [11, 22, 33]:
        pred = build_prediction(real, genes, gene_pos, targets, D_op, self_log2fc, seed,
                                 skip_round=True, skip_renorm=False)
        pred_path = OUT_ROOT / f"pred_noround_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        try:
            raw = get_raw_row(f"noround_s{seed}", pred_path, allow_fractional=True)
            row = {"condition": "2_no_rounding", "seed": seed, **raw}
        except Exception as e:
            print(f"  seed={seed} FAILED (cell-eval2 likely rejects float input): {e}")
            row = {"condition": "2_no_rounding", "seed": seed, "error": str(e)}
        pred_path.unlink()
        rows.append(row)
        if "expr_mse_unbiased_capped_norm" in row:
            print(f"  seed={seed} mse_raw={row['expr_mse_unbiased_capped_norm']:.4f}", flush=True)

    # (3) compositional renormalization: full pipeline minus total-restore, 3 seeds
    print("\n=== (3) compositional renormalization (skip total-restore) ===")
    for seed in [11, 22, 33]:
        pred = build_prediction(real, genes, gene_pos, targets, D_op, self_log2fc, seed,
                                 skip_round=False, skip_renorm=True)
        pred_path = OUT_ROOT / f"pred_norenorm_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        raw = get_raw_row(f"norenorm_s{seed}", pred_path)
        pred_path.unlink()
        row = {"condition": "3_no_renorm", "seed": seed, **raw}
        rows.append(row)
        print(f"  seed={seed} mse_raw={raw['expr_mse_unbiased_capped_norm']:.4f}", flush=True)

    df = pd.DataFrame(rows)
    out_csv = REPO_ROOT / "reports" / f"noise_floor_decomposition_{LINE}.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}")


if __name__ == "__main__":
    main()
