"""Sparsity-release called-set DEFINITION sweep (2026-08-29e), per explicit
user correction: `conserved_score > 0` measured too broad (89.7% of
(target,gene) entries vs the source memo's ~31% scale, 5,601/18,080), and
REACH flipped negative -- consistent with REACH's own definition (the depth
at which sign-agreement holds when genes are ranked by confidence) being
contaminated by admitting low-confidence genes into the called set.

Sweeps `min_conservation` in {1.0 (3/3 unanimous), 2/3 (>=2 of 3 agree)},
alongside the ALREADY-MEASURED baseline (no release) and `> 0` point from
sparsity_release_test_{LINE}_shrink{SHRINKAGE}.csv (not re-run --
deterministic given the same seed, re-running would reproduce identical
bytes). Reports, per candidate: called-set size (overall % and mean genes/
perturbation), PDS (bit-invariance), MSE raw delta, FID delta, REACH delta
(the decisive one per user's own selection criterion: pick the definition
that keeps REACH positive while FID rises).

User's supporting evidence for expecting 3/3 unanimous to be higher-quality
than looser agreement: this session's [[vcc2026_sign_accuracy_investigation]]
found unanimous 3-source agreement at 73.4%/68.3% (Jurkat/RPE-1) sign
accuracy vs 2/3-majority at 61.7%/59.3% -- a real, previously-measured gap.
"""

from __future__ import annotations

import shutil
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from sparsity_release import release_sparsity  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
SHRINKAGE = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 11

OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "sparsity_release_test"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]

CANDIDATES = [("eq_1", 1.0), ("ge_2_3", 2.0 / 3.0)]


def build_prediction_variant(real, genes, gene_pos, targets, D, conserved_score, self_log2fc, seed, min_conservation):
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    total_before_all, total_after_all = [], []
    called_counts = []

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = stochastic_round(modified, rng)

        col_sum_before = final.sum(axis=0).copy()
        final, called = release_sparsity(final, conserved_score[i], non_self_mask, rng,
                                          min_conservation=min_conservation)
        col_sum_after = final.sum(axis=0)
        total_before_all.append(col_sum_before)
        total_after_all.append(col_sum_after)
        called_counts.append(int(called.sum()))

        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))

    max_diff = max(np.max(np.abs(a - b)) for a, b in zip(total_before_all, total_after_all))
    print(f"  [INVARIANCE CHECK] max |column_sum_after - column_sum_before| = {max_diff} (should be 0)")
    print(f"  called set: mean {np.mean(called_counts):.1f} genes/perturbation "
          f"(min {min(called_counts)}, max {max(called_counts)})")
    return pred


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

    print(f"[{LINE}] building operating-point delta matrix (shrink={SHRINKAGE})...")
    hct116 = rtb.build_three_source_deltas(targets, genes, axis_pos)["HCT116"]
    hek293t = rtb.build_three_source_deltas(targets, genes, axis_pos)["HEK293T"]
    k562_gwps = gwps.load_gwps_bulk_k562(targets, genes, axis_pos)
    sources = {"HCT116": hct116, "HEK293T": hek293t, "K562": k562_gwps}
    D, _covered = rtb.combine_and_decompose(targets, sources, len(genes), 3, 0.0, 1.3, SHRINKAGE, "abs_sum_n")
    _combined, conserved_score, _covered2 = rtb.compute_conservation_score(
        targets, sources, len(genes), 3, "abs_sum_n")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, min_cons in CANDIDATES:
        n_called_total = int((conserved_score >= min_cons - 1e-9).sum())
        pct = 100 * n_called_total / conserved_score.size
        print(f"\n=== {label} (min_conservation={min_cons:.4f}) ===")
        print(f"  called set (whole matrix): {n_called_total}/{conserved_score.size} entries ({pct:.1f}%)")

        pred = build_prediction_variant(real, genes, gene_pos, targets, D, conserved_score,
                                         self_log2fc, SEED, min_cons)
        pred_path = OUT_ROOT / f"pred_{label}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(label, pred_path, REAL_PATH, BUNDLE_DIR, OUT_ROOT)
        pred_path.unlink()
        run_dir = OUT_ROOT / f"run_{label}"
        raw_mse = rtb.read_raw_mse(run_dir)
        if run_dir.exists():
            shutil.rmtree(run_dir)
        row = {"line": LINE, "shrinkage": SHRINKAGE, "condition": label, "min_conservation": min_cons,
               "called_pct_of_matrix": pct, **raw_mse}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"  pds={row.get('pds_cosine'):.4f} mse_capped_norm_raw={row.get('expr_mse_unbiased_capped_norm_raw'):.4f} "
              f"fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f} "
              f"reach={row.get('de_wilcoxon_direction_reach_raw'):.4f} avg={row.get('avg_score'):.4f}", flush=True)

    df = pd.DataFrame(rows)
    out_csv = REPO_ROOT / "reports" / f"sparsity_release_threshold_sweep_{LINE}_shrink{SHRINKAGE}.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}")


if __name__ == "__main__":
    main()
