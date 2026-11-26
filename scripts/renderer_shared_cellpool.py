"""Partial cell-sharing renderer (2026-08-29), per explicit user design
proposal following the noise-floor decomposition: if bootstrap sampling
variance (source ①) dominates the MSE floor, cancel it by sharing a common
base subset of cells across ALL perturbations within a line, rather than
each perturbation drawing its own fully-independent 400-cell bootstrap. User's
explicit caveat: sharing 100% of cells would collapse the between-perturbation
variance B that cell-eval2's own jackknife correction depends on (its own
catalog.py comments warn a degenerate "reuse ONE emitted cell block for every
perturbation" case forfeits the correction and reads WORSE, not better) --
so this sweeps a PARTIAL common fraction rather than testing only 0%/100%.

Mechanism: draw ONE shared pool of 400 cells per line per seed (400 = the max
per-perturbation cell count on both harness panels, and the real submission's
own per-perturbation count). For a perturbation needing n_i cells,
shared_count = round(common_frac * n_i); its cells are
[shared_pool[:shared_count]] + [shared_count independently-bootstrapped cells
unique to this perturbation]. At common_frac=0 this is identical to every
other renderer this session (fully independent per-perturbation bootstrap);
at common_frac=1 every perturbation's cells would be a prefix of the same
400-cell pool (the degenerate case cell-eval2 warns about, hence swept only
up to 0.75 per instruction).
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
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
SEEDS = [int(s) for s in sys.argv[2].split(",")] if len(sys.argv) > 2 else [11, 22, 33]
COMMON_FRACS = [float(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.0, 0.25, 0.5, 0.75]

OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "shared_cellpool"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SHARED_POOL_SIZE = 400  # max per-perturbation cell count on both harness panels; matches the real submission's 400
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def stochastic_round(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    floor = np.floor(x)
    frac = x - floor
    bump = rng.random(x.shape) < frac
    return (floor + bump).astype(np.int64)


def build_prediction_shared(real: ad.AnnData, genes: list[str], gene_pos: dict, targets: list[str],
                             D: np.ndarray, self_log2fc: dict, seed: int, common_frac: float) -> ad.AnnData:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    rng_master = np.random.default_rng(seed)
    # ONE shared pool per line per seed -- drawn first, before any perturbation-specific draw
    shared_rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
    shared_idx = shared_rng.integers(0, n_ctrl, size=SHARED_POOL_SIZE)
    shared_pool = ntc_X[shared_idx]

    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        n_shared = round(common_frac * n)
        n_indiv = n - n_shared
        shared_part = shared_pool[:n_shared]
        if n_indiv > 0:
            idx = rng.integers(0, n_ctrl, size=n_indiv)
            indiv_part = ntc_X[idx]
            base = np.vstack([shared_part, indiv_part]) if n_shared > 0 else indiv_part
        else:
            base = shared_part
        base = base.copy()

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
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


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
    D, _covered = rtb.combine_and_decompose(targets, sources, len(genes), 3, 0.0, 1.3, 1.0, "abs_sum_n")

    rows = []
    for common_frac in COMMON_FRACS:
        name = f"common{common_frac}"
        out_dir = OUT_ROOT / name
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"\n[{LINE}/{name}] common_frac={common_frac}")
        for seed in SEEDS:
            rtb.check_disk(f"{LINE}/{name}/seed{seed}")
            pred = build_prediction_shared(real, genes, gene_pos, targets, D, self_log2fc, seed, common_frac)
            pred_path = out_dir / f"pred_s{seed}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
            pred_path.unlink()
            run_dir = out_dir / f"run_s{seed}"
            raw_mse = rtb.read_raw_mse(run_dir)
            if run_dir.exists():
                shutil.rmtree(run_dir)
            row = {"line": LINE, "common_frac": common_frac, "seed": seed, **raw_mse}
            for m in SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[m] = float(sub["from_replicate"].iloc[0])
            rows.append(row)
            print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
                  f"mse_capped_norm_raw={row.get('expr_mse_unbiased_capped_norm_raw'):.4f}", flush=True)

    df = pd.DataFrame(rows)
    out_csv = REPO_ROOT / "reports" / f"shared_cellpool_{LINE}.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}", flush=True)


if __name__ == "__main__":
    main()
