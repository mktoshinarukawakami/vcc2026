"""Production-scale IPF floor-coefficient sweep (2026-09-21 user spec).

Dampening the tilt term alone left n_pred essentially unchanged (6136.5 ->
6125.0 at tilt_scale=0.5, reports/production_tilt_scale_check.md) -- the
suspected real driver is the FLOOR mix (`x = (1-floor_coef)*x +
floor_coef*p`), which guarantees no gene ever has an exact structural zero
across the population -- this is what lets IPF fill in low-CPM genes at
all, but likely also tightens the per-cell variance far more than intended
at floor_coef=0.001 (current), inflating Wilcoxon power for every gene.

Sweeps floor_coef in {0.0003, 0.0001, 0.0} against the current 0.001
baseline (reused from cache: production_ipf_ablation_check.py's "ipf" run
and production_tilt_scale_check.py's "t1.0" pseudobulk -- same D, same
seed, tilt_scale=1.0 unchanged, ONLY floor_coef varies here per the
single-variable principle). Context A only, same self-best "nikujaga" D
matrix and real official control.

Target (per external memo's own reported "fid-safe" range for their
pipeline): n_pred ~835-1,500/target. Verifies mean preservation (cosine
sim vs the 0.001 baseline) at every floor_coef tested.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/production_floor_coef_sweep.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_v11_dualmoment_render import render_context  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026_batched  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
CTX = "A"
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
D_PATH = REPO / "data" / "interim" / f"v11_D_final_{CTX}_{TAG}.npy"
OUT_DIR = REPO / "data" / "interim" / "npred_check"
ALPHA_SIG = 0.05
N_CELLS_PER_PERT = 400
FLOOR_COEFS = [0.0003, 0.0001, 0.0]
BASELINE_PB = OUT_DIR / f"pseudobulk_t1.0_{CTX}.npy"
BASELINE_DE = OUT_DIR / f"de_pred_ablation_ipf_{CTX}.parquet"


def pseudobulk_cpm(X_csr, n_targets: int, n_cells_per: int, n_genes: int) -> np.ndarray:
    out = np.zeros((n_targets, n_genes))
    for i in range(n_targets):
        block = X_csr[i * n_cells_per:(i + 1) * n_cells_per].toarray().astype(np.float64)
        lib = block.sum(axis=1, keepdims=True)
        lib[lib == 0] = 1.0
        out[i] = (block / lib * 1e6).mean(axis=0)
    return out


def n_pred_from_de(de_df: pd.DataFrame) -> dict:
    sig = de_df[de_df["p_adj"] < ALPHA_SIG]
    sig = sig[sig["target"] != sig["feature"]]
    per_t = sig.groupby("target").size()
    return dict(median=float(per_t.median()) if len(per_t) else 0.0,
               mean=float(per_t.mean()) if len(per_t) else 0.0,
               min=float(per_t.min()) if len(per_t) else 0.0,
               max=float(per_t.max()) if len(per_t) else 0.0)


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    D = np.load(D_PATH)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{CTX}.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()

    assert BASELINE_PB.exists() and BASELINE_DE.exists(), "baseline (floor=0.001) cache missing"
    pb_baseline = np.load(BASELINE_PB)
    npred_baseline = n_pred_from_de(pd.read_parquet(BASELINE_DE))
    print(f"[floor=0.001, baseline] n_pred median={npred_baseline['median']:.1f}", flush=True)

    rows = [dict(floor_coef=0.001, n_pred_median=npred_baseline["median"],
                n_pred_mean=npred_baseline["mean"], n_pred_min=npred_baseline["min"],
                n_pred_max=npred_baseline["max"], cos_min=1.0, cos_median=1.0)]

    for fc in FLOOR_COEFS:
        pb_out = OUT_DIR / f"pseudobulk_floor{fc:g}_{CTX}.npy"
        de_out = OUT_DIR / f"de_pred_floor{fc:g}_{CTX}.parquet"
        if pb_out.exists() and de_out.exists():
            print(f"[floor={fc:g}] cached, loading...", flush=True)
            pb = np.load(pb_out)
            de_df = pd.read_parquet(de_out)
        else:
            print(f"[floor={fc:g}] rendering context {CTX}...", flush=True)
            rng_master = np.random.default_rng(SEED)
            X, reuse = render_context(CTX, ctrl_X, D, perts, genes, gene_pos, self_log2fc, rng_master,
                                      tilt_scale=1.0, floor_coef=fc)
            print(f"[floor={fc:g}] rendered {X.shape}, nnz={X.nnz}", flush=True)
            pb = pseudobulk_cpm(X, len(perts), N_CELLS_PER_PERT, len(genes))
            np.save(pb_out, pb)

            tgt_col = [p for p in perts for _ in range(N_CELLS_PER_PERT)]
            pred = ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tgt_col}), var=pd.DataFrame(index=genes))
            del X
            gc.collect()
            combined = ad.concat([pred, ad.AnnData(X=ctrl_X, obs=pd.DataFrame({"target_gene": "non-targeting"},
                                                                              index=ctrl.obs_names),
                                                    var=pd.DataFrame(index=genes))],
                                 join="outer", index_unique="-")
            del pred
            gc.collect()
            print(f"[floor={fc:g}] combined {combined.shape}, computing DE (3 batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=3, seed=0)
            de_df = de_pl.to_pandas()
            del combined
            gc.collect()
            de_df.to_parquet(de_out)

        npred = n_pred_from_de(de_df)
        cos_per_target = np.array([
            np.dot(pb_baseline[i], pb[i]) / (np.linalg.norm(pb_baseline[i]) * np.linalg.norm(pb[i]) + 1e-30)
            for i in range(pb.shape[0])
        ])
        print(f"[floor={fc:g}] n_pred: median={npred['median']:.1f} mean={npred['mean']:.1f} "
              f"min={npred['min']:.0f} max={npred['max']:.0f}  |  cosine vs baseline: "
              f"min={cos_per_target.min():.6f} median={np.median(cos_per_target):.6f}", flush=True)
        rows.append(dict(floor_coef=fc, n_pred_median=npred["median"], n_pred_mean=npred["mean"],
                         n_pred_min=npred["min"], n_pred_max=npred["max"],
                         cos_min=float(cos_per_target.min()), cos_median=float(np.median(cos_per_target))))
        del pb, de_df
        gc.collect()

    df = pd.DataFrame(rows)
    out_csv = REPO / "reports" / "production_floor_coef_sweep.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
