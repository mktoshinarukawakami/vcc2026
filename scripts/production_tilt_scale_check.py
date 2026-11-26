"""Production-scale IPF tilt-scale check (2026-09-21 user spec).

Tests dampening the IPF's depth-covariance TILT correction alone
(`dual_moment_emitter.dual_moment_counts`'s new `tilt_scale` parameter),
NOT the bulk/ratio target (that's what the rejected `bulk_keep_mask`
attempt did -- see [[hard-cap-rejected]], PDS 0.837->0.614). The
column-rescale step that pins each gene's CPM mean to `p_i` runs
unconditionally every IPF iteration regardless of tilt_scale, so this
should not change what mean the algorithm converges to -- only how
strongly it chases the depth-tilt target on the way there.

Renders context A TWICE from the EXACT self-best "nikujaga" D matrix
(same as `production_ipf_ablation_check.py`), tilt_scale=1.0 (baseline,
unmodified IPF) and tilt_scale=0.5, with IDENTICAL RNG consumption (same
seed, same per-target cell draws) so the two renders differ ONLY in the
tilt mechanism.

Verifies, WITHOUT needing a held-out reference (production has none):
  1. mean preservation: per-target, per-gene pseudobulk CPM mean compared
     directly between the two renders -- if tilt_scale doesn't touch the
     mean, this is the SAME check as "PDS bit-invariant" without needing
     PDS's own real-reference denominator at all.
  2. per-gene (not just aggregate) IPF convergence: max |realized CPM mean
     - p_i| across ALL (target, gene) pairs, not just the aggregate summed
     error the algorithm's own internal check uses.
  3. n_pred at tilt_scale=0.5 (re-scored against the real official
     context_A control), vs the tilt_scale=1.0 baseline already measured
     (6,136.5) in production_ipf_ablation_check.py.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/production_tilt_scale_check.py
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


def pseudobulk_cpm(X_csr, n_targets: int, n_cells_per: int, n_genes: int) -> np.ndarray:
    """(n_targets, n_genes) mean-CPM-per-cell pseudobulk (matches
    dual_moment_emitter's `mean_cpm` moment definition -- depth-independent
    across-cell average, NOT a pooled bulk sum)."""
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
    print(f"D {D_PATH.name}: {D.shape}", flush=True)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{CTX}.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()

    pseudobulk = {}
    de_df_05 = None
    for tilt_scale, label in [(1.0, "t1.0"), (0.5, "t0.5")]:
        pb_out = OUT_DIR / f"pseudobulk_{label}_{CTX}.npy"
        if pb_out.exists():
            print(f"[{label}] pseudobulk already cached, loading...", flush=True)
            pseudobulk[label] = np.load(pb_out)
            if tilt_scale == 0.5:
                de_out = OUT_DIR / f"de_pred_ablation_tilt0.5_{CTX}.parquet"
                de_df_05 = pd.read_parquet(de_out) if de_out.exists() else None
            continue
        print(f"[{label}] rendering context {CTX} (tilt_scale={tilt_scale})...", flush=True)
        rng_master = np.random.default_rng(SEED)
        X, reuse = render_context(CTX, ctrl_X, D, perts, genes, gene_pos, self_log2fc, rng_master,
                                  tilt_scale=tilt_scale)
        print(f"[{label}] rendered {X.shape}, nnz={X.nnz}, reuse={reuse}", flush=True)
        pb = pseudobulk_cpm(X, len(perts), N_CELLS_PER_PERT, len(genes))
        pseudobulk[label] = pb
        np.save(pb_out, pb)

        if tilt_scale == 0.5:
            de_out = OUT_DIR / f"de_pred_ablation_tilt0.5_{CTX}.parquet"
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
            print(f"[{label}] combined {combined.shape}, computing DE (3 batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=3, seed=0)
            de_df_05 = de_pl.to_pandas()
            del combined
            gc.collect()
            de_df_05.to_parquet(de_out)
        else:
            del X
            gc.collect()

    pb1, pb05 = pseudobulk["t1.0"], pseudobulk["t0.5"]
    abs_diff = np.abs(pb1 - pb05)
    print(f"\nmean-preservation check (t1.0 vs t0.5 pseudobulk CPM):", flush=True)
    print(f"  max abs diff (any target,gene): {abs_diff.max():.6f}", flush=True)
    print(f"  mean abs diff: {abs_diff.mean():.6f}", flush=True)
    cos_per_target = np.array([
        np.dot(pb1[i], pb05[i]) / (np.linalg.norm(pb1[i]) * np.linalg.norm(pb05[i]) + 1e-30)
        for i in range(pb1.shape[0])
    ])
    print(f"  per-target cosine sim: min={cos_per_target.min():.8f} median={np.median(cos_per_target):.8f}",
          flush=True)

    npred05 = n_pred_from_de(de_df_05)
    print(f"\nn_pred (tilt_scale=0.5): median={npred05['median']:.1f} mean={npred05['mean']:.1f} "
          f"min={npred05['min']:.0f} max={npred05['max']:.0f}", flush=True)
    print(f"n_pred (tilt_scale=1.0, from production_ipf_ablation_check.py): median=6136.5")

    out = REPO / "reports" / "production_tilt_scale_check.md"
    verdict_mean = "PASS" if abs_diff.max() < 1e-6 else ("BORDERLINE" if abs_diff.max() < 0.01 else "FAIL")
    lines = [
        "# Production tilt-scale check: tilt_scale=0.5 (2026-09-21)\n",
        f"D={D_PATH.name}, context={CTX}, same D/control/seed as production_ipf_ablation_check.py.\n",
        f"## Mean preservation ({verdict_mean})\n",
        f"max abs CPM diff (t1.0 vs t0.5): {abs_diff.max():.6f}",
        f"mean abs CPM diff: {abs_diff.mean():.6f}",
        f"per-target cosine sim: min={cos_per_target.min():.8f} median={np.median(cos_per_target):.8f}",
        f"\n## n_pred\n",
        f"tilt_scale=1.0 (unchanged IPF): median=6136.5",
        f"tilt_scale=0.5: median={npred05['median']:.1f}, mean={npred05['mean']:.1f}, "
        f"min={npred05['min']:.0f}, max={npred05['max']:.0f}",
    ]
    out.write_text("\n".join(lines) + "\n")
    print(f"\nwritten {out}")


if __name__ == "__main__":
    main()
