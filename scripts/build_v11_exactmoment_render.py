"""Production render using the exact-moment bootstrap emitter (2026-09-25),
single-variable change vs self-best "yakisoba" (CPM=0.6/pb=0.2, Overall
0.1362): D UNCHANGED (same v11_D_final_{A,B,C} as every other build this
week -- same vote weights, pc=1e5, promoter override), amplitudes
UNCHANGED (CPM=0.6/pb=0.2) -- ONLY the emitter changes, IPF ->
exact_moment_emitter's bootstrap + one-shot closed-form tilt.

Harness (reports/exact_moment_harness_check.md) and production-scale
(reports/exact_moment_production_check.md) verification both passed
cleanly on all 5 user-specified checks before this build.

CLI: uv run --no-sync python scripts/build_v11_exactmoment_render.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from exact_moment_emitter import render_context_exact_moment  # noqa: E402

TAG_IN = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
CELLS_PER_PERT = 400
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 0.6  # matches self-best "yakisoba" exactly (ratio 1.0)
PB_AMPLITUDE_RATIO = PB_AMPLITUDE_ABS / BASE_SHRINK
CPM_AMPLITUDE_RATIO = CPM_AMPLITUDE_ABS / BASE_SHRINK
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / f"vcc_submission_v11_topline_{TAG_IN}_exactmoment"


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"{len(genes)} genes, {len(perts)} targets; D tag(unchanged)={TAG_IN}", flush=True)
    print(f"pseudobulk_amplitude={PB_AMPLITUDE_ABS} (ratio {PB_AMPLITUDE_RATIO:.4f}), "
          f"cpm_amplitude={CPM_AMPLITUDE_ABS} (ratio {CPM_AMPLITUDE_RATIO:.4f}) -- matches yakisoba exactly",
          flush=True)

    D_by_ctx = {}
    for c in ("A", "B", "C"):
        p = REPO_ROOT / "data" / "interim" / f"v11_D_final_{c}_{TAG_IN}.npy"
        D_by_ctx[c] = np.load(p)
        print(f"  loaded {p.name}: {D_by_ctx[c].shape}  |D| p99={np.percentile(np.abs(D_by_ctx[c]), 99):.4f}",
              flush=True)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    var = pd.DataFrame(index=genes)
    tgt_col = [p for p in perts for _ in range(CELLS_PER_PERT)]
    rng_master = np.random.default_rng(SEED)
    part_paths, reuse_stats = [], {}

    for ctx in ("A", "B", "C"):
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        print(f"context {ctx}: rendering ({a.shape} controls)...", flush=True)
        X, reuse = render_context_exact_moment(ctx, ctrl_X, D_by_ctx[ctx], perts, genes, gene_pos, self_log2fc,
                                               rng_master, cpm_amplitude=CPM_AMPLITUDE_RATIO,
                                               pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                               cells_per_pert=CELLS_PER_PERT)
        reuse_stats[ctx] = reuse
        print(f"context {ctx} done. reuse: {reuse}  X={X.shape} nnz={X.nnz} "
              f"({X.data.nbytes / 1e9:.1f}GB data)", flush=True)
        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X.shape[0])])
        pp = OUT_ROOT / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X, a, ctrl_X
        gc.collect()
        print(f"  wrote {pp.name} ({pp.stat().st_size / 1e9:.1f}GB)", flush=True)

    out_path = OUT_ROOT / "prediction_v11_topline.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    if out_path.exists():
        out_path.unlink()
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path}  ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    print(f"\nreuse_stats: {reuse_stats}", flush=True)


if __name__ == "__main__":
    main()
