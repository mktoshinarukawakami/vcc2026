"""Resume a v11-topline build from the saved per-context D_final matrices --
render + write only, skipping the ~85-min z-ramp. Memory-safe: renders each
context to its own h5ad and streams the concatenation to disk
(anndata.experimental.concat_on_disk), so peak RSS is one context's CSR
(~13GB) rather than all three + the vstack COO intermediate (~40GB, which
OOM-killed the in-process build on this 25GB box on 2026-09-08).

The RNG is consumed exactly as build_vcc_submission_v11_topline.build_prediction
does -- one `rng_master.integers()` per (context, pert), contexts in A,B,C
order -- so the output h5ad is byte-identical to the crashed in-process run
(SEED fixed).

CLI:
  V11_TAG=equal_nostruct_shrink0.6_zramp_clip1_pc30000 \
    uv run --no-sync python scripts/build_v11_resume_render.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_vcc_submission_v7 import validate_submission  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from sparsity_release import release_sparsity  # noqa: E402

TAG = os.environ["V11_TAG"]
SEED = 111101
CELLS_PER_PERT = 400
RESAMPLE_FRAC = float(os.environ.get("V11_RESAMPLE_FRAC", "0"))
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / f"vcc_submission_v11_topline_{TAG}"


def render_context(ctx, ctrl_X, D, perts, genes, gene_pos, self_log2fc, rng_master, resample_frac):
    n_ctrl = ctrl_X.shape[0]
    ntc_bulk = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_bulk_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    cell_use = np.zeros(n_ctrl, dtype=np.int64)
    pieces = []

    for i, pert in enumerate(perts):
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.choice(n_ctrl, size=CELLS_PER_PERT, replace=False)
        cell_use[idx] += 1
        base = ctrl_X[idx].toarray().astype(np.float64)
        gi = gene_pos.get(pert)
        non_self = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self[gi] = False

        downstream = D[i]
        modified = base.copy()
        modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]
        if gi is not None:
            pcl = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
            pcl = np.clip(pcl, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** pcl)

        ot = base.sum(axis=1)
        nt = modified.sum(axis=1)
        modified *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
        final = stochastic_round(modified, rng)

        realized = final.sum(axis=0).astype(np.float64)
        realized_cpm = realized / max(realized.sum(), 1.0) * 1e6
        tgt_cpm = ntc_bulk_cpm.copy()
        tgt_cpm[non_self] *= 2.0 ** downstream[non_self]
        tgt_cpm = tgt_cpm / tgt_cpm.sum() * 1e6
        with np.errstate(divide="ignore", invalid="ignore"):
            corr = np.where(realized_cpm > 1e-9, tgt_cpm / realized_cpm, 1.0)
        corr = np.clip(corr, 0.2, 5.0)
        if gi is not None:
            corr[gi] = 1.0
        m2 = final.astype(np.float64) * corr[None, :]
        ot2, nt2 = final.sum(axis=1), m2.sum(axis=1)
        m2 *= np.where(nt2 > 0, ot2 / np.maximum(nt2, 1e-12), 1.0)[:, None]
        final = stochastic_round(m2, rng)

        if resample_frac > 0:
            row_scores = np.abs(downstream)
            if non_self.any():
                thresh = np.percentile(row_scores[non_self], 100 * (1 - resample_frac))
                final, _called = release_sparsity(final, row_scores, non_self, rng, min_conservation=thresh)

        pieces.append(sp.csr_matrix(final.astype(np.int32)))

    X = sp.vstack(pieces, format="csr")
    pieces.clear()
    gc.collect()
    reuse = {"n_ctrl": int(n_ctrl), "total_draws": int(cell_use.sum()),
             "cells_used_gt1x": int((cell_use > 1).sum()), "max_reuse": int(cell_use.max())}
    return X, reuse


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"{len(genes)} genes, {len(perts)} targets; tag={TAG}", flush=True)

    D_by_ctx = {}
    for c in ("A", "B", "C"):
        p = REPO_ROOT / "data" / "interim" / f"v11_D_final_{c}_{TAG}.npy"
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
    contexts_data = {}

    for ctx in ("A", "B", "C"):
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        contexts_data[ctx] = ctrl_X  # kept for validate_submission
        print(f"context {ctx}: rendering ({a.shape} controls)...", flush=True)
        X, reuse = render_context(ctx, ctrl_X, D_by_ctx[ctx], perts, genes, gene_pos,
                                  self_log2fc, rng_master, RESAMPLE_FRAC)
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
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path}  ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)

    print("\n=== validating ===", flush=True)
    pred = ad.read_h5ad(out_path)
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for pb in problems:
        print(" -", pb, flush=True)
    hard = [pb for pb in problems if not pb.startswith("[EXPECTED") and not pb.startswith("[CHECK")]
    print(("\nHARD VALIDATION FAILURES:" if hard else "\nAll hard validation checks PASSED"), flush=True)
    for pb in hard:
        print(" -", pb, flush=True)


if __name__ == "__main__":
    main()
