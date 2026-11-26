"""DE table computation, delegated to cell-eval2's `vcc2026` preset (CLAUDE.md contract).

Never reimplements Wilcoxon / BH here — parameters are read from the packaged
`vcc2026.yaml` preset so this module cannot silently drift from the competition's
scoring recipe.
"""

from __future__ import annotations

import gc

import anndata as ad
import numpy as np
import polars as pl
from cell_eval2.config import EvalConfig
from cell_eval2.de_compute import compute_de


def compute_de_vcc2026(
    adata: ad.AnnData,
    *,
    groupby: str,
    control: str = "non-targeting",
    input_type: str = "counts",
) -> pl.DataFrame:
    """Compute a DE table for one (dataset, cell_line, context, depth, seed) slice.

    `adata` must already be the exact cell subset for that slice (fixed depth,
    fixed n_cells) — this function does not subsample or downsample.
    """
    cfg = EvalConfig.from_preset("vcc2026")
    return compute_de(
        adata,
        backend=cfg.de.backend,
        groupby=groupby,
        reference=control,
        control_group=None,
        mean_calc=cfg.de.mean_calc,
        epsilon=cfg.de.epsilon,
        input_type=input_type,
        target_sum=cfg.target_sum,
        clip_value=cfg.de.clip_value,
        fdr_scope=cfg.de.fdr_scope,
        filter_gene_min_cpm_cell=cfg.filter.filter_gene_min_cpm_cell,
        threads=cfg.num_threads,
        replicate_col=cfg.de.replicate_col,
        device=cfg.device,
    )


def compute_de_vcc2026_batched(
    adata: ad.AnnData,
    *,
    groupby: str,
    control: str = "non-targeting",
    input_type: str = "counts",
    n_batches: int = 3,
    seed: int = 0,
) -> pl.DataFrame:
    """Same output as `compute_de_vcc2026`, computed in `n_batches` passes to
    cut pdex's peak transient allocation to roughly 1/n_batches (2026-09-18
    user spec, for judging RENDERING/call-count policies on the H1 harness
    line, whose real bundle is ~2x Jurkat/RPE1's and has intermittently hit
    the harness's background-memory-pressure reaper -- see
    reports/h1_harness_validation.md).

    Splits the TARGET set (not control cells -- every batch keeps the full
    control population, since the control-only >5 CPM gene gate and each
    perturbation's own DE only depend on that perturbation's cells + the
    full control set, CLAUDE.md's DE recipe steps 2-5) into `n_batches`
    roughly-equal chunks and concatenates the per-batch DE tables. This is
    NOT an approximation: every perturbation's log2FC/p-value/BH-adjustment
    depends only on its own cells and the (identical, full) control set in
    every batch, and BH correction is already applied per-perturbation
    independently (CLAUDE.md DE contract step 5) -- so batching by target
    cannot change any single perturbation's result, only the peak memory
    used to compute it. Not yet verified numerically identical to a single
    `compute_de_vcc2026` call on real data; do that check before relying on
    it for a real judgment.
    """
    targets = [t for t in adata.obs[groupby].unique() if t != control]
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(targets))
    batches = np.array_split(np.asarray(targets)[order], max(1, n_batches))
    control_mask = (adata.obs[groupby] == control).to_numpy()

    dfs = []
    for i, batch_targets in enumerate(batches):
        mask = control_mask | adata.obs[groupby].isin(set(batch_targets)).to_numpy()
        sub = adata[mask].copy()
        print(f"  compute_de_vcc2026_batched: batch {i + 1}/{len(batches)}, "
              f"{len(batch_targets)} targets, {sub.n_obs} cells", flush=True)
        dfs.append(compute_de_vcc2026(sub, groupby=groupby, control=control, input_type=input_type))
        del sub
        gc.collect()
    return pl.concat(dfs)
