"""Exact-moment bootstrap emitter (2026-09-25 user spec).

Root cause confirmed this session: the IPF emitter's iterative alternating
projection (dual_moment_emitter.dual_moment_counts) under-disperses
rendered cells (dispersion ratio ~0.569 vs ~1.06 pre-IPF,
reports/dispersion_ratio_ipf_check.md) -- a plausible common cause for both
the n_pred overcalling and the MSE regression. Amplitude tuning
(cpm_amplitude/pseudobulk_amplitude) worked around this and is now
concluded ([[moment-amplitude-search-concluded]]) -- this emitter instead
targets the dispersion problem directly.

Design: bootstrap REAL control cells (genuine NB/Poisson dispersion, no
synthetic reshaping), apply the target's delta, then a SINGLE closed-form
multiplicative tilt per gene (NOT IPF's iterative smoothing) that exactly
solves for the two moment targets (mean-of-CPM, pseudobulk) simultaneously:

  count[i, g] = c0[i, g] * (alpha[g] + beta[g] * z[i])

where c0 is the bootstrapped real baseline, z[i] = lib[i]/mean(lib) is each
cell's depth ratio (same z IPF's own tilt term uses), and (alpha[g],
beta[g]) are found by solving the 2x2 linear system that makes the
resulting per-cell CPM average hit the mean-of-CPM target exactly AND the
pooled (depth-weighted) composition hit the pseudobulk target exactly --
one-shot, no iteration. A cell with c0[i,g]=0 stays 0 (per user instruction
-- zero cells are not moved; this is the same structural limitation the
old pre-IPF renderer had, accepted here as the explicit tradeoff for
preserving real dispersion without iterative smoothing).

After the per-gene tilt, each cell's row total has drifted from its
original library size (many genes were adjusted independently) -- restored
by a single per-cell proportional rescale (same "restore library size"
step used throughout this codebase's renderers), THEN stochastic
rounding to integers. The row-restore is a SECOND, uncontrolled adjustment
that can reintroduce small residual moment error -- this is expected and
should show up (not be assumed away) in the verification checks below.

CLI (harness test): CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     uv run --no-sync python scripts/exact_moment_emitter.py
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from dual_moment_emitter import seed_for, repair_bulk_totals


def exact_moment_counts(c0: np.ndarray, lib: np.ndarray, P: np.ndarray, B: np.ndarray, *,
                        disp_shrink: float = 1.0, return_diag: bool = False):
    """c0: (N, G) bootstrapped real control counts. lib: (N,) per-cell
    library sizes (== c0.sum(1) as drawn). P, B: (G,) mean-of-CPM /
    pseudobulk targets, PROBABILITY units (sum to <=1 over the gene axis,
    same convention as dual_moment_emitter.desired_profile's output).

    `disp_shrink` (2026-09-26 user spec, dispersion-control dial): blends
    each bootstrapped cell's raw composition toward the group's own pooled
    mean profile BEFORE the moment solve -- 1.0 = full real dispersion
    (original bootstrap, unmodified), 0.0 = every cell in the group gets an
    identical composition (only depth differs). This directly targets the
    "n_pred plateaus because dispersion 1.4 is over-dispersed, losing
    detection power" hypothesis, independent of the moment-fit machinery
    below (the blend happens on c0, so alpha/beta are re-solved against
    whatever dispersion is left).

    Returns float counts (N, G) -- caller integer-emits via
    emit_integer_counts (row-preserving round + exact column/bulk repair,
    NOT a naive per-element stochastic round -- see that function's
    docstring for why). If return_diag, also returns a dict with
    'mult_negative_frac': the fraction of (cell, gene) entries where the
    unclipped alpha+beta*z multiplier was negative (before the max(.,0)
    clip) -- a high fraction here means the closed-form solve wants to
    remove mass IPF's iterative approach would have redistributed instead."""
    N = c0.shape[0]
    lib = np.maximum(lib, 1.0)
    if disp_shrink < 1.0:
        mean_profile = (c0 / lib[:, None]).mean(axis=0)  # (G,), pooled per-cell CPM shape
        c0 = disp_shrink * c0 + (1.0 - disp_shrink) * lib[:, None] * mean_profile[None, :]
    z = lib / lib.mean()
    inv_lib = 1.0 / lib
    S00 = (c0 * inv_lib[:, None]).sum(0)              # (G,)
    S01 = (c0 * (z * inv_lib)[:, None]).sum(0)
    S10 = c0.sum(0)
    S11 = (c0 * z[:, None]).sum(0)
    L = lib.sum()
    rhs1 = N * P
    rhs2 = L * B
    det = S00 * S11 - S01 * S10
    safe = np.abs(det) > 1e-12

    alpha = np.ones_like(P)
    beta = np.zeros_like(P)
    alpha[safe] = (rhs1[safe] * S11[safe] - rhs2[safe] * S01[safe]) / det[safe]
    beta[safe] = (S00[safe] * rhs2[safe] - S10[safe] * rhs1[safe]) / det[safe]

    mult_raw = alpha[None, :] + beta[None, :] * z[:, None]
    mult = np.maximum(mult_raw, 0.0)  # counts can't go negative
    c = c0 * mult

    if return_diag:
        diag = {"mult_negative_frac": float((mult_raw < 0).mean())}
        return c, diag
    return c


def emit_integer_counts(c: np.ndarray, seed: int) -> np.ndarray:
    """Integer emission mirroring dual_moment_emitter's IPF path EXACTLY
    (row-preserving cumulative stochastic rounding, then
    `repair_bulk_totals` to force exact column/bulk totals) instead of the
    prior per-element independent Bernoulli `stochastic_round` + a
    per-row multiplicative rescale-to-original-depth.

    2026-09-26 root-cause fix (user diagnosis): that prior pipeline was
    the likely cause of the "station hotel" PDS/MSE real-LB regression
    despite near-exact overall-profile cosine (>0.999) at both harness and
    production scale -- overall cosine is dominated by the control's own
    high-CPM genes and can't detect a broken SMALL delta (pseudobulk
    amplitude is only 0.2), and (a) independent per-element Bernoulli
    rounding does not preserve either row OR column totals at all, and
    (b) the row-rescale afterward is a per-row multiplicative correction
    that further perturbs the per-gene (column/bulk) composition the
    moment solve had gotten exactly right.

    Unlike `dual_moment_counts`, `c`'s own row sums (not an externally
    supplied `depths`) are used as the row-total target: the closed-form
    per-gene solve below has no per-row degree of freedom to pin row sums
    to a specific external depth exactly (that's what IPF's per-iteration
    row-renormalization gives it, and this emitter deliberately does NOT
    do row-by-row IPF), so forcing an external row target here would
    reintroduce exactly the rescale bug this function fixes. `c`'s natural
    row sums already track each cell's real bootstrapped depth closely
    (the moment solve only nudges composition, not fundamentally the
    total), so this keeps dispersion-preservation intact while removing
    the rescale entirely."""
    expected = np.asarray(c, dtype=np.float64)
    row_target = np.maximum(np.rint(expected.sum(axis=1)), 0).astype(np.int64)
    integer = np.floor(expected).astype(np.int64)
    fractions = expected - integer
    rng = np.random.default_rng(seed)
    for i in range(len(expected)):
        residual = int(row_target[i]) - int(integer[i].sum())
        if residual > 0:
            cumulative = np.cumsum(fractions[i])
            if cumulative[-1] <= 0:
                locations = rng.choice(len(fractions[i]), size=residual, replace=True)
            else:
                cumulative = cumulative * (residual / cumulative[-1])
                locations = np.searchsorted(cumulative, np.arange(residual) + rng.random(), side="right")
                locations = np.clip(locations, 0, len(fractions[i]) - 1)
            np.add.at(integer[i], locations, 1)
        elif residual < 0:
            nz = np.flatnonzero(integer[i] > 0)
            take = rng.choice(nz, size=min(-residual, len(nz)), replace=False) if len(nz) else np.empty(0, dtype=int)
            np.add.at(integer[i], take.astype(int), -1)
    integer = repair_bulk_totals(integer.astype(np.int64), expected)
    return integer.astype(np.int32)


def desired_profile(control_p: np.ndarray, delta_row: np.ndarray, *, clip: float) -> np.ndarray:
    effect = np.clip(delta_row, -clip, clip)
    desired = control_p * np.exp2(effect)
    total = desired.sum()
    if total <= 0 or not np.isfinite(desired).all():
        raise ValueError("Invalid desired expression profile")
    return desired / total


def render_exact_moment(real, targets, genes, gene_pos, D, self_log2fc, seed, *,
                        n_cells_out=400, cpm_amplitude=1.0, pseudobulk_amplitude=1.0,
                        disp_shrink=1.0, diag_collector=None):
    """Harness-scale renderer, mirrors dual_moment_emitter.render_dual_moment's
    contract (same obs.target_gene / int CSR output). `diag_collector`
    (optional list) receives one dict per target: {'target', 'mult_negative_frac'}."""
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.int64)
    n_ctrl = ntc_X.shape[0]
    lib_all = ntc_X.sum(axis=1).astype(np.float64)
    mean_p = (ntc_X / np.maximum(lib_all[:, None], 1)).mean(axis=0)
    mean_p = mean_p / mean_p.sum()
    bulk = ntc_X.sum(axis=0).astype(np.float64)
    bulk_p = bulk / bulk.sum()

    blocks = [sp.csr_matrix(ntc_X.astype(np.int32))]
    tcol = ["non-targeting"] * n_ctrl
    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        if n == 0:
            continue
        gi = gene_pos.get(pert)
        d_row = D[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(pert, 0.0)
        d_cpm = cpm_amplitude * d_row
        d_pb = pseudobulk_amplitude * d_row
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        P = desired_profile(mean_p, d_cpm, clip=clip_cpm)
        Bt = desired_profile(bulk_p, d_pb, clip=clip_pb)

        n_out = n if n != n_cells_out else n_cells_out
        rng = np.random.default_rng(seed_for(pert, seed))
        idx = rng.choice(n_ctrl, size=n_out, replace=True)  # bootstrap, WITH replacement
        c0 = ntc_X[idx].astype(np.float64)
        lib = lib_all[idx]

        c, diag = exact_moment_counts(c0, lib, P, Bt, disp_shrink=disp_shrink, return_diag=True)
        if diag_collector is not None:
            diag["target"] = pert
            diag_collector.append(diag)
        counts = emit_integer_counts(c, seed_for(pert, seed + 1))
        blocks.append(sp.csr_matrix(counts))
        tcol += [pert] * n_out

    X = sp.vstack(blocks, format="csr")
    import anndata as ad
    import pandas as pd
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tcol}), var=pd.DataFrame(index=genes))


def render_context_exact_moment(ctx, ctrl_X_sparse, D, perts, genes, gene_pos, self_log2fc, rng_master,
                                cpm_amplitude=1.0, pseudobulk_amplitude=1.0, cells_per_pert=400,
                                disp_shrink=1.0, diag_collector=None):
    """Production-scale renderer, mirrors build_v11_dualmoment_render.render_context's
    contract (same (ctx, ctrl_X_sparse, D, perts, genes, gene_pos, self_log2fc,
    rng_master) signature and RNG-consumption order -- one rng_master.integers()
    draw per target, contexts in caller-chosen order)."""
    ntc_dense = np.asarray(ctrl_X_sparse.todense(), dtype=np.int64)
    n_ctrl = ntc_dense.shape[0]
    lib_all = ntc_dense.sum(axis=1).astype(np.float64)
    mean_p = (ntc_dense / np.maximum(lib_all[:, None], 1)).mean(axis=0)
    mean_p = mean_p / mean_p.sum()
    bulk = ntc_dense.sum(axis=0).astype(np.float64)
    bulk_p = bulk / bulk.sum()
    cell_use = np.zeros(n_ctrl, dtype=np.int64)
    pieces = []

    for i, pert in enumerate(perts):
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        gi = gene_pos.get(pert)
        d_row = D[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(pert, 0.0)
        d_cpm = cpm_amplitude * d_row
        d_pb = pseudobulk_amplitude * d_row
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        P = desired_profile(mean_p, d_cpm, clip=clip_cpm)
        Bt = desired_profile(bulk_p, d_pb, clip=clip_pb)

        idx = rng.choice(n_ctrl, size=cells_per_pert, replace=True)  # bootstrap, WITH replacement
        cell_use[idx] += 1
        c0 = ntc_dense[idx].astype(np.float64)
        lib = lib_all[idx]

        c, diag = exact_moment_counts(c0, lib, P, Bt, disp_shrink=disp_shrink, return_diag=True)
        if diag_collector is not None:
            diag["target"] = pert
            diag_collector.append(diag)
        counts = emit_integer_counts(c, int(rng.integers(0, 2**31 - 1)))
        pieces.append(sp.csr_matrix(counts))
        if (i + 1) % 50 == 0:
            print(f"  [{ctx}] {i + 1}/{len(perts)}", flush=True)

    X = sp.vstack(pieces, format="csr")
    pieces.clear()
    reuse = {"n_ctrl": int(n_ctrl), "total_draws": int(cell_use.sum()),
             "cells_used_gt1x": int((cell_use > 1).sum()), "max_reuse": int(cell_use.max())}
    return X, reuse
