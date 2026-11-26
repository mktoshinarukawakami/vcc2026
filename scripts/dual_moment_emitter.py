"""Dual-moment IPF emitter (2026-09-15), ported from the public kaipengm2
repo (https://github.com/kaipengm2/Virtual-Cell-Challenge-2026, LB #82,
0.1545618019) per user instruction: "read the repo code directly and copy
the implementation" rather than re-deriving it -- the mass-concentration
emitter experiment (2026-09-14, REJECTED, see
scripts/mass_concentration_emitter.py) crashed NMAE (-0.31) precisely
because it redistributed per-cell mass with no real SECOND MOMENT to aim
for, just an arbitrary frac/push knob. This emitter fixes that: it matches
TWO real moments simultaneously via iterative proportional fitting (IPF),
so there is no free "how much to concentrate" parameter to get wrong.

`dual_moment_counts`, `repair_bulk_totals`, `seed_for` below are PORTED
VERBATIM from kaipengm2/model.py (MIT-licensed) -- self-contained,
general-purpose numeric routines with no dependency on their data-loading
code. Only the caller-side pieces (control_template, desired_profile) are
adapted to our data structures; see each docstring for what changed and why.

Where the two target moments come from (user's question 1): NOT from
external reference/source data -- from the REAL CONTROL CELLS in the
render context itself (`real.h5ad`'s non-targeting cells here; the
official context_A/B/C.h5ad controls in production). `mean_cpm` (the
"probability" moment) is the simple across-cell average of each cell's own
CPM-normalized profile -- depth-independent. `bulk_cpm` (the "bulk_probability"
moment) is the pooled-raw-count composition across the SAME cells --
depth-WEIGHTED, since a higher-depth cell contributes proportionally more
raw mass to a pooled sum than to a per-cell average. Their ratio
(`bulk/mean`) is exactly the real, per-gene "does this gene's expression
scale with a cell's total depth" signal that the IPF's tilt step targets --
a measured quantity, not a heuristic. Both are then perturbed by our
EXISTING D-matrix row (ENGINE ONLY: D itself is completely unchanged from
the production recipe) to get the target's desired profiles.

Deviation from the repo (documented, not hidden): kaipengm2 compute the
bulk-space desired profile from an INDEPENDENTLY fused bulk_delta-space
effect (their sources give them two independent effect estimates, log2fc
and bulk_delta). We only have one delta (D, log2fc space, the whole point
of ENGINE ONLY). So the bulk-space desired profile here is built by
applying the SAME D multiplicatively to the bulk_cpm baseline instead of
the mean_cpm baseline (`bulk_p * 2**D` vs `mean_p * 2**D`) -- same fold
-change assumption applied to two different baselines, rather than a
second independently-estimated fold-change. This is the one place this
implementation is NOT a literal port; everything else (the IPF itself, the
integer repair) is copied as-is.
"""
from __future__ import annotations

import hashlib

import numpy as np
import scipy.sparse as sp


# ============================================================
# Ported verbatim from kaipengm2/model.py (MIT license).
# ============================================================

def seed_for(target: str, seed: int) -> int:
    return (int.from_bytes(hashlib.sha256(target.encode()).digest()[:4], "little") + seed) % 2**32


def repair_bulk_totals(integer, expected):
    expected = np.asarray(expected, dtype=np.float64)
    if integer.shape != expected.shape or integer.ndim != 2:
        raise ValueError("Count and expectation axes differ")
    if not np.isfinite(expected).all() or (expected < 0).any() or (integer < 0).any():
        raise ValueError("Invalid count expectations")
    row_totals = integer.sum(axis=1, dtype=np.int64)
    columns = expected.sum(axis=0)
    target = np.floor(columns).astype(np.int64)
    remaining = int(row_totals.sum() - target.sum())
    if remaining < 0 or remaining > len(target):
        raise ValueError("Expected and integer grand totals differ")
    if remaining:
        chosen = np.argsort(columns - target, kind="stable")[-remaining:]
        target[chosen] += 1
    difference = integer.sum(axis=0, dtype=np.int64) - target
    capacity = np.zeros(len(integer), dtype=np.int64)
    for gene in np.flatnonzero(difference > 0):
        excess = int(difference[gene])
        rounded_up = integer[:, gene] - np.floor(expected[:, gene]).astype(np.int64)
        rows = np.flatnonzero(rounded_up > 0)
        if rounded_up[rows].sum() < excess:
            raise ValueError("Initial rounding fell below its integer floor")
        rows = rows[np.argsort(-(integer[rows, gene] - expected[rows, gene]), kind="stable")]
        if excess <= len(rows):
            selected = rows[:excess]
            integer[selected, gene] -= 1
            capacity[selected] += 1
        else:
            for row in rows:
                take = min(excess, int(rounded_up[row]))
                integer[row, gene] -= take
                capacity[row] += take
                excess -= take
                if not excess:
                    break
    deficit_genes = np.flatnonzero(difference < 0)
    deficit_genes = deficit_genes[np.argsort(difference[deficit_genes], kind="stable")]
    for gene in deficit_genes:
        deficit = int(-difference[gene])
        while deficit:
            rows = np.flatnonzero(capacity > 0)
            if not len(rows):
                raise AssertionError("Column repair exhausted row capacity")
            take = min(deficit, len(rows))
            score = expected[rows, gene] - integer[rows, gene]
            selected = rows[np.argsort(-score, kind="stable")[:take]]
            integer[selected, gene] += 1
            capacity[selected] -= 1
            deficit -= take
    if capacity.any() or (integer < 0).any():
        raise AssertionError("Column repair lost counts")
    if not np.array_equal(integer.sum(axis=1, dtype=np.int64), row_totals):
        raise AssertionError("Column repair changed a cell depth")
    if not np.array_equal(integer.sum(axis=0, dtype=np.int64), target):
        raise AssertionError("Column repair failed its bulk totals")
    return integer


def dual_moment_counts(template, probability, bulk_probability, *, depths, seed, iterations=100, tolerance=0.0002,
                       tilt_scale=1.0, floor_coef=0.001):
    template = np.asarray(template)
    probability = np.asarray(probability)
    bulk_probability = np.asarray(bulk_probability)
    raw_depths = np.asarray(depths)
    if template.ndim != 2 or not all(template.shape):
        raise ValueError("Template must be a nonempty cell-by-gene matrix")
    if probability.shape != (template.shape[1],) or bulk_probability.shape != probability.shape:
        raise ValueError("Moment gene axes differ from the template")
    for value in [template, probability, bulk_probability, raw_depths]:
        if not np.isfinite(value).all() or (value < 0).any():
            raise ValueError("Inputs must be finite and nonnegative")
    if (
        (raw_depths != np.floor(raw_depths)).any()
        or (raw_depths < 1).any()
        or (raw_depths > 1000000).any()
    ):
        raise ValueError("Depths must be integers in [1, 1000000]")
    if (template.sum(axis=1) <= 0).any():
        raise ValueError("Template rows must have positive mass")
    if not np.isclose(probability.sum(), 1, rtol=0, atol=1e-08) or not np.isclose(
        bulk_probability.sum(), 1, rtol=0, atol=1e-08
    ):
        raise ValueError("Moment probabilities must sum to one")
    if (
        type(iterations) is not int
        or iterations < 1
        or (not np.isfinite(tolerance))
        or (tolerance <= 0)
    ):
        raise ValueError("Invalid fitting iterations or tolerance")
    x = np.asarray(template, dtype=np.float64).copy()
    p = np.asarray(probability, dtype=np.float64)
    bulk = np.asarray(bulk_probability, dtype=np.float64)
    depths = np.broadcast_to(np.asarray(depths, dtype=np.int64), (len(x),))
    if (depths <= 0).any() or (p < 0).any() or (bulk < 0).any():
        raise ValueError("Invalid moment constraints")
    z = depths / depths.mean()
    desired = len(x) * p
    requested_bulk = bulk.copy()
    lower = (z.min() + 0.01 * (1 - z.min())) * p
    upper = (z.max() - 0.01 * (z.max() - 1)) * p
    lo, hi = (0.0, 1.0)
    if np.ptp(depths) == 0:
        bulk = p.copy()
    else:
        for _ in range(1024):
            if np.clip(bulk * hi, lower, upper).sum() >= 1:
                break
            hi *= 2
            if not np.isfinite(hi):
                raise ValueError("Bulk support cannot satisfy the feasible moment bounds")
        else:
            raise ValueError("Cannot bracket the bulk projection")
    for _ in range(70):
        mid = (lo + hi) / 2
        if np.clip(bulk * mid, lower, upper).sum() < 1:
            lo = mid
        else:
            hi = mid
    bulk = np.clip(bulk * ((lo + hi) / 2), lower, upper)
    projection_error = float(np.abs(bulk - requested_bulk).sum())
    if projection_error > 0.03:
        raise ValueError(f"Requested bulk projection too large: {projection_error}")
    ratio = np.divide(bulk, p, out=np.ones_like(p), where=p > 0)
    x /= np.maximum(x.sum(axis=1, keepdims=True), 1e-30)
    missing = (x.sum(axis=0) == 0) & (desired > 0)
    x[:, missing] = p[missing]
    # 2026-09-21 user spec: this floor is what guarantees no gene ever has
    # an exact structural zero across the whole cell population -- the
    # mechanism that lets IPF fill in low-CPM genes render_light's uniform
    # -multiplicative scaling structurally can't touch. Lowering floor_coef
    # weakens that floor (less per-cell mass mixed in from p toward every
    # cell uniformly), tightening the population's variance less
    # aggressively -- suspected primary driver of production's 62% calling
    # rate (dampening the depth-covariance TILT alone, tested separately,
    # left n_pred essentially unchanged: 6136.5 -> 6125.0 at tilt_scale=0.5,
    # see reports/production_tilt_scale_check.md).
    x = (1.0 - floor_coef) * x + floor_coef * p[None, :]
    for step in range(iterations):
        col = x.sum(axis=0)
        x *= np.divide(desired, col, out=np.zeros_like(col), where=col > 0)
        first = z @ x
        mean = np.divide(first, desired, out=np.ones_like(first), where=desired > 0)
        second = z * z @ x
        var = np.maximum(
            np.divide(second, desired, out=np.zeros_like(second), where=desired > 0) - mean * mean,
            0,
        )
        tilt = np.divide(ratio - mean, var, out=np.zeros_like(mean), where=var > 1e-12)
        lower_t = -0.95 / np.maximum(z.max() - mean, 1e-12)
        upper_t = 0.95 / np.maximum(mean - z.min(), 1e-12)
        tilt = np.clip(tilt, lower_t, upper_t)
        # 2026-09-21 user spec: dampen the depth-covariance correction
        # itself (tilt_scale<1), NOT the `ratio`/`bulk_probability` target
        # (that's what the rejected bulk_keep_mask attempt did, and it
        # broke PDS -- see [[hard-cap-rejected]]). The column-rescale step
        # just above (`x *= divide(desired, col, ...)`) is UNCONDITIONAL --
        # it runs every iteration regardless of tilt_scale, so damping the
        # tilt should not change what CPM-mean value the algorithm
        # converges to, only how fast/strongly it chases the depth-tilt
        # target on the way there.
        tilt = tilt_scale * tilt
        x *= 1 + tilt[None, :] * (z[:, None] - mean[None, :])
        x /= np.maximum(x.sum(axis=1, keepdims=True), 1e-30)
        if step % 5 == 4:
            cpm_error = float(np.abs(x.mean(axis=0) - p).sum())
            bulk_error = float(np.abs(z @ x / len(x) - bulk).sum())
            if max(cpm_error, bulk_error) < tolerance:
                break
    cpm_error = float(np.abs(x.mean(axis=0) - p).sum())
    bulk_error = float(np.abs(z @ x / len(x) - bulk).sum())
    if max(cpm_error, bulk_error) > 0.001:
        raise ValueError(f"Moment fitting failed: CPM {cpm_error}, bulk {bulk_error}")
    expected = x * depths[:, None]
    integer = np.floor(expected).astype(np.int32)
    fractions = expected - integer
    rng = np.random.default_rng(seed)
    for i in range(len(x)):
        residual = int(depths[i]) - int(integer[i].sum())
        if residual:
            cumulative = np.cumsum(fractions[i])
            cumulative *= residual / cumulative[-1]
            locations = np.searchsorted(
                cumulative, np.arange(residual) + rng.random(), side="right"
            )
            np.add.at(integer[i], locations, 1)
    integer = repair_bulk_totals(integer, expected)
    if (integer < 0).any() or not np.array_equal(integer.sum(axis=1), depths):
        raise AssertionError("Integer emission lost row depths")
    return integer


# ============================================================
# Adapted for our data structures.
# ============================================================

def control_moments_from_ntc(ntc_X: np.ndarray, cells: int, pool_k: int, seed: int):
    """Mirrors kaipengm2's `control_template` but reads OUR real.h5ad's NTC
    cell pool (n_ctrl, n_genes raw int counts) instead of an official
    context_{A,B,C}.h5ad. Returns (template, depths, mean_cpm_prob, bulk_prob):
      template : (cells, n_genes) pooled real per-cell probability rows
                 (pool_k real NTC cells averaged per output row, sorted by
                 depth before pooling -- same construction as the repo)
      depths   : (cells,) target per-cell integer depth (rounded mean of the
                 pool_k real cells' own library sizes)
      mean_cpm_prob : (n_genes,) across-cell mean of each cell's own
                 CPM-normalized profile, renormalized to sum 1 -- the
                 depth-INDEPENDENT moment ("probability" in the repo)
      bulk_prob     : (n_genes,) pooled raw-count composition across ALL NTC
                 cells, renormalized to sum 1 -- the depth-WEIGHTED moment
                 ("bulk_probability" in the repo)
    """
    raw = ntc_X.astype(np.float64)
    library = raw.sum(axis=1)
    if (library <= 0).any() or len(library) < cells * pool_k:
        raise ValueError("Need positive-depth NTC cells and >= cells*pool_k of them")
    mean = np.zeros(raw.shape[1])
    for left in range(0, len(library), 256):
        block = raw[left:left + 256] / library[left:left + 256, None]
        mean += block.sum(axis=0)
    mean /= len(library)
    bulk = raw.sum(axis=0)
    bulk = bulk / bulk.sum()
    selected = np.random.default_rng(seed).choice(len(library), cells * pool_k, replace=False)
    selected = selected[np.argsort(library[selected], kind="stable")]
    template = raw[selected] / library[selected, None]
    template = template.reshape(cells, pool_k, raw.shape[1]).mean(axis=1)
    depths = np.rint(library[selected].reshape(cells, pool_k).mean(axis=1)).astype(np.int64)
    depths = np.clip(depths, 1, 1_000_000)
    return template, depths, mean.astype(np.float64), bulk.astype(np.float64)


def desired_profile(control_p: np.ndarray, delta_row: np.ndarray, *, clip: float) -> np.ndarray:
    """Apply our EXISTING D-matrix row (log2fc, unchanged -- ENGINE ONLY) to a
    control baseline probability profile, renormalized to sum 1. Mirrors
    kaipengm2's `desired_mean` log2fc branch with amplitude=1 (D is already
    the final, fully-scaled production delta -- no extra amplitude knob)."""
    effect = np.clip(delta_row, -clip, clip)
    desired = control_p * np.exp2(effect)
    total = desired.sum()
    if total <= 0 or not np.isfinite(desired).all():
        raise ValueError("Invalid desired expression profile")
    return desired / total


def render_dual_moment(real, targets, genes, gene_pos, D, self_log2fc, seed, *, pool_k=4, iterations=100,
                       bulk_keep_mask=None, tilt_scale=1.0, floor_coef=0.001,
                       cpm_amplitude=1.0, pseudobulk_amplitude=1.0, D_pseudobulk=None):
    """Drop-in replacement for promoter_override_sweep.render_light's count
    -generation step, ENGINE ONLY (D unchanged). Returns an AnnData with the
    same (obs.target_gene, X int CSR) contract as render_light.

    `bulk_keep_mask` (2026-09-21 user spec, optional, (T, G) bool, None =
    original unmodified behaviour): a hard-cap mechanism that changes ONLY
    WHICH genes get the significance-inducing depth-covariance tilt,
    WITHOUT ever touching the group mean (`p_i`, below) -- the first
    hard-cap attempt zeroed D itself for non-kept genes, which changed p_i
    and dropped PDS 0.837->0.786 (confirmed: touching the group mean was
    the actual cause, not a coincidence). `p_i` (the per-gene across-cell
    CPM mean IPF is constrained to hit EXACTLY -- this is what pins PDS/MSE
    bit-invariant, per the original IPF-adoption harness) is now computed
    from `D` UNCHANGED for every gene, kept or not. Only `b_i` (the
    depth-weighted "bulk" moment that drives the IPF's dispersion tilt --
    the free variable, per the same IPF-adoption evidence that raised
    n_modelsig ~8x with PDS provably untouched) is overridden for non-kept
    genes to equal `p_i` (ratio~1, no tilt -- the per-cell arrangement for
    that gene collapses to a flat proportional shift, the least
    Wilcoxon-favourable arrangement for a fixed mean). Flagged risk (not yet
    resolved): if a gene's mean shift alone is large/tight enough relative
    to its NB dispersion, no per-cell arrangement can avoid significance at
    n=400 -- verify n_pred actually drops before trusting this mechanism.

    Unlike render_light's per-cell uniform-multiplicative delta scale
    (`cell_value *= 2**delta`, which can't move a 0-count cell), this emits
    counts directly from the IPF-fit probability matrix `x` -- a low-CPM
    gene's cells are no longer stuck at exactly 0 because `x` never has an
    exact structural zero (the `0.999*x + 0.001*p` floor mixed in before the
    IPF loop, ported verbatim above)."""
    n_cells_out = 400  # matches this harness's per-target cell count (see build_evaluation_bundle)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.int64)
    template, depths, mean_p, bulk_p = control_moments_from_ntc(ntc_X, n_cells_out, pool_k, seed)

    blocks = [sp.csr_matrix(ntc_X.astype(np.int32))]
    tcol = ["non-targeting"] * ntc_X.shape[0]
    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        if n == 0:
            continue
        gi = gene_pos.get(pert)
        d_row = D[i].copy()
        # 2026-09-24 user spec: common-response subtraction (anti_share),
        # applied to the PSEUDOBULK target only -- rejected before because
        # it hurt the DE metrics (which read mean-of-CPM), but now that the
        # two moments are decoupled, deflecting only D_pseudobulk leaves the
        # CPM-target d_row (hence the DE metrics) completely untouched.
        # D_pseudobulk=None (default) falls back to D itself, reproducing
        # prior behaviour exactly.
        d_row_pb = D_pseudobulk[i].copy() if D_pseudobulk is not None else d_row.copy()
        if gi is not None:
            # D's own self-cell is zeroed upstream (rpt.build_delta_matrix
            # convention) -- fill in the target's own knockdown magnitude
            # here, same self_log2fc estimate render_light uses, so the
            # self-gene gets the same fit-driven treatment as every other
            # called gene instead of no delta at all.
            d_row[gi] = self_log2fc.get(pert, 0.0)
            d_row_pb[gi] = self_log2fc.get(pert, 0.0)
        # 2026-09-21 user spec: independent CPM/pseudobulk amplitudes
        # (external-memo pattern, e.g. "CPM amplitude 1.2, pseudobulk
        # amplitude 0.375") -- previously BOTH moments used the same d_row
        # (implicitly amplitude=1 on the already-shrunk D), a single
        # compromise point between what MSE (reads pseudobulk, wants small
        # amplitude) and the DE metrics (read CPM, want large amplitude)
        # each separately want. Ratios here are relative to "today"
        # (amplitude=1.0 on each = exactly current behaviour, since D
        # already has shrink=0.6 baked in upstream) -- to match the memo's
        # OWN absolute values (e.g. pseudobulk=0.375), divide by today's
        # shrink (0.6): ratio = 0.375/0.6 = 0.625. clip_bound is
        # recomputed PER MOMENT from its own amplified row -- reusing the
        # shared d_row's clip_bound would silently cap whichever moment is
        # scaled UP at the smaller, un-amplified range.
        d_cpm = cpm_amplitude * d_row
        d_pb = pseudobulk_amplitude * d_row_pb
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        p_i = desired_profile(mean_p, d_cpm, clip=clip_cpm)
        b_i = desired_profile(bulk_p, d_pb, clip=clip_pb)
        if bulk_keep_mask is not None:
            keep_i = bulk_keep_mask[i]
            b_i = b_i.copy()
            b_i[~keep_i] = p_i[~keep_i]
            b_i = b_i / b_i.sum()
        # this target's own n differs from n_cells_out in general (harness
        # bundles use a fixed per-target n) -- use the actual n for depths/template rows
        t_n, t_d = (template, depths) if n == n_cells_out else control_moments_from_ntc(
            ntc_X, n, pool_k, seed_for(pert, seed))[:2]
        # 2026-09-24 user spec: tilt_scale may be a (T, G) per-target-per-gene
        # array (e.g. to selectively dampen ONLY newly-IPF-significant genes'
        # separation while leaving genes that were already significant
        # pre-IPF untouched) in addition to the original global scalar --
        # `dual_moment_counts`'s `tilt = tilt_scale * tilt` already broadcasts
        # either way, this just selects this target's own row.
        ts_i = tilt_scale[i] if isinstance(tilt_scale, np.ndarray) and tilt_scale.ndim == 2 else tilt_scale
        counts = dual_moment_counts(t_n, p_i, b_i, depths=t_d, seed=seed_for(pert, seed), iterations=iterations,
                                    tilt_scale=ts_i, floor_coef=floor_coef)
        blocks.append(sp.csr_matrix(counts.astype(np.int32)))
        tcol += [pert] * n
    X = sp.vstack(blocks, format="csr")
    import anndata as ad
    import pandas as pd
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tcol}), var=pd.DataFrame(index=genes))
