"""Mass-concentration emitter (2026-09-14, external top-team memo via user).

Diagnosis this answers: for a low-CPM gene (e.g. ~38 CPM -> under 1 count/cell
on average), MOST of the 400 rendered cells have exactly 0 counts for that
gene. Every render step in this pipeline (delta application, analytic-match
correction) is a per-cell UNIFORM MULTIPLICATIVE scale: `cell_value *= factor`.
0 * factor is always 0 -- no matter how large |delta| is, a cell that sampled
0 for this gene STAYS 0. So the group MEAN moves correctly (delta is
correctly reflected in the pseudobulk -> PDS/MSE are fine), but the SINGLE-
CELL RANK DISTRIBUTION barely moves: both groups are still "mostly zero,
tied", and a rank-sum test (what DE significance/FID/REACH/JAC read) can't
tell them apart. This is why n_pred (430-537) sits far below what a real
DE table calls, and it is NOT what "sigma injection" (spreading extra
variance uniformly across all cells, tried and rejected) fixes -- that keeps
every cell's rank roughly where it was.

Mechanism: emitter-only, delta-preserving. AFTER the normal render pipeline
(bootstrap + delta-scale + self-injection + renorm + analytic-match
correction) produces `final` (n_cells, n_genes) int counts for one
perturbation, redistribute EACH called gene's column total (its EXACT
existing sum -- untouched, so the column mean stays bit-exact) between two
cell buckets instead of leaving it spread across all n_cells as the pipeline
left it:

  hot bucket  = `frac` of the n_cells (by construction: whichever cells
                currently hold the LARGEST value for this gene -- ties
                broken by a per-draw random jitter)
  cold bucket = the remaining (1-frac) of the n_cells

  delta > 0 (up):   hot bucket's share of the column total ramps from `frac`
                     (its NEUTRAL, density-matched share -- no concentration
                     at all) up to 1.0 as `push` goes 0 -> 1:
                       hot_share = frac + push * (1 - frac)
                     -> hot cells spike above their neighbours -> the
                     group's upper tail visibly separates from control's
                     -> rank-sum picks it up as UP.
  delta < 0 (down):  hot bucket's share ramps from the SAME neutral `frac`
                     DOWN to 0.0 as `push` goes 0 -> 1:
                       hot_share = frac * (1 - push)
                     -> the previously-highest cells get crushed toward the
                     bucket floor while the mass shifts onto the rest ->
                     the group's upper tail visibly RECEDES relative to
                     control -> rank-sum picks it up as DOWN.
                  Both branches are anchored at the SAME neutral point
                  (hot_share == frac, i.e. no-op) at push=0 and diverge
                  symmetrically as push -> 1. ⚠️ 2026-09-15 CORRECTED: an
                  earlier version used `hot_share = push` (up) / `1 - push`
                  (down) directly, not anchored to `frac` -- for every push
                  in {0.2..0.8} and every frac in {0.03..0.20} tested,
                  `1-push` was still FAR ABOVE `frac`, so the "down" branch
                  was concentrating mass INTO the hot bucket (an upward
                  spike) instead of crushing it -- i.e. down-regulated genes
                  were getting the wrong-direction treatment in every run of
                  the first two sweep batches. Caught when f0.1_p0.2 (meant
                  to be gentler than f0.1_p0.4) came back with WORSE nmae
                  (-0.437 vs -0.105): lower push should give a milder,
                  neutral-point-anchored effect either way, and under the
                  old formula it instead pushed the (buggy) down-branch's
                  hot_share from 0.6 (at push=0.4) to 0.8 (at push=0.2) --
                  MORE aggressive, not less. All sweep rows using the old
                  formula are invalid for genes with delta<0 and were
                  discarded; see reports/emitter_sweep.md changelog.

Both buckets are filled via `rng.multinomial` over that bucket's cells,
weighted by (their own pre-redistribution value + 1) so cells that already
had more of this gene keep some of their relative standing (not pure noise) --
this is a design choice (not from the source memo, which we don't have
verbatim) and is exactly what the frac/push sweep + harness FID/JAC/PDS/MSE
checks below are for: confirm it does what the described mechanism claims to.

INVARIANT (must hold exactly, verified in
scripts/mass_concentration_invariant_check.py): sum over cells of the
returned column == sum over cells of the input column, for every touched
gene. This is what makes PDS/MSE untouched (they read the group mean/bulk
profile only); only DE significance (rank-based) should move.
"""
from __future__ import annotations

import numpy as np


def concentrate_mass(final: np.ndarray, delta_row: np.ndarray, called_mask: np.ndarray,
                     rng: np.random.Generator, frac: float, push: float) -> np.ndarray:
    """final: (n_cells, n_genes) int array, AFTER the normal render pipeline
    (bootstrap+delta+self+renorm+analytic-match+round) for one perturbation.
    delta_row: (n_genes,) this target's delta (log2FC) row -- sign decides
    which bucket gets the larger share; magnitude is not used (frac/push are
    the only intensity knobs, applied uniformly to every called gene).
    called_mask: (n_genes,) bool, which genes to touch (non-self AND whatever
    selection the caller wants -- e.g. all nonzero-delta genes, or a
    |delta|-thresholded subset mirroring resample_mix's convention).
    Returns a NEW int array; does not mutate `final`."""
    n_cells, n_genes = final.shape
    out = final.copy()
    k = max(1, min(n_cells - 1, round(frac * n_cells)))
    jitter = rng.uniform(0.0, 1e-6, size=n_cells)
    for g in np.flatnonzero(called_mask):
        col = final[:, g]
        total = int(col.sum())
        if total <= 0:
            continue
        d = delta_row[g]
        if d == 0:
            continue
        order = np.argsort(-(col.astype(np.float64) + jitter))
        hot_idx, cold_idx = order[:k], order[k:]
        hot_frac = len(hot_idx) / n_cells
        hot_share = (hot_frac + push * (1.0 - hot_frac)) if d > 0 else (hot_frac * (1.0 - push))
        hot_mass = int(round(hot_share * total))
        hot_mass = min(hot_mass, total)
        cold_mass = total - hot_mass

        w_hot = col[hot_idx].astype(np.float64) + 1.0
        w_cold = col[cold_idx].astype(np.float64) + 1.0
        new_hot = (rng.multinomial(hot_mass, w_hot / w_hot.sum())
                   if hot_mass > 0 else np.zeros(len(hot_idx), dtype=np.int64))
        new_cold = (rng.multinomial(cold_mass, w_cold / w_cold.sum())
                    if cold_mass > 0 else np.zeros(len(cold_idx), dtype=np.int64))
        out[hot_idx, g] = new_hot
        out[cold_idx, g] = new_cold
    return out
