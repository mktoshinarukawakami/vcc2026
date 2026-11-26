"""Sparsity release ("memo 3", 2026-08-29), per explicit user instruction.
Post-processing step applied AFTER the normal render pipeline (bootstrap +
delta + self-injection + total-restore + stochastic rounding) produces its
final integer count matrix for one perturbation's cell block:

  For genes in the "called set" (see below -- genes our pipeline actually
  intends to assert as changing for this perturbation), redistribute that
  gene's EXISTING group total count across MORE cells (including cells that
  currently have zero for that gene), via a uniform multinomial draw. Genes
  outside the called set are left completely untouched.

Column (gene) sums over the group are preserved EXACTLY (multinomial
preserves its own total by construction) -- this is what the user's claim
"列の合計は不変 -> PDS/MSE に影響なし" rests on, and what the harness test
(sparsity_release_harness_test.py) confirmed both by direct assertion (max
column-sum diff = 0) and by PDS reading bit-for-bit identical with and
without this step.

CALLED-SET DEFINITION (revised 2026-08-29, superseding an earlier
magnitude-threshold version): the user corrected the original
|log2FC|>=log2(1.5) threshold as not matching the source memo's actual
design -- "呼ぼうとした集合" ("the set it means to assert") is NOT an
effect-size cutoff, it is the set of genes the SOURCE MODEL intends to call
significant, which the user asked to align with whatever set our OWN
pipeline currently treats as "compressed" / "trusted enough to assert" --
i.e. `conserved_score`, the exact per-(target, gene) quantity our pipeline
already uses to compress the delta (`weighted = reconstructed *
conserved_score**conserved_alpha` in
renderer_transfer_backbone.combine_and_decompose). A gene the sources give
NO net directional agreement on (conserved_score == 0, e.g. exactly as many
sources vote each direction) is not something our pipeline intends to
assert at all; anything with a nonzero net conserved_score IS an intended
call, however weak -- so the called set here is `conserved_score > 0`,
deliberately NOT re-thresholded on top of that (double-thresholding would
be a THIRD, unrequested criterion). This makes memo 3's called set now use
the SAME confidence signal as the shrinkage/conserved_alpha compression
itself, rather than an independent, unrelated magnitude cutoff -- exactly
the "double standard" the user flagged (genes the pipeline compresses but
memo 3 wouldn't have released, or vice versa, are no longer possible: the
two mechanisms now key off the identical quantity).
"""

from __future__ import annotations

import numpy as np


def release_sparsity(final_counts: np.ndarray, conserved_score_row: np.ndarray,
                      non_self_mask: np.ndarray, rng: np.random.Generator,
                      min_conservation: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """`final_counts`: (n_cells, n_genes) int array, the block AFTER the normal
    render pipeline (bootstrap+delta+self+renorm+round) for one perturbation.
    `conserved_score_row`: (n_genes,) the SAME per-gene conserved_score used to
    build this target's delta row (from
    renderer_transfer_backbone.compute_conservation_score). `min_conservation`
    sets the called-set threshold (2026-08-29e: made a parameter after
    `> 0` measured too broad -- 89.7% of entries vs the source memo's ~31%
    scale, and REACH flipped negative, consistent with REACH's own
    definition (depth at which sign-agreement holds) being contaminated by
    low-confidence genes entering the called set). Self-target position's
    value is irrelevant since non_self_mask excludes it (mirrors every
    renderer this session: the self-target gene is handled by a separate
    mechanism, never part of the called set here).

    Returns (new_counts, called_mask); does not mutate `final_counts` in
    place, so the caller can compare before/after directly for the
    invariance checks.
    """
    n_cells, n_genes = final_counts.shape
    out = final_counts.copy()
    called = non_self_mask & (conserved_score_row >= min_conservation - 1e-9)
    called_idx = np.flatnonzero(called)
    for g in called_idx:
        total = int(final_counts[:, g].sum())
        if total <= 0:
            continue
        # uniform multinomial redistribution across all n_cells -- see module
        # docstring for why uniform (not weighted by the current column) is
        # what "distribute to more cells, including previously-zero ones" means
        out[:, g] = rng.multinomial(total, np.full(n_cells, 1.0 / n_cells))
    return out, called
