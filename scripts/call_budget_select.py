"""REACH-recovery call-budget selector (2026-09-16 user spec).

Diagnosis: the dual-moment IPF emitter raised n_modelsig 8x (2,825->22,513
Jurkat) and real-LB confirmed FID crossed into the top-team range (0.478->
0.504) but REACH dropped hard (0.192->0.131) -- sign_acc_modelsig among the
newly-called genes is near chance (recorded before submitting), so many of
the new calls sit at low confidence and drag down REACH (defined as: sort
calls by confidence, find the deepest cutoff where cumulative sign-agreement
stays >=90%).

Fix tested here: before feeding D into the emitter, cut each target's
called-gene set down to a budget fraction (1/2, 1/3, 1/4) of its current
size, ranked by a selection criterion, with promoter-neighbour genes ALWAYS
force-kept regardless of budget (real, measured co-repression -- see
promoter_neighbour_override.py -- should never be the reason REACH drops).
Cut genes are zeroed in D, so the emitter treats them as unperturbed
(matches their natural template/depth-covariance variation only, no forced
shift) instead of manufacturing a nonzero-but-low-confidence call.

Two ranking criteria (per user):
  "magnitude": keep the largest |delta| entries.
  "agreement": keep entries where the most SOURCES agree in sign with each
    other (agreement_count = max cross-source same-sign group size among
    whichever of the 3 sources have a nonzero entry at that gene) -- ties
    broken by magnitude.
"""
from __future__ import annotations

import numpy as np


def source_agreement_row(sources_row: dict[str, np.ndarray], n_genes: int) -> np.ndarray:
    """{"orion_HCT116": vec, "orion_HEK293T": vec, "replogle_K562gwps": vec}
    (one target's row from each source, on the same local gene axis, zeros
    where a source doesn't cover that gene) -> (n_genes,) int agreement
    count: for each gene, the size of the larger same-sign group among the
    sources that have a nonzero value there (0 if no source covers it,
    1 if only one source covers it -- no agreement possible). `n_genes`
    is required explicitly so the target-has-zero-source-coverage edge
    case still returns a correctly-shaped all-zero array, not a 0-length
    one (which crashed downstream indexing)."""
    vecs = [v for v in sources_row.values() if v is not None]
    if not vecs:
        return np.zeros(n_genes, dtype=np.int64)
    pos = np.zeros(n_genes, dtype=np.int64)
    neg = np.zeros(n_genes, dtype=np.int64)
    for v in vecs:
        pos += (v > 0)
        neg += (v < 0)
    return np.maximum(pos, neg)


def select_call_budget(d_row: np.ndarray, frac: float, criterion: str, *,
                       agreement: np.ndarray | None = None,
                       must_keep: set[int] | None = None) -> np.ndarray:
    """Zero out all but the top `frac` fraction of d_row's currently-nonzero
    entries, ranked by `criterion` ("magnitude" | "agreement"), always
    keeping `must_keep` gene indices regardless of budget. frac>=1 is a
    no-op (returns d_row unchanged)."""
    if frac >= 1.0:
        return d_row
    called = np.flatnonzero(d_row != 0)
    if len(called) == 0:
        return d_row
    k = max(1, int(round(len(called) * frac)))
    if criterion == "magnitude":
        score = np.abs(d_row[called])
    elif criterion == "agreement":
        if agreement is None:
            raise ValueError("agreement criterion needs the agreement array")
        score = agreement[called].astype(np.float64) * 1000.0 + np.abs(d_row[called])
    else:
        raise ValueError(criterion)
    order = np.argsort(-score, kind="stable")
    keep = set(called[order[:k]].tolist())
    if must_keep:
        keep |= (must_keep & set(called.tolist()))
    out = np.zeros_like(d_row)
    keep_arr = np.array(sorted(keep), dtype=np.int64)
    if len(keep_arr):
        out[keep_arr] = d_row[keep_arr]
    return out
