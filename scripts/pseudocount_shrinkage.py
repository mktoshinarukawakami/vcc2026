"""Absolute-pseudocount reference shrinkage (2026-09-06), per explicit user
instruction relaying a third external memo. Motivation: each source's
per-target reference pool is small (Orion HCT116/HEK293T median ~150 cells,
matching the memo's "155 to 204 cells" almost exactly -- confirmed via
`pb['n_cells'].describe()` before writing this), so a gene's pooled count is
noisy and log1p/CPM of it over-states real signal at low-CPM genes. The fix:
before computing a target's CPM profile, add a FIXED ABSOLUTE number of
"control-shaped" pseudo-counts to its raw pooled counts -- i.e. blend the
target's own (counts_t, total_t) toward the control's own CPM shape, with the
blend weight set by pseudo_count/(total_t+pseudo_count). This is standard
count-space Bayesian shrinkage with a control-centered Dirichlet-like prior of
mass `pseudo_count`.

Absolute (not depth-proportional) by explicit design per the source memo,
which reports depth-proportional pseudocounts made every configuration WORSE
in their own tests: a fixed absolute mass shrinks a SHALLOW pool
(small total_t) hard and a DEEP pool only a little, which is exactly the
asymmetric correction wanted when sources differ in depth (here: Orion
~150 cells/target vs K562-GWPS-bulk-reconstructed, a different regime
entirely -- see renderer_transfer_backbone_gwps.py's docstring for how that
source's counts are approximated).

Algebra (derived directly from raw counts, verified equivalent to operating
on CPM alone so this works even when only (cpm_t, total_t) are available and
not literal count vectors):
    counts_t_shrunk    = counts_t + pseudo_count * (ntc_cpm / 1e6)
    total_t_shrunk     = total_t + pseudo_count
    cpm_t_shrunk       = counts_t_shrunk / total_t_shrunk * 1e6
                       = (cpm_t * total_t + pseudo_count * ntc_cpm) / (total_t + pseudo_count)
As pseudo_count -> 0: recovers cpm_t exactly. As pseudo_count -> inf (or
total_t -> 0): cpm_t_shrunk -> ntc_cpm (full shrinkage to the null, log2FC ->
0) -- the intended behavior for a pool too small to trust.
"""
from __future__ import annotations

import numpy as np


def shrink_cpm_toward_control(cpm_t: np.ndarray, total_t: float, ntc_cpm: np.ndarray,
                               pseudo_count: float) -> np.ndarray:
    """Blend a target's CPM profile toward the control's CPM shape by an
    ABSOLUTE pseudo-count mass (not scaled by total_t). `total_t` is the
    target pool's own total (raw-count-scale) depth -- e.g. total_umi for a
    literal pseudobulk pool. pseudo_count<=0 is a no-op (returns cpm_t
    unchanged, byte-for-byte -- callers rely on this for a clean off switch)."""
    if pseudo_count <= 0:
        return cpm_t
    total_t = max(float(total_t), 1.0)
    return (cpm_t * total_t + pseudo_count * ntc_cpm) / (total_t + pseudo_count)
