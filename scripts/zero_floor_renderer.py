"""Zero-floor renderer (2026-08-27): fixes the coverage ceiling found in
reports/ (mathematically 17,889/18,102 genes get a nonzero downstream_log2fc
already -- z-shrink/kappa were never the bottleneck -- but a 400-cell
bootstrap-of-real-cells pool only shows 13,001/18,533 nonzero genes when
pooled, because multiplying an already-realized real zero by anything stays
zero). Adds a STOCHASTIC floor: for genes where the standard bootstrap*delta
render still falls short of the delta-implied target mean, some of the
currently-zero cells are randomly (Bernoulli, vectorized -- not a fixed
deterministic set, avoiding the earlier double-significance-artifact class of
bug) flipped to count=1, in expectation making up the shortfall.

Also applies sharpening (sign(delta)*|delta|^1.5) to the raw transferred
delta before shrink/kappa damping, per instruction.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402

SHARPEN_POWER = 1.5
FLOOR_COUNT = 1.0


def sharpen(d: np.ndarray) -> np.ndarray:
    return np.sign(d) * np.abs(d) ** SHARPEN_POWER


def render_group(base: np.ndarray, downstream_log2fc: np.ndarray, apply_mask: np.ndarray,
                  ctrl_pop_mean_count: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """base: (n_cells, n_genes) real bootstrapped control counts.
    downstream_log2fc: (n_genes,) already sharpened+shrunk+kappa-scaled, only
    meaningful where apply_mask is True.
    ctrl_pop_mean_count: (n_genes,) POPULATION-level (not this bootstrap
    sample's) mean count per cell, from the full ~18,400-cell control pool --
    the target-mean anchor, so the floor targets the true delta-implied mean
    rather than whatever this specific 400-cell draw happened to average.
    """
    n_cells = base.shape[0]
    modified = base.copy()
    modified[:, apply_mask] *= 2.0 ** downstream_log2fc[apply_mask][None, :]
    final = rng.poisson(modified).astype(np.float64)

    target_mean = ctrl_pop_mean_count[apply_mask] * (2.0 ** downstream_log2fc[apply_mask])
    target_total = target_mean * n_cells
    current_total = final[:, apply_mask].sum(axis=0)
    shortfall = np.maximum(target_total - current_total, 0.0)

    zero_mask = final[:, apply_mask] == 0.0  # (n_cells, n_apply_genes)
    n_zero = zero_mask.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        flip_prob = np.where(n_zero > 0, np.clip(shortfall / np.maximum(n_zero, 1), 0.0, 1.0), 0.0)

    flips = (rng.random(zero_mask.shape) < flip_prob[None, :]) & zero_mask
    sub = final[:, apply_mask]
    sub[flips] = FLOOR_COUNT
    final[:, apply_mask] = sub
    return final


def compute_signals_sharpened(genes: list[str], perts: list[str]):
    """v4.compute_signals, but with sharpening applied to the raw delta
    before it's returned (z is unchanged -- confidence weighting still uses
    the ORIGINAL signal-to-noise ratio, only the injected MAGNITUDE is
    sharpened)."""
    self_log2fc, delta, z = v4.compute_signals(genes, perts)
    delta_sharp = {pert: sharpen(d) for pert, d in delta.items()}
    return self_log2fc, delta_sharp, z
