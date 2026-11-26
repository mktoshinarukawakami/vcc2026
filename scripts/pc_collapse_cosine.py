"""Measurement 1 (collapse diagnostic for the pc sweep): mean pairwise cosine
similarity among the 300 per-target profiles, as pseudo-count rises. If
shrinkage collapses every target toward the NTC shape, the 300 rows become
near-parallel, mean pairwise cosine -> 1, and PDS (perturbation
discrimination) dies.

Two spaces (both reported):
  delta : the v11 D_final matrix directly (log2FC space). Light -- 44MB npy.
  pdsbulk : ntc_bulk_cpm * 2**delta -> renormalise to CP50K -> log1p, the space
            cell-eval2's PDS actually reads. Needs the per-context NTC bulk
            (streamed from context_{X}.h5ad, summed on the fly -> only the
            (18533,) bulk vector held).

For pdsbulk we also report the cosine of the profile MINUS the control profile
(i.e. the perturbation direction in PDS space), which is the more direct PDS
analogue.

CLI:
  uv run --no-sync python scripts/pc_collapse_cosine.py delta
  uv run --no-sync python scripts/pc_collapse_cosine.py pdsbulk
  uv run --no-sync python scripts/pc_collapse_cosine.py both
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
INTERIM = REPO / "data" / "interim"
CTRL_DIR = REPO / "data" / "external" / "vcc_2026_controls"

# (label, tag) -- tag is the v11_D_final_{ctx}_<tag>.npy suffix
LADDER = [
    ("pc=0",    "equal_nostruct_shrink0.6_zramp_clip1"),
    ("pc=3e4",  "equal_nostruct_shrink0.6_zramp_clip1_pc30000"),
    ("pc=1e5",  "equal_nostruct_shrink0.6_zramp_clip1_pc100000"),
    ("pc=1e6",  "equal_nostruct_shrink0.6_zramp_clip1_pc1e+06"),
    ("pc=3e6",  "equal_nostruct_shrink0.6_zramp_clip1_pc3e+06"),
]
CONTEXTS = ["A", "B", "C"]


def mean_pairwise_cosine(M: np.ndarray) -> tuple[float, float]:
    """M is (n, g). Returns (mean, std) of the n*(n-1)/2 off-diagonal cosines."""
    n = M.shape[0]
    norm = np.linalg.norm(M, axis=1)
    keep = norm > 0
    M = M[keep] / norm[keep, None]
    G = M @ M.T
    iu = np.triu_indices(M.shape[0], k=1)
    v = G[iu]
    return float(v.mean()), float(v.std())


def ntc_bulk_streamed(ctx: str) -> np.ndarray:
    import h5py
    p = CTRL_DIR / f"context_{ctx}.h5ad"
    with h5py.File(p, "r") as f:
        X = f["X"]
        shape = tuple(X.attrs["shape"])
        indptr = X["indptr"][:]
        indices = X["indices"]
        data = X["data"]
        g = shape[1]
        bulk = np.zeros(g, dtype=np.float64)
        step = 2000
        for s in range(0, shape[0], step):
            e = min(s + step, shape[0])
            lo, hi = indptr[s], indptr[e]
            np.add.at(bulk, indices[lo:hi], data[lo:hi].astype(np.float64))
    return bulk


def run_delta() -> None:
    print("=== measurement 1: mean pairwise cosine, DELTA space (log2FC) ===")
    print(f"{'config':8s} {'ctx':4s} {'mean_cos':>9s} {'std':>7s} {'nz_genes':>9s} {'|d|_p99':>8s}")
    for label, tag in LADDER:
        for ctx in CONTEXTS:
            fp = INTERIM / f"v11_D_final_{ctx}_{tag}.npy"
            if not fp.exists():
                continue
            D = np.load(fp)  # (300, 18533) log2FC
            nz = int((np.abs(D).sum(0) > 0).sum())
            p99 = float(np.percentile(np.abs(D[D != 0]), 99))
            m, s = mean_pairwise_cosine(D)
            print(f"{label:8s} {ctx:4s} {m:9.4f} {s:7.4f} {nz:9d} {p99:8.4f}")
        print()


def run_pdsbulk() -> None:
    print("=== measurement 1: mean pairwise cosine, PDS-BULK space (CP50K + log1p) ===")
    print(f"{'config':8s} {'ctx':4s} {'cos(profile)':>13s} {'cos(profile-ctrl)':>18s}")
    for ctx in CONTEXTS:
        bulk = ntc_bulk_streamed(ctx)
        bulk_cpm = bulk / bulk.sum() * 1e6
        ctrl_prof = np.log1p(bulk / bulk.sum() * 5e4)
        for label, tag in LADDER:
            fp = INTERIM / f"v11_D_final_{ctx}_{tag}.npy"
            if not fp.exists():
                continue
            D = np.load(fp)
            pert = bulk_cpm[None, :] * (2.0 ** D)          # (300, g) cpm
            pert = pert / pert.sum(1, keepdims=True) * 5e4  # CP50K
            prof = np.log1p(pert)
            m1, _ = mean_pairwise_cosine(prof)
            m2, _ = mean_pairwise_cosine(prof - ctrl_prof[None, :])
            print(f"{label:8s} {ctx:4s} {m1:13.5f} {m2:18.5f}")
        print()


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "both"
    if mode in ("delta", "both"):
        run_delta()
    if mode in ("pdsbulk", "both"):
        run_pdsbulk()
