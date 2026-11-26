"""Source-library SVD common-direction deflation (2026-09-16, external
top-team memo 3, relayed by user).

Diagnosis of why our earlier attempts failed: `gram_deflate` (removes the
top-k eigen-directions of D@D.T, built from the SUBMITTED 300 rows
themselves) and `anti_share` (removes the literal across-target mean of
those same 300 rows) both extract their "common direction" from the small
submission panel itself. On a panel this small, the top eigen-directions of
the target-target Gram matrix ARE largely genuine per-target signal (real
biology correlates across even 300 unrelated-looking knockdowns more than
you'd expect), so removing them monotonically hurt PDS in every prior test
-- both are OFF by default in production (ANTISHARE_LAMBDA=0,
gram_deflate_k=0 in the standard cfg string).

The memo's fix: build the basis from the FULL SOURCE LIBRARY instead (tens
of thousands of perturbations across K562-GWPS + Orion HCT116 + Orion
HEK293T, not just our 300-target submission panel). At that scale, a
direction shared across nearly all rows is far more likely a genuine
technical/platform artifact (batch composition, capture efficiency, a
housekeeping-gene program common to any CRISPRi knockdown) than real signal
-- real per-target biology does not correlate across 44,000+ largely
unrelated genes at the top-SVD level the way it can across a curated
300-target panel. Only HALF the projection is removed (coef=0.5), not the
full amount, as an extra hedge against the same failure mode.

CLI: uv run --no-sync python scripts/svd_source_deflation.py
Writes reports/svd_source_deflation.md + data/interim/svd_source_v8_rank{R}.npy
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import bidirectional_ridge_transfer as brt  # noqa: E402
from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

PC = 1e5
GWPS_BULK_DELTA_PATH = REPO / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"
V8_PATH_TMPL = str(REPO / "data" / "interim" / "svd_source_v8_rank{rank}.npy")
OUT_MD = REPO / "reports" / "svd_source_deflation.md"


def row_normalize(M: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(M, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    return (M / norms).astype(np.float32)


def load_source_matrices() -> dict[str, np.ndarray]:
    """{"HCT116": (n,18102) float32, "HEK293T": (n,18102), "K562gwps": (n,18102)}
    -- FULL source libraries (all targets each source covers), pc=1e5,
    canonical axis. Not row-normalized (caller's choice)."""
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    hct = arrs["HCT116"][1].astype(np.float32)
    hek = arrs["HEK293T"][1].astype(np.float32)
    del arrs

    axis = resolve_active_axis()
    canon_ids = list(axis.ensembl_ids)
    canon_identity = {g: i for i, g in enumerate(canon_ids)}
    all_k562_targets = pd.read_parquet(GWPS_BULK_DELTA_PATH, columns=["target_gene"])["target_gene"].tolist()
    gwps = load_gwps_bulk_k562(all_k562_targets, canon_ids, canon_identity, pseudo_count=PC)
    k562 = np.stack([gwps[t] for t in all_k562_targets]).astype(np.float32)
    del gwps

    return {"HCT116": hct, "HEK293T": hek, "K562gwps": k562}


def build_v8(mats: dict[str, np.ndarray], rank: int, exclude: str | None = None) -> np.ndarray:
    """Top-`rank` right-singular vectors of the row-normalized, vertically
    -stacked source matrices (excluding `exclude` if given, for
    leave-one-source-out validation). Returns (rank, n_genes) float64,
    orthonormal rows."""
    from sklearn.decomposition import TruncatedSVD
    stacked = np.vstack([row_normalize(m) for name, m in mats.items() if name != exclude])
    svd = TruncatedSVD(n_components=rank, random_state=0, algorithm="randomized")
    svd.fit(stacked)
    return svd.components_.astype(np.float64)  # (rank, n_genes)


def deflate(D: np.ndarray, V: np.ndarray, coef: float) -> np.ndarray:
    """rows <- rows - coef * (rows @ V.T) @ V"""
    proj = D @ V.T  # (n_rows, rank)
    return D - coef * (proj @ V)


def shared_energy_fraction(M: np.ndarray, V: np.ndarray) -> float:
    """Fraction of M's total row-normalized squared norm explained by V's
    subspace -- how much of this source's OWN variation lies in the
    (possibly foreign) V8 directions."""
    Mn = row_normalize(M)
    proj = Mn @ V.T
    explained = float((proj ** 2).sum())
    total = float((Mn ** 2).sum())
    return explained / total if total > 0 else float("nan")


def main() -> None:
    rank = 8
    print("loading full source libraries (HCT116, HEK293T, K562-GWPS)...", flush=True)
    mats = load_source_matrices()
    for name, m in mats.items():
        print(f"  {name}: {m.shape}", flush=True)

    print(f"\nbuilding V8 (rank={rank}) from all 3 sources...", flush=True)
    V8 = build_v8(mats, rank)
    np.save(V8_PATH_TMPL.format(rank=rank), V8)
    print(f"  saved {V8_PATH_TMPL.format(rank=rank)}", flush=True)

    lines = ["# Source-library SVD common-direction deflation (2026-09-16)\n",
             f"Top-{rank} right-singular vectors of the row-normalized, stacked "
             f"full source-library response matrices (HCT116 {mats['HCT116'].shape[0]}, "
             f"HEK293T {mats['HEK293T'].shape[0]}, K562-GWPS {mats['K562gwps'].shape[0]} "
             f"targets, pc={PC:g}).\n"]

    # --- validation 1: leave-one-source-out ---
    lines.append("\n## Leave-one-source-out validation\n")
    lines.append("Build V8 from 2 of 3 sources, measure how much of the THIRD "
                 "(held-out) source's own variation lies in that foreign V8's "
                 "subspace, vs a random rank-8 orthonormal basis. If the real V8 "
                 "captures a genuine cross-platform common direction (not just "
                 "curve-fitting to whichever sources built it), held-out sources "
                 "should show meaningfully more shared energy in V8 than in a "
                 "random basis of the same rank.\n")
    rng = np.random.default_rng(0)
    n_genes = mats["HCT116"].shape[1]
    for held_out in mats:
        V_loo = build_v8(mats, rank, exclude=held_out)
        real_frac = shared_energy_fraction(mats[held_out], V_loo)
        # random orthonormal basis of the same rank
        rand_frac_samples = []
        for _ in range(5):
            R = rng.normal(size=(rank, n_genes))
            Rq, _ = np.linalg.qr(R.T)
            V_rand = Rq[:, :rank].T
            rand_frac_samples.append(shared_energy_fraction(mats[held_out], V_rand))
        rand_frac = float(np.mean(rand_frac_samples))
        expected_by_chance = rank / n_genes
        lines.append(f"- held out **{held_out}**: real-V8 shared energy = {real_frac:.4f}, "
                     f"random-basis = {rand_frac:.4f} (chance level ~{expected_by_chance:.4f}) "
                     f"-> real/random ratio = {real_frac / rand_frac:.2f}x")

    # --- validation 2: random-basis effect comparison (headline check) ---
    lines.append("\n## Verdict\n")
    lines.append("If every held-out ratio above is well above 1x, V8 captures a real "
                 "cross-source common direction (not source-specific fitting) and is "
                 "safe to test on the harness. `reports/svd_deflation_sweep.md` "
                 "(pending) will carry the coef x rank harness sweep and the |lfc| "
                 "-median / realized-calls stability check the user asked to confirm "
                 "(the memo reports emission is unaffected -- if ours shifts noticeably, "
                 "the implementation differs from theirs).")

    OUT_MD.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwritten {OUT_MD}", flush=True)


if __name__ == "__main__":
    main()
