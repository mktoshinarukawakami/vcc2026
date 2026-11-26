"""Bidirectional reduced-rank ridge transfer between Orion HCT116 and HEK293T
(2026-09-09 user instruction).

Idea (NOT "pick a better reference line"): each line's per-target delta carries
line-specific measurement noise. Learn a rank-r ridge map in BOTH directions on
the targets the two lines share (panel/held-out targets fully excluded from the
fit), then replace each line's panel row with a weighted blend of its own delta
and the other line's prediction of it. The blend averages away the
line-idiosyncratic component while keeping the shared biology.

    delta_HCT_panel  <- (1-w) * delta_HCT_panel + w * map_{HEK->HCT}(delta_HEK_panel)
    delta_HEK_panel  <- (1-w) * delta_HEK_panel + w * map_{HCT->HEK}(delta_HCT_panel)

Downstream confidence bins (donor-SVD, sign vote) recompute on the blended
deltas automatically -- callers feed the returned dicts into the normal pipeline
in place of the raw Orion sources.

Fit is in a shared K-dim PCA subspace of the stacked [HCT;HEK] training deltas
(K = k_proj, default 1024) so every RRR matrix is K x K -- avoids the 18102^2
coefficient matrix. rank <= k_proj.

Deltas are on the canonical 18102-gene axis (source_delta.load_source_delta
recipe). Memory-light: ONE pass over the 1.17GB orion pseudobulk, float32
delta arrays, no lingering parquet cache.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))


def load_orion_delta_arrays(pseudo_count: float = 0.0) -> dict[str, tuple[list[str], np.ndarray]]:
    """{"HCT116": (ids, D float32 (n,18102)), "HEK293T": (ids, D)}.
    delta recipe identical to source_delta.load_source_delta. Uses pyarrow's
    list_flatten -> one contiguous (n_rows, 18102) int32 array (~2.6GB, ~8GB
    read peak) instead of pandas' object-of-lists blow-up (~15GB)."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from pseudocount_shrinkage import shrink_cpm_toward_control

    tb = pq.read_table(REPO / "data" / "processed" / "orion" / "pseudobulk.parquet",
                       columns=["cell_line", "context", "target_gene", "total_umi", "kd_quality", "counts"])
    cl = tb.column("cell_line").to_numpy(zero_copy_only=False)
    ctx = tb.column("context").to_numpy(zero_copy_only=False)
    tg = tb.column("target_gene").to_numpy(zero_copy_only=False)
    umi = tb.column("total_umi").to_numpy(zero_copy_only=False).astype(np.float64)
    kq = tb.column("kd_quality").to_numpy(zero_copy_only=False)
    n = tb.num_rows
    flat = pc.cast(pc.list_flatten(tb.column("counts")), "int32")
    del tb
    counts = flat.to_numpy(zero_copy_only=False).reshape(n, -1)
    del flat
    g = counts.shape[1]

    out: dict[str, tuple[list[str], np.ndarray]] = {}
    for line in ("HCT116", "HEK293T"):
        base = (cl == line) & (ctx == "none")
        ntc_i = np.flatnonzero(base & (tg == "non-targeting"))[0]
        ntc_cpm = counts[ntc_i].astype(np.float64) / max(umi[ntc_i], 1) * 1e6
        sel = np.flatnonzero(base & (tg != "non-targeting") & np.isin(kq, ("pass", "fail")))
        ids = [str(tg[i]) for i in sel]
        mat = np.empty((len(sel), g), dtype=np.float32)
        for j, i in enumerate(sel):
            cpm_t = counts[i].astype(np.float64) / max(umi[i], 1) * 1e6
            cpm_t = shrink_cpm_toward_control(cpm_t, umi[i], ntc_cpm, pseudo_count)
            mat[j] = np.log2((cpm_t + 1e-9) / (ntc_cpm + 1e-9))
        out[line] = (ids, mat)
    del counts
    return out


def load_orion_self_log2fc(targets: list[str]) -> dict[str, float]:
    """self_log2fc per target = mean of clip(self_log2fc, -5, 2) over the target's
    pass/fail guide rows (matches transfer_hit_rate.compute_signals_ensembl /
    build_vcc_submission_v4). Metadata-only parquet read (~0.1s, no list columns).
    Missing targets -> global mean of resolved values (the exact upstream uses an
    iteration-order running mean; the difference only touches no-orion targets,
    whose delta is zero anyway and is w-invariant in the sweep)."""
    import pandas as pd
    meta = pd.read_parquet(REPO / "data" / "processed" / "orion" / "pseudobulk.parquet",
                           columns=["target_gene", "kd_quality", "self_log2fc"])
    pf = meta[(meta.kd_quality.isin(["pass", "fail"])) & (meta.target_gene != "non-targeting")]
    sl = pf.assign(s=np.clip(pf.self_log2fc, -5.0, 2.0)).groupby("target_gene")["s"].mean()
    fallback = float(sl.mean())
    return {t: float(sl.get(t, fallback)) for t in targets}


@dataclass
class RidgeMaps:
    Vk: np.ndarray            # (18102, k_eff) shared PCA basis
    W_h2k: np.ndarray         # (k_eff, k_eff) rank-r ridge map  HCT-space -> HEK-space
    W_k2h: np.ndarray         # (k_eff, k_eff) rank-r ridge map  HEK-space -> HCT-space
    lam: float
    rank: int
    n_common: int
    r2_h2k: float             # held-out fold R^2 (K-space)
    r2_k2h: float


def _rrr_ridge(A: np.ndarray, B: np.ndarray, rank: int, lam: float) -> np.ndarray:
    """Fit B ~ A W, W (k,k), ridge lam, then truncate to rank r along the fitted
    output singular subspace (reduced-rank regression). A,B: (n,k)."""
    k = A.shape[1]
    W_ols = np.linalg.solve(A.T @ A + lam * np.eye(k), A.T @ B)
    _, _, Vt = np.linalg.svd(A @ W_ols, full_matrices=False)
    r = min(rank, Vt.shape[0])
    return W_ols @ (Vt[:r].T @ Vt[:r])


def _fold_r2(A, B, rank, lam, seed=0) -> float:
    rng = np.random.default_rng(seed)
    te = (rng.permutation(len(A)) % 5) == 0
    W = _rrr_ridge(A[~te], B[~te], rank, lam)
    ss_res = float(((B[te] - A[te] @ W) ** 2).sum())
    ss_tot = float(((B[te] - B[~te].mean(0)) ** 2).sum())
    return 1.0 - ss_res / max(ss_tot, 1e-12)


def _cv_lambda(A, B, rank, seed=0) -> float:
    n, k = A.shape
    folds = np.random.default_rng(seed).permutation(n) % 5
    base = float(np.trace(A.T @ A) / k)
    best_lam, best_r2 = None, -np.inf
    for lam in (f * base for f in (1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0)):
        r2s = []
        for f in range(5):
            tr, te = folds != f, folds == f
            W = _rrr_ridge(A[tr], B[tr], rank, lam)
            r2s.append(1.0 - float(((B[te] - A[te] @ W) ** 2).sum())
                       / max(float(((B[te] - B[tr].mean(0)) ** 2).sum()), 1e-12))
        m = float(np.mean(r2s))
        if m > best_r2:
            best_lam, best_r2 = lam, m
    return best_lam


def project(D_hct: np.ndarray, D_hek: np.ndarray, *, k_proj: int = 512, seed: int = 0):
    """Shared K-dim PCA subspace of the stacked training deltas.
    Returns (Vk (18102,kk), Ah (n,kk), Bk (n,kk)).  Independent of rank/lambda --
    compute once, reuse across a rank/lambda sweep."""
    S = np.vstack([D_hct, D_hek]).astype(np.float32)
    kk = min(k_proj, min(S.shape) - 1)
    try:
        from sklearn.utils.extmath import randomized_svd
        _, _, Vt = randomized_svd(S, n_components=kk, n_oversamples=10, n_iter=3, random_state=seed)
    except Exception:
        _, _, Vt = np.linalg.svd(S, full_matrices=False)
        Vt = Vt[:kk]
    del S
    Vk = np.ascontiguousarray(Vt.T, dtype=np.float64)
    return Vk, D_hct.astype(np.float64) @ Vk, D_hek.astype(np.float64) @ Vk


def rrr_from_projection(Vk, Ah, Bk, *, rank: int = 128, lam: float | None = None,
                        n_common: int = 0, seed: int = 0) -> RidgeMaps:
    if lam is None:
        lam = float(np.sqrt(_cv_lambda(Ah, Bk, rank, seed) * _cv_lambda(Bk, Ah, rank, seed)))
    return RidgeMaps(Vk=Vk, W_h2k=_rrr_ridge(Ah, Bk, rank, lam), W_k2h=_rrr_ridge(Bk, Ah, rank, lam),
                     lam=lam, rank=rank, n_common=n_common or len(Ah),
                     r2_h2k=_fold_r2(Ah, Bk, rank, lam, seed), r2_k2h=_fold_r2(Bk, Ah, rank, lam, seed))


def fit_maps(D_hct: np.ndarray, D_hek: np.ndarray, *, rank: int = 128, k_proj: int = 512,
             lam: float | None = None, seed: int = 0) -> RidgeMaps:
    """D_hct, D_hek: (n_common, 18102) row-aligned training deltas (panel already
    excluded by the caller)."""
    Vk, Ah, Bk = project(D_hct, D_hek, k_proj=k_proj, seed=seed)
    return rrr_from_projection(Vk, Ah, Bk, rank=rank, lam=lam, n_common=len(D_hct), seed=seed)


def predict(rows: np.ndarray, Vk: np.ndarray, W: np.ndarray) -> np.ndarray:
    """rows: (m, 18102) source-space deltas -> (m, 18102) predicted other-line deltas."""
    return ((rows.astype(np.float64) @ Vk) @ W) @ Vk.T


def blended_orion_canonical(panel_ens: list[str], *, w: float, rank: int = 128, k_proj: int = 1024,
                            lam: float | None = None, pseudo_count: float = 0.0,
                            exclude_extra: set[str] = frozenset(), seed: int = 0):
    """Returns (hct_dict, hek_dict, maps, n_blended) -- canonical-axis {ens: delta}
    dicts for ALL pass/fail Orion targets, with the panel rows blended. Panel +
    exclude_extra are held out of the fit."""
    arrs = load_orion_delta_arrays(pseudo_count=pseudo_count)
    idh, Dh = arrs["HCT116"]
    idk, Dk = arrs["HEK293T"]
    posh = {t: i for i, t in enumerate(idh)}
    posk = {t: i for i, t in enumerate(idk)}
    common = [t for t in idh if t in posk]
    held = set(panel_ens) | set(exclude_extra)
    fit_ids = [t for t in common if t not in held]
    fi_h = np.array([posh[t] for t in fit_ids])
    fi_k = np.array([posk[t] for t in fit_ids])
    maps = fit_maps(Dh[fi_h], Dk[fi_k], rank=rank, k_proj=k_proj, lam=lam, seed=seed)

    hct = {t: Dh[posh[t]].astype(np.float64) for t in idh}
    hek = {t: Dk[posk[t]].astype(np.float64) for t in idk}
    both = [t for t in panel_ens if t in posh and t in posk]
    n = 0
    if both and w != 0.0:
        Rh = np.stack([Dh[posh[t]] for t in both])
        Rk = np.stack([Dk[posk[t]] for t in both])
        h_from_k = predict(Rk, maps.Vk, maps.W_k2h)
        k_from_h = predict(Rh, maps.Vk, maps.W_h2k)
        for i, t in enumerate(both):
            hct[t] = (1.0 - w) * Rh[i].astype(np.float64) + w * h_from_k[i]
            hek[t] = (1.0 - w) * Rk[i].astype(np.float64) + w * k_from_h[i]
        n = len(both)
    return hct, hek, maps, n


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", type=int, default=128)
    ap.add_argument("--kproj", type=int, default=1024)
    args = ap.parse_args()

    arrs = load_orion_delta_arrays()
    idh, Dh = arrs["HCT116"]
    idk, Dk = arrs["HEK293T"]
    posk = {t: i for i, t in enumerate(idk)}
    common = [t for t in idh if t in posk]
    print(f"HCT116 {len(idh)}  HEK293T {len(idk)}  common {len(common)}")

    rng = np.random.default_rng(0)
    holdout = set(rng.choice(common, size=300, replace=False))
    fit_ids = [t for t in common if t not in holdout]
    posh = {t: i for i, t in enumerate(idh)}
    maps = fit_maps(Dh[[posh[t] for t in fit_ids]], Dk[[posk[t] for t in fit_ids]],
                    rank=args.rank, k_proj=args.kproj, seed=0)
    print(f"k_eff {maps.Vk.shape[1]}  rank {maps.rank}  lambda {maps.lam:.4g}  n_common_fit {maps.n_common}")
    print(f"held-out fold R^2 (K-space):  HCT->HEK {maps.r2_h2k:.4f}   HEK->HCT {maps.r2_k2h:.4f}")

    hp = [t for t in holdout if t in posh and t in posk]
    Rh = np.stack([Dh[posh[t]] for t in hp]).astype(np.float64)
    Rk = np.stack([Dk[posk[t]] for t in hp]).astype(np.float64)

    def rowcos(A, B):
        an, bn = np.linalg.norm(A, axis=1), np.linalg.norm(B, axis=1)
        ok = (an > 0) & (bn > 0)
        return float(np.mean((A[ok] * B[ok]).sum(1) / (an[ok] * bn[ok])))

    h_from_k = predict(Rk, maps.Vk, maps.W_k2h)
    k_from_h = predict(Rh, maps.Vk, maps.W_h2k)
    print(f"\nheld-out panel ({len(hp)} targets), full 18102 axis:")
    print(f"  raw cos(HCT, HEK)                       = {rowcos(Rh, Rk):.4f}")
    print(f"  cos(map(HEK)->HCT , HCT_actual)         = {rowcos(h_from_k, Rh):.4f}   (map recovers HCT from HEK)")
    print(f"  cos(map(HCT)->HEK , HEK_actual)         = {rowcos(k_from_h, Rk):.4f}")
    # denoise proxy: does blending pull each line toward their consensus?
    for w in (0.25, 0.5, 0.75):
        bh = (1 - w) * Rh + w * h_from_k
        bk = (1 - w) * Rk + w * k_from_h
        print(f"  w={w}:  cos(blendHCT, blendHEK)={rowcos(bh, bk):.4f}  "
              f"||bHCT||/||HCT||={np.mean(np.linalg.norm(bh,axis=1)/np.linalg.norm(Rh,axis=1)):.3f}  "
              f"||bHEK||/||HEK||={np.mean(np.linalg.norm(bk,axis=1)/np.linalg.norm(Rk,axis=1)):.3f}")
