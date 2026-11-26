"""Migration health check (2026-09-08): reproduce the FIRST N target rows of
the current self-best (clip 1.0) context-A delta matrix and byte-compare
against the saved `v11_D_final_A_equal_nostruct_shrink0.6_zramp_clip1.npy`.

Why a prefix is a valid check: every cross-target-stateful step in the
pipeline (`zr.n_pred_per_target`, `zr.zramp_delta_matrix`) starts a fresh
`np.random.default_rng(seed)` and consumes it strictly in target order, so
targets 0..N-1 get byte-identical draws whether the loop has N entries or
300. `combine_vote` / `ctrl_cov_deflate` are per-row. `donor_svd` and the
sign vote are run on the FULL source set first, then sliced -- so the
sliced rows equal the full-run rows exactly.

Mirrors build_vcc_submission_v11_topline.main() for:
  V11_WEIGHTS=equal V11_NO_STRUCT=1 V11_SHRINK=0.6 V11_ZRAMP=1 V11_LFC_CLIP_MULT=1.0

CLI: uv run --no-sync python scripts/migration_check_subset_repro.py [N]
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_vcc_submission_v9_3src_gwps import build_3source_deltas  # noqa: E402
from renderer_pds_topline import combine_vote, ctrl_cov_deflate, donor_svd  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
import zramp_inflation as zr  # noqa: E402

CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
SAVED_DA = REPO / "data" / "interim" / "v11_D_final_A_equal_nostruct_shrink0.6_zramp_clip1.npy"
SHRINK = 0.6
ZRAMP_SEED = 424242
CLIP = (-3.0, 3.0)
DONOR_SVD_K = 4
CTRL_COV_K = 20


def h(a: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def main() -> None:
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    print(f"{n_genes} genes, {len(perts)} targets; checking first N={N}")

    wj = pd.read_json(REPO / "reports" / "pds_topline_weights_official.json", typ="series")
    weights = dict(wj["equal_weights"])
    print(f"equal weights: { {k: round(v,4) for k,v in weights.items()} }")

    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos)
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} covered")
    sources = donor_svd({s: dict(d) for s, d in sources.items()}, perts, DONOR_SVD_K)
    D, covered = combine_vote(perts, sources, n_genes, weights)
    print(f"  {int((~covered).sum())}/{len(perts)} -> panel-mean fallback")
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        if gi is not None:
            D[i, gi] = 0.0
    # NO_STRUCT -> skip structure deflation

    a = ad.read_h5ad(CONTROLS / "context_A.h5ad")
    assert list(a.var_names) == genes
    cx = np.asarray(a.X.todense(), dtype=np.float64)
    print(f"  context A: {cx.shape}")

    Dc = ctrl_cov_deflate(D.copy(), cx, CTRL_COV_K)
    D_raw = np.clip(Dc, *CLIP)
    D_by_ctx = np.clip(Dc * SHRINK, *CLIP)
    print(f"  |D_by_ctx| p99 = {np.percentile(np.abs(D_by_ctx), 99):.4f}")

    # z-ramp on the first-N prefix (rng stream identical to the full run for i<N)
    n_real_est = zr.n_pred_per_target(D_raw[:N], perts[:N], gene_pos, cx, ZRAMP_SEED)
    D_z, zd = zr.zramp_delta_matrix(D_by_ctx[:N], perts[:N], gene_pos, cx, n_real_est,
                                    zr.ZRampParams(), ZRAMP_SEED)
    print(f"  n_real_est mean={n_real_est.mean():.1f}  k_sel_mean={zd['k_selected_mean']:.1f}  "
          f"null_gate={zd['null_gate']}  lfc_p99={zd['lfc_p99']:.3f} bound={zd['lfc_bound']:.3f}")

    ntc_cpm_ctx = cx.sum(0) / max(cx.sum(), 1.0) * 1e6
    gate_ctx = ntc_cpm_ctx >= zr.GATE_CPM_MIN
    bound = zr.ntc_interguide_lfc_bound(cx, gate_ctx, np.random.default_rng(ZRAMP_SEED + 199))
    clip_val = 1.0 * bound
    D_final = np.clip(D_z, -clip_val, clip_val)
    print(f"  bound={bound:.6f} clip_val={clip_val:.6f}  |D_final| p99={np.percentile(np.abs(D_final),99):.4f}")

    saved = np.load(SAVED_DA)[:N]
    print(f"\nsaved D_A shape {np.load(SAVED_DA).shape}, comparing first {N} rows")
    exact = np.array_equal(D_final, saved)
    print(f"  np.array_equal              : {exact}")
    print(f"  sha256(repro) : {h(D_final)}")
    print(f"  sha256(saved) : {h(saved)}")
    if not exact:
        diff = np.abs(D_final - saved)
        print(f"  max|diff|={diff.max():.3e}  mean|diff|={diff.mean():.3e}  "
              f"n_mismatch={(diff>0).sum()}/{D_final.size}")
        print(f"  allclose(rtol=0,atol=1e-12): {np.allclose(D_final, saved, rtol=0, atol=1e-12)}")
        print(f"  allclose(rtol=1e-9)        : {np.allclose(D_final, saved, rtol=1e-9)}")
        # per-row
        rd = np.abs(D_final - saved).max(axis=1)
        for i in np.argsort(-rd)[:5]:
            print(f"    row {i} ({perts[i]}): max|diff|={rd[i]:.3e}")
    print("\nRESULT:", "BYTE-IDENTICAL" if exact else "MISMATCH (see above)")


if __name__ == "__main__":
    main()
