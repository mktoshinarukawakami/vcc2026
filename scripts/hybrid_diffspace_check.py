"""Mandatory pre-submission diff-space check for the hybrid pseudobulk
construction (pc=1e6 direction, pc=1e5 magnitude, pb_amplitude=0.2,
mean-of-CPM = pc=1e5 D_final unchanged -- same as mugi-cha/initial_d/socho),
per the standing 2026-09-XX rule: cos(realized_pseudobulk - control,
target_pseudobulk - control) is mandatory before any submission built from a
new pseudobulk-delta construction (overall-profile cosine alone can hide a
broken SMALL delta).

Reads the ALREADY-RENDERED diagnostic h5ad
(data/interim/_diag_hybrid_pc1e6dir_pc1e5mag/prediction_hybrid.h5ad, built
by scripts/rho_hybrid_check.py) -- no re-render. All context/target block
sums done on sparse slices (lesson from the rho-check memory blowup: never
.todense() a full 120000x18533 block).

CLI: uv run --no-sync python scripts/hybrid_diffspace_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from dual_moment_emitter import desired_profile  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
HYBRID_H5AD = REPO / "data" / "interim" / "_diag_hybrid_pc1e6dir_pc1e5mag" / "prediction_hybrid.h5ad"
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}
ANTI_LAMBDA = 0.75
PB_RATIO = 0.2 / 0.6


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    pred = ad.read_h5ad(HYBRID_H5AD, backed="r")
    summary = {}
    for ctx in ("A", "B", "C"):
        d1e5 = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        d1e6 = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc1e+06_prom.npy")
        pb1e5, _ = rpt.anti_share(d1e5, ANTI_LAMBDA)
        pb1e6, _ = rpt.anti_share(d1e6, ANTI_LAMBDA)
        n1e5 = np.linalg.norm(pb1e5, axis=1)
        n1e6 = np.linalg.norm(pb1e6, axis=1)
        safe = n1e6 > 1e-12
        D_pb = np.zeros_like(pb1e6)
        D_pb[safe] = (pb1e6[safe] / n1e6[safe, None]) * n1e5[safe, None]
        D_pb[~safe] = pb1e5[~safe]

        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        bulk_p_base = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        bulk_p_base /= bulk_p_base.sum()

        r0, r1 = CONTEXT_ROWS[ctx]
        X_ctx = pred.X[r0:r1].tocsr()

        cos_list, maxabs_pb_list = [], []
        for i, t in enumerate(perts):
            block = X_ctx[i * 400:(i + 1) * 400]
            realized_pb = np.asarray(block.sum(axis=0)).ravel().astype(np.float64)
            realized_pb /= max(realized_pb.sum(), 1.0)
            gi = gene_pos.get(t)
            d_row_pb = D_pb[i].copy()
            if gi is not None:
                d_row_pb[gi] = self_log2fc.get(t, 0.0)
            d_pb = PB_RATIO * d_row_pb
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            a, b = realized_pb - bulk_p_base, Bt - bulk_p_base
            cos = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))
            cos_list.append(cos)
            maxabs_pb_list.append(float(np.max(np.abs(d_row_pb))))

        cos = np.array(cos_list)
        print(f"[{ctx}] diff-space pseudobulk cosine: min={cos.min():.6f} "
              f"p10={np.percentile(cos, 10):.6f} median={np.median(cos):.6f}", flush=True)
        summary[ctx] = dict(min=float(cos.min()), p10=float(np.percentile(cos, 10)), median=float(np.median(cos)))
        del ctrl, ctrl_X, X_ctx, D_pb, d1e5, d1e6, pb1e5, pb1e6

    print("\n=== summary ===", flush=True)
    for ctx, s in summary.items():
        print(f"  {ctx}: {s}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
