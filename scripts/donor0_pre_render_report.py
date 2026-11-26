"""Pre-render report for the donor-SVD-removal candidate (2026-10-05).
pb D for K=4 (doctorpepper's) and K=0 (no donor SVD), both built the same way as
build_voteagree_punchnorm_and_norm13.build_D_pb_voteagree_punchnorm (anti_share 0.75, rescale to
per-target norm 1.15*initial_d_norm). Reports per-target cosine K0 vs K4, mean cross-target cosine,
and top-4 component energy share after anti_share."""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
INTERIM = REPO / "data" / "interim"

def pb_from(npy_name, ctx):
    d_va = np.load(INTERIM / npy_name.format(ctx=ctx))
    pb, _ = rpt.anti_share(d_va, bv.ANTI_LAMBDA)
    n_pb = np.linalg.norm(pb, axis=1)
    target = 1.15 * bv.initial_d_norm(ctx)
    safe = n_pb > 1e-12
    D = np.zeros_like(pb)
    D[safe] = (pb[safe] / n_pb[safe, None]) * target[safe, None]
    D[~safe] = pb[~safe]
    return D, pb

K4 = "v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_prom.npy"
K0 = "v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_dsvd0_prom.npy"
lines = ["# Donor-SVD-4 removal: pre-render report (2026-10-05)\n"]
for ctx in ("A", "B", "C"):
    D4, pb4 = pb_from(K4, ctx)
    D0, pb0 = pb_from(K0, ctx)
    cos = np.einsum("ij,ij->i", D0, D4) / (np.linalg.norm(D0, axis=1) * np.linalg.norm(D4, axis=1) + 1e-30)
    def mean_cross(D):
        Dn = D / (np.linalg.norm(D, axis=1, keepdims=True) + 1e-30)
        S = Dn @ Dn.T
        n = S.shape[0]
        return float((S.sum() - np.trace(S)) / (n * (n - 1)))
    def top4_share(pb):
        s = np.linalg.svd(pb, compute_uv=False)
        return float((s[:4] ** 2).sum() / (s ** 2).sum())
    lines.append(f"\n## context {ctx}\n- K0 vs K4 per-target cos: median {np.median(cos):.4f}, p10 {np.percentile(cos,10):.4f}, min {cos.min():.4f}\n"
                 f"- mean cross-target cos: K4 {mean_cross(D4):.4f}, K0 {mean_cross(D0):.4f}\n"
                 f"- top-4 component energy share after anti_share(0.75): K4 {top4_share(pb4)*100:.2f}%, K0 {top4_share(pb0)*100:.2f}%\n")
    print(lines[-1], flush=True)
(REPO / "reports" / "donor0_pre_render_report.md").write_text("".join(lines))
