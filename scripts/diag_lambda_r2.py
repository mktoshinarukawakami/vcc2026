"""Diagnostic (2026-10-04): diff-space cosine for candidate X (m=1.386) vs fire-oneday-black.
Desired profile matches the production check exactly: self-gene entry replaced by self_log2fc,
then multiplied by the pb ratio actually used in the render (PB_RATIO * m for candX, PB_RATIO for fire).
Realized = per-target 400-cell pb (sum of counts) proportions. Targets: the 300 official panel.
"""
from __future__ import annotations
import sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from pair_swap_full_build_and_breakdown import CONTEXT_ROWS  # noqa: E402
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
FIRE = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15/prediction_v11_topline.h5ad"
CANDX = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_lambda078-k562missing-otafuku-base-r2/prediction_v11_topline.h5ad"
M = 1.3863172827811088
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
gene_pos = {g: i for i, g in enumerate(genes)}
self_log2fc, _, _ = v4.compute_signals(genes, perts)

_CACHE = {}
def _pbk0(ctx):
    K0 = "v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_dsvd0_prom.npy"
    d_va = np.load(REPO / "data" / "interim" / K0.format(ctx=ctx))
    pb, _ = rpt.anti_share(d_va, bv.ANTI_LAMBDA)
    n_pb = np.linalg.norm(pb, axis=1)
    target = 1.15 * bv.initial_d_norm(ctx)
    safe = n_pb > 1e-12
    D = np.zeros_like(pb); D[safe] = (pb[safe] / n_pb[safe, None]) * target[safe, None]; D[~safe] = pb[~safe]
    return D, None
def _ctx_cache(ctx):
    if ctx not in _CACHE:
        ctrl = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad")
        s = np.asarray(ctrl.X.sum(axis=0)).ravel().astype(np.float64)
        D_pb = np.load(REPO / "data" / "interim" / f"v11_D_pb_{ctx}_nb50.npy").copy()
        import os as _o
        _miss = set(pd.read_csv(REPO / "reports/signal_strength_table.csv").query("sources==2").target)
        _perts = pd.read_csv(REPO / "data/external/vcc_2026_controls/pert_counts.csv")["target_gene"].tolist()
        _idx = [i for i,p in enumerate(_perts) if p in _miss]
        D_pb[_idx] *= 0.78
        D_pb *= {"A":1.01734,"B":1.01762,"C":1.01905}[ctx]
        _CACHE[ctx] = (s / s.sum(), D_pb)
    return _CACHE[ctx]

def target_profile(ctx, i, ratio):
    base, D_pb = _ctx_cache(ctx)
    d = D_pb[i].copy()
    gi = gene_pos.get(perts[i])
    if gi is not None:
        d[gi] = self_log2fc.get(perts[i], 0.0)
    d_pb = ratio * d
    clip = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
    return base, bv.desired_profile(base, d_pb, clip=clip)

def realized_rows(h5, ctx, n=300):
    r0 = CONTEXT_ROWS[ctx][0]
    out = []
    for i in range(n):
        s = np.asarray(h5.X[r0 + i * 400: r0 + (i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
        out.append(s / s.sum())
    return np.stack(out)

def run(h5path, ratio_factor, tag):
    h5 = ad.read_h5ad(h5path, backed="r")
    res = {}
    for ctx in ("A", "B", "C"):
        real = realized_rows(h5, ctx)
        cos, rn, tn, base_list, tgt_list = [], [], [], [], []
        for i in range(300):
            base, tgt = target_profile(ctx, i, PB_RATIO * ratio_factor)
            ar = real[i] - base
            at = tgt - base
            cos.append(float(ar @ at / (np.linalg.norm(ar) * np.linalg.norm(at) + 1e-30)))
            rn.append(np.linalg.norm(ar)); tn.append(np.linalg.norm(at))
            tgt_list.append(at); base_list.append(ar)
        res[ctx] = dict(cos=np.array(cos), rn=np.array(rn), tn=np.array(tn),
                        A=np.stack(base_list), T=np.stack(tgt_list))
        print(f"[{tag} {ctx}] median={np.median(cos):.4f} p10={np.percentile(cos,10):.4f} "
              f"<0.98: {(np.array(cos)<0.98).sum()} <0.9: {(np.array(cos)<0.9).sum()}", flush=True)
    h5.file.close()
    return res

PB_RATIO = bv.PB_RATIO
fire = None
candx = run(CANDX, M, "lambda_r2")
rep = ["# candX diff-space diagnostic (m=1.3863) vs fire oneday black\n"]
for ctx in ("A", "B", "C"):
    c = candx[ctx]
    gc_ = float((c["A"] * c["T"]).sum() / (np.linalg.norm(c["A"]) * np.linalg.norm(c["T"])))
    gf_ = float((f["A"] * f["T"]).sum() / (np.linalg.norm(f["A"]) * np.linalg.norm(f["T"])))
    rep.append(f"\n## context {ctx}\n- candX: median {np.median(c['cos']):.4f}, p10 {np.percentile(c['cos'],10):.4f}, "
               f"<0.98: {(c['cos']<0.98).sum()}, <0.9: {(c['cos']<0.9).sum()}, global energy-weighted cos {gc_:.4f}\n"
               f"- fire: median {np.median(f['cos']):.4f}, p10 {np.percentile(f['cos'],10):.4f}, "
               f"<0.98: {(f['cos']<0.98).sum()}, <0.9: {(f['cos']<0.9).sum()}, global {gf_:.4f}\n")
    order = np.argsort(c["cos"])[:10]
    rep.append("\nlowest 10 (candX):\n\n| target | candX cos | target norm | realized norm | fire cos |\n|---|---|---|---|---|\n")
    for i in order:
        rep.append(f"| {perts[i]} | {c['cos'][i]:.4f} | {c['tn'][i]:.4f} | {c['rn'][i]:.4f} | {f['cos'][i]:.4f} |\n")
(REPO / "reports" / "lambda_r2_diffcos_diagnostic.md").write_text("".join(rep))
print("".join(rep))
