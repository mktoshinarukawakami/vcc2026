"""Verify WHY |lfc| clipping moves PDS so much (2026-09-02, user request,
pre-submission sanity check). For the production-baseline D matrix (shrink=
0.6+zramp, cheapest zsel, no rank1/resample/anti-share), at clip_mult=1.0:

1. fraction of (target, gene) entries actually clipped
2. mean pairwise cosine similarity across the 300 target rows, before vs
   after clip (the direct PDS-adjacent diagnostic)
3. sign accuracy of the CLIPPED entries specifically, vs real DE
   (significant pairs only) -- if high, clipping destroys real signal and
   clip_mult should be loosened; if low/near-chance, the hypothesis (a few
   huge noisy predictions were dominating direction) is confirmed

python3 scripts/lfc_clip_mechanism_check.py <LINE>
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402


def mean_pairwise_cos(D: np.ndarray) -> float:
    norms = np.linalg.norm(D, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    Dn = D / norms
    G = Dn @ Dn.T
    n = G.shape[0]
    iu = np.triu_indices(n, k=1)
    return float(G[iu].mean())


def main() -> None:
    LINE = sys.argv[1]
    CLIP_MULT = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)

    source_names = rpt.SOURCE3
    weights = {s: 1.0 for s in source_names}
    sources = rpt.load_sources(source_names, targets, genes, axis_pos)
    cfg = rpt.parse_cfg("check:vote:4:20:0:none")
    D, covered, D_raw, as_diag = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)

    mean_c = ctrl_X.mean(0)
    var_c = ctrl_X.var(0)
    ntc_bulk = ctrl_X.sum(0)
    ntc_cpm_axis = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    base_gate_axis = ntc_cpm_axis >= zr.GATE_CPM_MIN

    def n_pred_vec(Dmat, seed):
        rng = np.random.default_rng(seed)
        out = np.zeros(len(targets))
        for i, t in enumerate(targets):
            gi = gene_pos.get(t)
            g = base_gate_axis.copy()
            if gi is not None:
                g[gi] = False
            gidx = np.flatnonzero(g)
            if gidx.size == 0:
                continue
            r_g, p_g = zr.nb_from_moments(mean_c[gidx], var_c[gidx])
            padj = zr.simulate_padj(Dmat[i, gidx], r_g, p_g, rng)
            out[i] = int((padj < 0.05).sum())
        return out

    n_real_est = n_pred_vec(D_raw, rpt.ZRAMP_SEED)
    D, zdiag = zr.zramp_delta_matrix(D, targets, gene_pos, ctrl_X, n_real_est, zr.ZRampParams(), rpt.ZRAMP_SEED)

    bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate_axis, np.random.default_rng(rpt.ZRAMP_SEED + 99))
    clip_val = CLIP_MULT * bound
    D_pre = D.copy()
    clipped_mask = np.abs(D_pre) > clip_val
    D_post = np.clip(D_pre, -clip_val, clip_val)

    n_total = D_pre.size
    n_clipped = int(clipped_mask.sum())
    frac_clipped = n_clipped / n_total
    print(f"[{LINE}] bound={bound:.4f} clip_val={clip_val:.4f}")
    print(f"[{LINE}] clipped entries: {n_clipped}/{n_total} ({frac_clipped*100:.3f}% of all (target,gene) pairs)")

    c_pre = mean_pairwise_cos(D_pre)
    c_post = mean_pairwise_cos(D_post)
    print(f"[{LINE}] mean pairwise cosine across 300 rows: pre-clip={c_pre:.4f}  post-clip={c_post:.4f}")

    # sign accuracy of clipped entries vs real DE, restricted to real-significant pairs
    de = pd.read_parquet(DE_PATH)
    de_sig = de[de["p_adj"] < 0.05][["target", "feature", "log2_fold_change"]].copy()
    de_sig["real_sign"] = np.sign(de_sig["log2_fold_change"])
    de_sig = de_sig[de_sig["real_sign"] != 0]

    target_pos = {t: i for i, t in enumerate(targets)}
    clip_hits = clip_n = nonclip_hits = nonclip_n = 0
    for target, feature, real_sign in zip(de_sig["target"], de_sig["feature"], de_sig["real_sign"]):
        ti = target_pos.get(target)
        gi = gene_pos.get(feature)
        if ti is None or gi is None:
            continue
        pred_sign = np.sign(D_pre[ti, gi])
        if pred_sign == 0:
            continue
        match = int(pred_sign == real_sign)
        if clipped_mask[ti, gi]:
            clip_hits += match
            clip_n += 1
        else:
            nonclip_hits += match
            nonclip_n += 1
    clip_acc = clip_hits / clip_n if clip_n else float("nan")
    nonclip_acc = nonclip_hits / nonclip_n if nonclip_n else float("nan")
    print(f"[{LINE}] sign accuracy of CLIPPED entries (real-significant subset): {clip_acc:.4f} (n={clip_n})")
    print(f"[{LINE}] sign accuracy of NON-clipped entries (real-significant subset): {nonclip_acc:.4f} (n={nonclip_n})")

    out = pd.DataFrame([dict(line=LINE, clip_mult=CLIP_MULT, bound=bound, clip_val=clip_val,
                             frac_clipped=frac_clipped, cos_pre=c_pre, cos_post=c_post,
                             clip_sign_acc=clip_acc, clip_n=clip_n,
                             nonclip_sign_acc=nonclip_acc, nonclip_n=nonclip_n)])
    out_path = REPO_ROOT / "reports" / f"lfc_clip_mechanism_check_{LINE}.csv"
    out.to_csv(out_path, index=False)
    print(f"written {out_path}")


if __name__ == "__main__":
    main()
