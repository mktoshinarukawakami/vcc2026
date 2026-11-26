"""Item 2 small test (2026-10-04): stronger collapse on doctorpepper counts, context A, 20 targets.
Base = candidate X rendered counts (already k=100 collapsed on untested genes, m=1.386).
Applies k=200 and k=400 collapse to untested genes (control CPM<5, excluding each target's own gene).
Reports: fraction of targets with C_hat >= C_p stand-in (14.4402), median C_hat/C_p, claim ratio,
library-size change, mean-of-CPM cosine. n_pred is measured separately (heavy DE, run after build).
"""
from __future__ import annotations
import gc, sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages")); sys.path.insert(0, str(REPO / "scripts"))
from collapse_test_contextA import collapse_untested, chat_and_breakdown, cosine, cpm_mean_profile  # noqa
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
CANDX = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_nb50-candX-collapse100/prediction_v11_topline.h5ad"
C_P = 14.440240
SEED = 20261004
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
gene_pos = {g: i for i, g in enumerate(genes)}
ctrl = ad.read_h5ad(CONTROLS / "context_A.h5ad")
cs = np.asarray(ctrl.X.sum(axis=0)).ravel()
untested = cs / cs.sum() * 1e6 < 5.0
rng = np.random.default_rng(SEED)
targets = sorted(rng.choice(300, size=20, replace=False).tolist())
a = ad.read_h5ad(CANDX, backed="r")
rows = []
for ti in targets:
    block = a.X[ti * 400:(ti + 1) * 400].toarray().astype(np.int64)
    mask = untested.copy()
    gi = gene_pos.get(perts[ti])
    if gi is not None: mask[gi] = False
    r = {"ti": ti}
    c0, _ = chat_and_breakdown(block, untested)
    r["c_base"] = c0
    for k in (200, 400):
        B = collapse_untested(block, mask, k, np.random.default_rng(SEED + ti + k))
        c, _ = chat_and_breakdown(B, untested)
        r[f"c_k{k}"] = c
        r[f"lib_k{k}"] = float(np.max(np.abs(B.sum(axis=1) / block.sum(axis=1) - 1)))
        r[f"cos_k{k}"] = cosine(cpm_mean_profile(B), cpm_mean_profile(block))
    rows.append(r); del block; gc.collect()
a.file.close()
df = pd.DataFrame(rows)
lines = [f"# k=200/400 collapse small test (doctorpepper counts, context A, 20 targets)\n",
         f"base median C_hat/C_p = {df['c_base'].median()/C_P:.3f}, fraction C_hat>=C_p = {(df['c_base']>=C_P).mean():.2f}\n"]
for k in (200, 400):
    frac = (df[f"c_k{k}"] >= C_P).mean()
    lines.append(f"\n## k={k}\n- median C_hat/C_p = {df[f'c_k{k}'].median()/C_P:.3f}\n"
                 f"- fraction C_hat>=C_p = {frac:.2f}\n"
                 f"- claim ratio (sum min) vs base = {np.minimum(df[f'c_k{k}'],C_P).sum()/np.minimum(df['c_base'],C_P).sum():.3f}\n"
                 f"- max per-cell library rel change = {df[f'lib_k{k}'].max():.4f}\n"
                 f"- mean-of-CPM cos min = {df[f'cos_k{k}'].min():.6f}\n")
txt = "".join(lines); print(txt, flush=True)
(REPO / "reports" / "collapse_k200_400_test.md").write_text(txt)
