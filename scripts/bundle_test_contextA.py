"""Step 2 small test (2026-10-05): confidence-top-500 genes per target, 4-cell bundling (100 groups of 4),
on the otafuku-sauce counts (context A, same 20 targets as the earlier collapse test). Also k=200/400 untested collapse.
"""
from __future__ import annotations
import gc, sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, polars as pl, scipy.sparse as sp
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages")); sys.path.insert(0, str(REPO / "scripts"))
from cell_eval2.moments import _loo_bulk  # noqa
from pair_swap_full_build_and_breakdown import run_de  # noqa
from pairswap_f_sweep import reach_order_top500  # noqa
from collapse_test_contextA import collapse_untested, cosine, cpm_mean_profile  # noqa
CONTROLS = REPO / "data/external/vcc_2026_controls"
BASE = REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_nb50-candX-collapse100/prediction_v11_topline.h5ad"
D_CPM = REPO / "data/interim/v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_nb50.npy"
TS, C_P, SEED, TOP = 5e4, 14.440240, 20261004, 500
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
gpos = {g: i for i, g in enumerate(genes)}
ctrl = ad.read_h5ad(CONTROLS / "context_A.h5ad"); ctrl_X = ctrl.X.tocsr()
cs = np.asarray(ctrl_X.sum(axis=0)).ravel(); untested = cs / cs.sum() * 1e6 < 5.0
D = np.load(D_CPM)
rng = np.random.default_rng(SEED)
targets = sorted(rng.choice(300, size=20, replace=False).tolist())
a = ad.read_h5ad(BASE, backed="r")

def chat(B):
    Xs = sp.csr_matrix(B); P = np.asarray(Xs.sum(axis=0)).ravel(); lib = np.asarray(Xs.sum(axis=1)).ravel()
    V = _loo_bulk(P, B.astype(np.float64), P.sum() - lib, TS); n = B.shape[0]
    s1 = V.sum(axis=0); s2 = np.einsum("ij,ij->j", V, V)
    return float(np.maximum(((n - 1) / n) * (s2 - s1 ** 2 / n), 0).sum())

def bundle(block, idx, rng):
    out = block.copy()
    perm = rng.permutation(400); groups = perm.reshape(100, 4)
    sub = block[:, idx].astype(np.int64)
    S = sub[groups].sum(axis=1)                      # (100, K)
    q, r = S // 4, S % 4
    rnd = rng.random((100, 4, len(idx)))
    ranks = np.argsort(np.argsort(rnd, axis=1), axis=1)
    add = (ranks < r[:, None, :]).astype(np.int64)
    new = (q[:, None, :] + add).reshape(400, len(idx))   # rows follow groups order
    o = np.zeros_like(sub); o[groups.reshape(-1)] = new
    out[:, idx] = o
    return out

rows = []
for ti in targets:
    block = a.X[ti * 400:(ti + 1) * 400].toarray().astype(np.int64)
    t = perts[ti]; gi = gpos.get(t)
    d = D[ti].copy()
    if gi is not None: d[gi] = -np.inf
    top_idx = np.argsort(-np.abs(d))[:TOP]
    after = bundle(block, top_idx, np.random.default_rng(SEED + ti))
    rows.append(dict(ti=ti, t=t, block=block, after=after, top=set(top_idx.tolist()),
                     pbmax=float(np.abs(after.sum(0) - block.sum(0)).max()),
                     cpm_cos=cosine(cpm_mean_profile(after), cpm_mean_profile(block)),
                     libmax=float(np.max(np.abs(after.sum(1) / block.sum(1) - 1))),
                     libstd=float(np.std(after.sum(1) / block.sum(1))),
                     chat_b=chat(block), chat_a=chat(after)))
a.file.close()
def de_for(key):
    X = sp.vstack([sp.csr_matrix(r[key].astype(np.float32)) for r in rows], format="csr")
    return run_de(ctrl_X, X, [r["t"] for r in rows], genes)
df_b = de_for("block"); df_a = de_for("after")
def stats(df):
    out = {}
    for r in rows:
        sub = df.filter(pl.col("target") == r["t"]).with_columns(
            pl.col("log2_fold_change").abs().alias("abs_log2_fold_change"))
        reach = reach_order_top500(sub)
        out[r["t"]] = dict(n=int((sub["p_adj"] < 0.05).sum()), reach=reach)
    return out
sb, sa = stats(df_b), stats(df_a)
res = []
for r in rows:
    conf = {perts_i for perts_i in []}
    gene_top = {genes[i] for i in r["top"]}
    rb = len(sb[r["t"]]["reach"] & gene_top) / 500; ra = len(sa[r["t"]]["reach"] & gene_top) / 500
    res.append(dict(t=r["t"], npred_b=sb[r["t"]]["n"], npred_a=sa[r["t"]]["n"], overlap_b=rb, overlap_a=ra,
                    chat_b=r["chat_b"], chat_a=r["chat_a"], pbmax=r["pbmax"], cpm_cos=r["cpm_cos"],
                    libmax=r["libmax"], libstd=r["libstd"]))
df = pd.DataFrame(res); df.to_csv(REPO / "reports/bundle_test_contextA_rows.csv", index=False)
C = np.minimum
lines = ["# Step 2 bundling small test (context A, 20 targets; otafuku-sauce counts)\n"]
lines.append(f"- pb max abs diff (after vs before, max over targets): {df.pbmax.max():.3g}\n")
lines.append(f"- mean-of-CPM cos min: {df.cpm_cos.min():.6f}\n")
lines.append(f"- n_pred before {df.npred_b.median():.1f} / after {df.npred_a.median():.1f} (median); change per target min {(df.npred_a-df.npred_b).min()}, max {(df.npred_a-df.npred_b).max()}\n")
lines.append(f"- REACH top-500 overlap with confidence top-500: before {df.overlap_b.median():.3f} / after {df.overlap_a.median():.3f} (median)\n")
lines.append(f"- C_hat median before {df.chat_b.median():.3f} after {df.chat_a.median():.3f}; claim ratio {C(df.chat_a,C_P).sum()/C(df.chat_b,C_P).sum():.4f}\n")
lines.append(f"- per-cell library rel change: max {df.libmax.max():.4f}, median std {df.libstd.median():.4f}\n")
tie = []
for r in rows:
    sub = df_b.filter(pl.col("target") == r["t"])
    pv = sub["p_value"].to_numpy(); tie.append(int(len(pv) - len(np.unique(pv))))
lines.append(f"- p-value ties before (median per target, number of duplicated p-values): {int(np.median(tie))}\n")
txt = "".join(lines); print(txt)
(REPO / "reports/bundle_test_contextA.md").write_text(txt)
