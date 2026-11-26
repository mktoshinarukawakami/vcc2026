"""Collapse-k small test (2026-10-04 user spec, item 【1】), context A, 20 targets.

Applies to UNTESTED genes only (real control CPM < 5 in context A):
  (a) 2-cell pair swap (pairs of cells, per-gene coin decides which cell gets the pair sum)
  (b) k=20 collapse: 400 cells -> groups of 20 (random per target); per gene, group sum
      goes to ONE randomly chosen cell in the group, others zeroed
  (c) k=100 collapse (groups of 100)
Measures: C_hat_p (cell_eval2 _loo_bulk jackknife, TS=5e4) vs C_p stand-in (context A
median C_ctrl 14.4402), claim ratio, untested-gene share of C_hat, pb max diff,
per-cell library change, mean-of-CPM cosine, n_pred (pdex DE) change.

Reads only the 20 sampled targets' 400-cell blocks (backed mode).
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
sys.path.insert(0, str(REPO / "scripts"))
from cell_eval2.moments import _loo_bulk  # noqa: E402
from pair_swap_full_build_and_breakdown import run_de, npred_stats  # noqa: E402

TS = 5e4
C_CTRL_A = 14.440240  # from reports/... rho check (context A median C_ctrl proxy)
N_TARGETS = 20
SEED = 20261004
H5AD = (REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" /
        "prediction_v11_topline.h5ad")
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"


def chat_and_breakdown(X_block: np.ndarray, untested: np.ndarray):
    Xs = sp.csr_matrix(X_block)
    P = np.asarray(Xs.sum(axis=0)).ravel()
    lib = np.asarray(Xs.sum(axis=1)).ravel()
    tot = float(P.sum())
    V = _loo_bulk(P, X_block.astype(np.float64), tot - lib, TS)
    n = X_block.shape[0]
    s1 = V.sum(axis=0)
    s2 = np.einsum("ij,ij->j", V, V)
    c_pg = np.maximum(((n - 1) / n) * (s2 - s1 ** 2 / n), 0.0)
    c_total = float(c_pg.sum())
    share_untested = float(c_pg[untested].sum() / c_total) if c_total > 0 else float("nan")
    return c_total, share_untested


def pairswap_untested(block, untested, rng):
    out = block.copy()
    perm = rng.permutation(block.shape[0])
    pairs = perm.reshape(-1, 2)
    U = np.flatnonzero(untested)
    sub = block[:, U].astype(np.int64)
    tp = sub[pairs[:, 0]] + sub[pairs[:, 1]]
    coin = rng.integers(0, 2, size=tp.shape)
    new0 = np.where(coin == 0, tp, 0)
    new1 = np.where(coin == 1, tp, 0)
    o = out[:, U].copy()
    o[pairs[:, 0]] = new0
    o[pairs[:, 1]] = new1
    out[:, U] = o
    return out


def collapse_untested(block, untested, k, rng):
    n = block.shape[0]
    perm = rng.permutation(n)
    groups = perm.reshape(n // k, k)
    U = np.flatnonzero(untested)
    sub = block[:, U].astype(np.int64)
    gsum = sub[groups].sum(axis=1)                     # (n//k, |U|)
    dest = rng.integers(0, k, size=gsum.shape)         # per group, per gene
    newv = np.zeros((n // k, k, len(U)), dtype=np.int64)
    gi, ui = np.meshgrid(np.arange(n // k), np.arange(len(U)), indexing="ij")
    newv[gi, dest, ui] = gsum
    out = block.copy()
    o = out[:, U]
    # place back: cell groups[g, j] gets newv[g, j, :]
    o_new = np.zeros_like(o)
    o_new[groups.reshape(-1)] = newv.reshape(-1, len(U))
    out[:, U] = o_new
    return out


def cpm_mean_profile(B):
    cpm = B / np.maximum(B.sum(axis=1, keepdims=True), 1) * 1e6
    return cpm.mean(axis=0)


def cosine(a, b):
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))


def main() -> None:
    ctrl = ad.read_h5ad(CONTROLS / "context_A.h5ad")
    ctrl_X = ctrl.X.tocsr()
    cs = np.asarray(ctrl_X.sum(axis=0)).ravel()
    ctrl_cpm = cs / cs.sum() * 1e6
    untested = ctrl_cpm < 5.0
    genes = list(ctrl.var_names)
    print(f"untested genes (control CPM<5): {untested.sum()}/{untested.size}", flush=True)
    rng = np.random.default_rng(SEED)
    targets = sorted(rng.choice(300, size=N_TARGETS, replace=False).tolist())

    a = ad.read_h5ad(H5AD, backed="r")
    perts = [str(a.obs["target_gene"].iloc[ti * 400]) for ti in targets]
    variants = ["orig", "pair2", "k20", "k100"]
    store = {v: [] for v in variants}
    rows = []
    for ti in targets:
        block = a.X[ti * 400:(ti + 1) * 400].toarray().astype(np.int64)
        bodies = {"orig": block,
                  "pair2": pairswap_untested(block, untested, rng),
                  "k20": collapse_untested(block, untested, 20, rng),
                  "k100": collapse_untested(block, untested, 100, rng)}
        r = {"target_idx": ti, "target": perts[targets.index(ti)]}
        cpm_orig = cpm_mean_profile(block)
        for v, B in bodies.items():
            c, sh = chat_and_breakdown(B, untested)
            r[f"chat_{v}"] = c
            r[f"share_{v}"] = sh
            r[f"pbmax_{v}"] = float(np.abs(B.sum(axis=0) - block.sum(axis=0)).max())
            rel = B.sum(axis=1) / block.sum(axis=1)
            r[f"libmax_{v}"] = float(np.max(np.abs(rel - 1)))
            r[f"libstd_{v}"] = float(np.std(rel))
            r[f"cos_{v}"] = cosine(cpm_mean_profile(B), cpm_orig)
            store[v].append(sp.csr_matrix(B.astype(np.float32)))
        rows.append(r)
        print(f"  target {ti}: chat orig={r['chat_orig']:.3f} pair2={r['chat_pair2']:.3f} "
              f"k20={r['chat_k20']:.3f} k100={r['chat_k100']:.3f}", flush=True)
        del block, bodies
        gc.collect()
    a.file.close()

    npred = {}
    for v in variants:
        X_pred = sp.vstack(store[v], format="csr")
        df_de = run_de(ctrl_X, X_pred, perts, genes)
        s, _ = npred_stats(df_de, perts)
        npred[v] = s.values
        del X_pred, df_de
        gc.collect()
        print(f"  n_pred {v}: median {np.median(npred[v])}", flush=True)
    for i, r in enumerate(rows):
        for v in variants:
            r[f"npred_{v}"] = int(npred[v][i])

    df = pd.DataFrame(rows)
    df.to_csv(REPO / "reports" / "collapse_test_contextA_rows.csv", index=False)
    lines = ["# Collapse-k small test (context A, 20 targets, untested genes only)\n",
             f"\nC_p stand-in (context A median C_ctrl) = {C_CTRL_A:.4f}\n"]
    base_med = float(df["chat_orig"].median())
    for v in variants:
        med = float(df[f"chat_{v}"].median())
        claim_ratio = float(np.minimum(df[f"chat_{v}"], C_CTRL_A).sum()
                            / np.minimum(df["chat_orig"], C_CTRL_A).sum())
        dn = (df[f"npred_{v}"] - df["npred_orig"]).abs()
        lines.append(
            f"\n## {v}\n"
            f"- median C_hat = {med:.4f} (orig {base_med:.4f}); median C_hat/C_p = {med / C_CTRL_A:.4f}\n"
            f"- claim ratio (sum min(C_hat,C_p), 20 targets) vs orig = {claim_ratio:.4f}\n"
            f"- untested-gene share of C_hat: median {df[f'share_{v}'].median():.4f} "
            f"(orig {df['share_orig'].median():.4f})\n"
            f"- pb max abs diff: {df[f'pbmax_{v}'].max():.3g}\n"
            f"- per-cell library rel change: max {df[f'libmax_{v}'].max():.4f}, "
            f"median per-target std {df[f'libstd_{v}'].median():.4f}\n"
            f"- mean-of-CPM cosine vs orig: median {df[f'cos_{v}'].median():.6f}, min {df[f'cos_{v}'].min():.6f}\n"
            f"- n_pred: median {df[f'npred_{v}'].median()} (orig {df['npred_orig'].median()}), "
            f"max |change| {int(dn.max())}\n")
    out = REPO / "reports" / "collapse_test_contextA.md"
    out.write_text("\n".join(lines))
    print("\n".join(lines), flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
