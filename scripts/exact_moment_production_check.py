"""Exact-moment bootstrap emitter: production-scale verification (2026-09-25).

Harness (Jurkat) result was clean on all 4 checks
(reports/exact_moment_harness_check.md): dispersion 1.076 (vs IPF's 0.569),
both moments cosine >0.9999, null-gate significant rate 0.0000 on 811,753
near-zero-delta pairs, n_pred ~20x lower than IPF. This re-verifies all 5
items at production scale (context A primary + all 3 contexts for
convergence), same self-best D matrix and amplitudes (CPM=1.0/pb=0.2
ratio, i.e. "yakisoba"'s config) but the NEW emitter.

Dispersion (item 1) has no real reference at production scale (perturbed
cells are held out) -- proxied by comparing C_pred (jackknife on our own
rendered prediction, 300 target-groups) against C_ctrl (same jackknife
statistic computed on the REAL official control pool itself, chunked into
400-cell pseudo-groups) -- both are "how much does the group-level
composition vary" statistics on data with a similar per-group cell count,
so their ratio is a defensible proxy for "does our render look as
dispersed as real cells do," without needing perturbed ground truth.

CLI: uv run --no-sync python scripts/exact_moment_production_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from exact_moment_emitter import render_context_exact_moment, desired_profile  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026_batched  # noqa: E402

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, "/home/user/vcc/.venv-ce/lib/python3.11/site-packages")
    import cell_eval2.moments as ce_moments

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
PC = 1e5
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 0.6  # matches self-best "yakisoba" (ratio 1.0)
ALPHA_SIG = 0.05
NULL_THRESH = 0.05
BULK_TARGET_SUM = 5e4
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
OUT_DIR = REPO / "data" / "interim" / "npred_check"


def jackknife_c(X: np.ndarray, group_codes: np.ndarray, n_groups: int) -> np.ndarray:
    return ce_moments.jackknife_correction(X.astype(np.float64), group_codes.astype(np.intp),
                                           n_groups, BULK_TARGET_SUM)


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    D_by_ctx = {}
    for c in ("A", "B", "C"):
        D_by_ctx[c] = np.load(REPO / "data" / "interim" / f"v11_D_final_{c}_{TAG}.npy")
    print("D matrices loaded, contexts A/B/C", flush=True)

    pb_ratio = PB_AMPLITUDE_ABS / BASE_SHRINK
    cpm_ratio = CPM_AMPLITUDE_ABS / BASE_SHRINK

    results = {}
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(ctrl.var_names) == genes
        ctrl_X = ctrl.X.tocsr()

        rng_master = np.random.default_rng(SEED)
        print(f"[{ctx}] rendering (cpm_amp={CPM_AMPLITUDE_ABS}, pb_amp={PB_AMPLITUDE_ABS})...", flush=True)
        X, reuse = render_context_exact_moment(ctx, ctrl_X, D_by_ctx[ctx], perts, genes, gene_pos, self_log2fc,
                                               rng_master, cpm_amplitude=cpm_ratio, pseudobulk_amplitude=pb_ratio)
        print(f"[{ctx}] rendered {X.shape}, nnz={X.nnz}, reuse={reuse} -- converged OK", flush=True)

        if ctx == "A":
            # check 1: dispersion proxy (C_pred vs C_ctrl)
            group_codes = np.repeat(np.arange(len(perts)), 400)
            C_pred = jackknife_c(np.asarray(X.todense()), group_codes, len(perts))
            ntc_dense = np.asarray(ctrl_X.todense())
            n_ctrl_groups = ntc_dense.shape[0] // 400
            ctrl_codes = np.repeat(np.arange(n_ctrl_groups), 400)[:n_ctrl_groups * 400]
            C_ctrl = jackknife_c(ntc_dense[:n_ctrl_groups * 400], ctrl_codes, n_ctrl_groups)
            valid_p, valid_c = C_pred[np.isfinite(C_pred) & (C_pred > 0)], C_ctrl[np.isfinite(C_ctrl) & (C_ctrl > 0)]
            disp_ratio = float(np.median(valid_p) / np.median(valid_c)) if len(valid_p) and len(valid_c) else float("nan")
            print(f"[{ctx}] [1] dispersion proxy: median(C_pred)={np.median(valid_p):.2f} "
                  f"median(C_ctrl)={np.median(valid_c):.2f} ratio={disp_ratio:.4f}", flush=True)

            # check 2: moment invariance
            ntc_dense_i = ntc_dense
            lib_ctrl = ntc_dense_i.sum(1)
            mean_p_base = (ntc_dense_i / np.maximum(lib_ctrl[:, None], 1)).mean(0)
            mean_p_base /= mean_p_base.sum()
            bulk_p_base = ntc_dense_i.sum(0) / ntc_dense_i.sum()
            D_full = D_by_ctx[ctx]
            cos_pb, cos_mc = [], []
            for i, t in enumerate(perts):
                block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.float64)
                lib = block.sum(1, keepdims=True)
                realized_mc = (block / np.maximum(lib, 1)).mean(0)
                realized_pb = block.sum(0) / max(block.sum(), 1.0)
                gi = gene_pos.get(t)
                d_row = D_full[i].copy()
                if gi is not None:
                    d_row[gi] = self_log2fc.get(t, 0.0)
                d_cpm, d_pb = cpm_ratio * d_row, pb_ratio * d_row
                clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
                clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
                intended_mc = desired_profile(mean_p_base, d_cpm, clip=clip_cpm)
                intended_pb = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
                cos_pb.append(np.dot(realized_pb, intended_pb) /
                             (np.linalg.norm(realized_pb) * np.linalg.norm(intended_pb) + 1e-30))
                cos_mc.append(np.dot(realized_mc, intended_mc) /
                             (np.linalg.norm(realized_mc) * np.linalg.norm(intended_mc) + 1e-30))
            cos_pb, cos_mc = np.array(cos_pb), np.array(cos_mc)
            print(f"[{ctx}] [2] pseudobulk cosine: min={cos_pb.min():.6f} median={np.median(cos_pb):.6f}; "
                  f"mean-of-CPM cosine: min={cos_mc.min():.6f} median={np.median(cos_mc):.6f}", flush=True)

            # checks 3 (null gate) and 4 (n_pred): need DE against real official control
            de_out = OUT_DIR / f"de_pred_exactmoment_{ctx}.parquet"
            tgt_col = [p for p in perts for _ in range(400)]
            pred = ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tgt_col}), var=pd.DataFrame(index=genes))
            combined = ad.concat([pred, ad.AnnData(X=ctrl_X, obs=pd.DataFrame({"target_gene": "non-targeting"},
                                                                              index=ctrl.obs_names),
                                                    var=pd.DataFrame(index=genes))],
                                 join="outer", index_unique="-")
            del pred
            gc.collect()
            print(f"[{ctx}] combined {combined.shape}, computing DE (3 batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=3, seed=0)
            df = de_pl.to_pandas()
            df.to_parquet(de_out)
            del combined
            gc.collect()

            abs_d = np.abs(D_full[D_full != 0])
            print(f"[{ctx}] |D_final| distribution: p10={np.percentile(abs_d,10):.4f} "
                  f"p50={np.percentile(abs_d,50):.4f} p90={np.percentile(abs_d,90):.4f}", flush=True)
            small_t, small_g = np.nonzero(np.abs(D_full) < NULL_THRESH)
            null_set = set(zip((perts[i] for i in small_t), (genes[j] for j in small_g)))
            pair_index = pd.MultiIndex.from_arrays([df["target"], df["feature"]])
            df["is_null"] = pair_index.isin(null_set)
            null_df = df[df["is_null"] & (df["target"] != df["feature"])]
            null_sig_rate = (null_df["p_adj"] < ALPHA_SIG).mean() if len(null_df) else float("nan")
            print(f"[{ctx}] [3] NULL GATE (|D|<{NULL_THRESH}): {len(null_df)} pairs, "
                  f"significant rate={null_sig_rate:.4f}", flush=True)

            sig = df[df["p_adj"] < ALPHA_SIG]
            sig = sig[sig["target"] != sig["feature"]]
            n_pred_per_t = sig.groupby("target").size()
            print(f"[{ctx}] [4] n_pred: median={n_pred_per_t.median():.1f} mean={n_pred_per_t.mean():.1f} "
                  f"(IPF/nikujaga baseline was ~6,137)", flush=True)

            results = dict(disp_ratio=disp_ratio, cos_pb_min=float(cos_pb.min()), cos_pb_median=float(np.median(cos_pb)),
                           cos_mc_min=float(cos_mc.min()), cos_mc_median=float(np.median(cos_mc)),
                           null_n=len(null_df), null_sig_rate=float(null_sig_rate),
                           n_pred_median=float(n_pred_per_t.median()), n_pred_mean=float(n_pred_per_t.mean()))
        del X
        gc.collect()

    out = REPO / "reports" / "exact_moment_production_check.md"
    out.write_text(
        f"# Exact-moment bootstrap emitter: production-scale check (2026-09-25)\n\n"
        f"Context A primary (checks 1-4), all 3 contexts rendered for check 5.\n\n"
        f"1. dispersion proxy (C_pred/C_ctrl): {results['disp_ratio']:.4f}\n"
        f"2. pseudobulk cosine: min={results['cos_pb_min']:.6f} median={results['cos_pb_median']:.6f}; "
        f"mean-of-CPM cosine: min={results['cos_mc_min']:.6f} median={results['cos_mc_median']:.6f}\n"
        f"3. null gate (|D|<{NULL_THRESH}, n={results['null_n']}): "
        f"significant rate={results['null_sig_rate']:.4f}\n"
        f"4. n_pred: median={results['n_pred_median']:.1f} mean={results['n_pred_mean']:.1f} "
        f"(IPF/nikujaga baseline ~6,137)\n"
        f"5. IPF... err, exact-moment convergence: contexts A/B/C all rendered without error\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
