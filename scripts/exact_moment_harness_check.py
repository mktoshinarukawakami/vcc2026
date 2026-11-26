"""Exact-moment bootstrap emitter: harness validation (2026-09-25).

Fast Jurkat-scale check before spending a production-scale run -- same 5
items the user specified, adapted to harness scale (item 5, 3-context
convergence, is production-only and checked separately once this passes).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/exact_moment_harness_check.py
"""
from __future__ import annotations

import gc
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec, dispersion_ratio  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from exact_moment_emitter import render_exact_moment, desired_profile  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
ALPHA_SIG = 0.05
PB_AMPLITUDE_ABS = 0.2
PB_AMPLITUDE_RATIO = PB_AMPLITUDE_ABS / 0.6
CPM_AMPLITUDE = 1.0  # matches self-best "yakisoba"


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    REAL_PATH = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
    WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "exact_moment_check"
    WORK.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    target_ens = [to_ens(t) for t in targets]
    t_pos = {t: i for i, t in enumerate(targets)}
    self_log2fc = brt.load_orion_self_log2fc(targets)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)
    mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
    base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
    lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

    pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                               [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
    prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
            for r in pairs_df.to_dict("records")
            if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]

    D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
    n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    del D_raw
    gc.collect()
    zp = zr.ZRampParams()
    D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
    D_final = np.clip(D_z, -lfc_bound, lfc_bound)
    del D_z, D
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print(f"[{LINE}] D_final ready, n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

    print("rendering with exact-moment emitter...", flush=True)
    pred = render_exact_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                               cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO)

    # check 1: dispersion ratio
    dr = dispersion_ratio(pred, real, targets)
    print(f"  [1] dispersion_ratio: {dr:.4f} (pre-IPF reference ~1.0575, IPF was 0.5691)", flush=True)

    # check 2: pseudobulk / mean-of-CPM invariance vs intended target
    ntc_mask_p = (pred.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X_p = np.asarray(pred.X[ntc_mask_p].todense(), dtype=np.float64)
    mean_p_base = (ntc_X_p / np.maximum(ntc_X_p.sum(1, keepdims=True), 1)).mean(0)
    mean_p_base /= mean_p_base.sum()
    bulk_p_base = ntc_X_p.sum(0) / ntc_X_p.sum()

    cos_pb, cos_mc = [], []
    for i, t in enumerate(targets):
        n = int((pred.obs["target_gene"] == t).sum())
        if n == 0:
            continue
        mask_t = (pred.obs["target_gene"] == t).to_numpy()
        block = np.asarray(pred.X[mask_t].todense(), dtype=np.float64)
        lib = block.sum(1, keepdims=True)
        realized_mc = (block / np.maximum(lib, 1)).mean(0)
        realized_pb = block.sum(0) / max(block.sum(), 1.0)

        gi = gene_pos.get(t)
        d_row = D_final[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_cpm = CPM_AMPLITUDE * d_row
        d_pb = PB_AMPLITUDE_RATIO * d_row
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        intended_mc = desired_profile(mean_p_base, d_cpm, clip=clip_cpm)
        intended_pb = desired_profile(bulk_p_base, d_pb, clip=clip_pb)

        cos_pb.append(np.dot(realized_pb, intended_pb) /
                     (np.linalg.norm(realized_pb) * np.linalg.norm(intended_pb) + 1e-30))
        cos_mc.append(np.dot(realized_mc, intended_mc) /
                     (np.linalg.norm(realized_mc) * np.linalg.norm(intended_mc) + 1e-30))
    cos_pb, cos_mc = np.array(cos_pb), np.array(cos_mc)
    print(f"  [2] pseudobulk cosine: min={cos_pb.min():.6f} median={np.median(cos_pb):.6f}", flush=True)
    print(f"      mean-of-CPM cosine: min={cos_mc.min():.6f} median={np.median(cos_mc):.6f}", flush=True)

    # checks 3 (null gate, MOST IMPORTANT) and 4 (n_pred): need DE
    pp = WORK / "pred.h5ad"
    pred.write_h5ad(pp)
    del pred
    gc.collect()
    run_dir = WORK / "run"
    beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL_PATH), "-o", str(run_dir),
                 "--preset", "vcc2026", "--pert-col", "target_gene",
                 "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    pp.unlink()
    shutil.rmtree(run_dir, ignore_errors=True)

    # 2026-09-25: D_final is DENSE after ctrl_cov_deflate/gram_deflate/
    # anti_share/norm_restore (dense linear-algebra ops turn the originally
    # -sparse vote output into small-residual-everywhere) -- exact D==0
    # essentially never happens, so "null" must be a MAGNITUDE threshold,
    # not exact zero. Print the distribution first to pick one empirically.
    abs_d = np.abs(D_final[D_final != 0])
    print(f"  |D_final| nonzero-entry distribution: p10={np.percentile(abs_d,10):.4f} "
          f"p50={np.percentile(abs_d,50):.4f} p90={np.percentile(abs_d,90):.4f} "
          f"p99={np.percentile(abs_d,99):.4f}", flush=True)
    NULL_THRESH = 0.05
    df = dp.to_pandas()
    small_t, small_g = np.nonzero(np.abs(D_final) < NULL_THRESH)
    null_set = set(zip((targets[i] for i in small_t), (genes[j] for j in small_g)))
    pair_index = pd.MultiIndex.from_arrays([df["target"], df["feature"]])
    df["is_null"] = pair_index.isin(null_set)
    null_df = df[df["is_null"] & (df["target"] != df["feature"])]
    print(f"  null-gate threshold |D_final|<{NULL_THRESH}: {len(null_set)}/{D_final.size} "
          f"(target,gene) pairs qualify", flush=True)
    null_sig_rate = (null_df["p_adj"] < ALPHA_SIG).mean() if len(null_df) else float("nan")
    print(f"  [3] NULL GATE (delta=0 genes): {len(null_df)} pairs, "
          f"significant rate={null_sig_rate:.4f} (want near 0, or <= alpha={ALPHA_SIG})", flush=True)

    sig = df[df["p_adj"] < ALPHA_SIG]
    sig = sig[sig["target"] != sig["feature"]]
    n_pred_per_t = sig.groupby("target").size()
    print(f"  [4] n_pred: median={n_pred_per_t.median():.1f} mean={n_pred_per_t.mean():.1f} "
          f"(dual-moment/IPF baseline was ~590-622 on this same line/config)", flush=True)

    out = REPO / "reports" / "exact_moment_harness_check.md"
    out.write_text(
        f"# Exact-moment bootstrap emitter: harness check ({LINE}, 2026-09-25)\n\n"
        f"1. dispersion_ratio: {dr:.4f} (pre-IPF ref ~1.0575, IPF was 0.5691)\n"
        f"2. pseudobulk cosine: min={cos_pb.min():.6f} median={np.median(cos_pb):.6f}; "
        f"mean-of-CPM cosine: min={cos_mc.min():.6f} median={np.median(cos_mc):.6f}\n"
        f"3. null gate significant rate (delta=0 genes, n={len(null_df)}): {null_sig_rate:.4f}\n"
        f"4. n_pred: median={n_pred_per_t.median():.1f} mean={n_pred_per_t.mean():.1f}\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
