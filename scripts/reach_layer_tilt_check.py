"""REACH recovery via layer-separated tilt (2026-09-24 user spec).

Diagnosis confirmed (reports/reach_rank_correlation_check.md): sign purity
among the jointly-significant set dropped 0.745 (pre-IPF) -> 0.585 (IPF),
driven by IPF's newly-called genes (the ~8x n_modelsig expansion) landing
near chance accuracy -- not fixable (source information ceiling, per user).

FID is order-independent (total significant-set sign-match count); REACH is
entirely order-dependent (purity of the p-value-ranked PREFIX). So: keep
the new calls (preserves FID's coverage / n_pred) but push them to the BACK
of the p-value ranking (larger p-values, still <0.05) so REACH's front-of
-ranking purity recovers toward the pre-IPF ~0.745 level.

Layers defined from OUR OWN model only (no real labels):
  layer 1: (target, gene) significant under BOTH render_light (pre-IPF) AND
           render_dual_moment (IPF) -- keep full IPF separation (tilt_scale=1)
  layer 2: significant under render_dual_moment ONLY (newly IPF-significant)
           -- dampen tilt (tilt_scale=0) for these specific entries only,
           via `render_dual_moment`'s new per-(target,gene) tilt_scale array
           support (dual_moment_emitter.py, 2026-09-24) -- NOT the earlier
           rejected bulk_keep_mask (which overrode the bulk TARGET itself
           for thousands of genes at once and broke PDS, see
           [[hard-cap-rejected]]). This only dampens the tilt CORRECTION
           STRENGTH for a targeted subset; the column-rescale step that
           pins each gene's CPM mean to p_i is unconditional regardless of
           tilt_scale, so PDS/MSE should still be unaffected (same
           reasoning validated by the earlier global tilt_scale=0.5 test,
           cosine ~0.99999 vs baseline).

Checks (per user instruction):
  1. PDS/MSE unchanged (group mean untouched)
  2. n_pred maintained (layer 2 still clears the BH line)
  3. front-of-ranking purity (top-K by p-value, pooled) recovers toward 0.745
  4. REACH raw change

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/reach_layer_tilt_check.py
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
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from promoter_override_sweep import render_light  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SEED = 111101
ALPHA = 0.05
TOPK_LIST = [10, 20, 50, 100]


def render_and_de(render_fn, real, targets, genes, gene_pos, D_final, self_log2fc, seed, work, label, **kwargs):
    pred = render_fn(real, targets, genes, gene_pos, D_final, self_log2fc, seed, **kwargs)
    pp = work / f"pred_{label}.h5ad"
    pred.write_h5ad(pp)
    del pred
    gc.collect()
    run_dir = work / f"run_{label}"
    beb.run_cli(["run", "-ap", str(pp), "-ar", str(REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"),
                 "-o", str(run_dir), "--preset", "vcc2026", "--pert-col", "target_gene",
                 "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
    return pp, run_dir


def score_and_cleanup(label, pp, run_dir, real_path):
    scored = beb.score_against_bundle(label, pp, real_path, BUNDLE,
                                      REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "reach_layer_tilt")
    raw = rtb.read_raw_mse(run_dir)
    raw.update(rpt.read_raw_extra(run_dir))

    def sv(m):
        s = scored[scored["metric"] == m]
        return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

    result = dict(pds=sv("pds_cosine"), reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                 fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"))
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    pp.unlink()
    shutil.rmtree(run_dir, ignore_errors=True)
    return result, dp


def topk_purity(dp: pl.DataFrame, dr: pl.DataFrame, ks: list[int]) -> dict[int, float]:
    """Pooled purity of the top-K (by p_adj ascending) genes per target, pooled
    across all targets -- own-gene excluded, restricted to genes real ALSO
    calls significant (matches REACH's 'adjudicated' ranking pool)."""
    j = (dp.select(["target", "feature", "log2_fold_change", "p_adj"])
         .rename({"log2_fold_change": "lp", "p_adj": "pp"})
         .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
               .rename({"log2_fold_change": "lr", "p_adj": "pr"}),
               on=["target", "feature"], how="inner")
         .filter(pl.col("pr") < ALPHA)
         .filter(pl.col("feature") != pl.col("target")))
    df = j.to_pandas().sort_values(["target", "pp"])
    out = {}
    for k in ks:
        top = df.groupby("target").head(k)
        sign_match = np.sign(top["lp"]) == np.sign(top["lr"])
        out[k] = float(sign_match.mean())
    return out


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
    WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "reach_layer_tilt"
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
    del D_z
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print(f"[{LINE}] D_final ready, n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

    print("=== render_light (pre-IPF, for layer definition) ===", flush=True)
    pp, run_dir = render_and_de(render_light, real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                WORK, "light")
    dp_light = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    pp.unlink()
    shutil.rmtree(run_dir, ignore_errors=True)
    sig_light = set(dp_light.filter(pl.col("p_adj") < ALPHA).select(["target", "feature"]).iter_rows())
    print(f"  render_light significant pairs: {len(sig_light)}", flush=True)

    print("=== render_dual_moment (IPF, before layer tilt) ===", flush=True)
    pp, run_dir = render_and_de(render_dual_moment, real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                WORK, "ipf_before")
    result_before, dp_before = score_and_cleanup("before", pp, run_dir, REAL_PATH)
    sig_ipf = set(dp_before.filter(pl.col("p_adj") < ALPHA).select(["target", "feature"]).iter_rows())
    n_pred_before = dp_before.filter(pl.col("p_adj") < ALPHA).filter(pl.col("feature") != pl.col("target")) \
        .group_by("target").len()["len"].median()
    layer2 = sig_ipf - sig_light
    print(f"  IPF significant pairs: {len(sig_ipf)}, layer1(kept)={len(sig_ipf & sig_light)}, "
          f"layer2(new)={len(layer2)}", flush=True)
    purity_before = topk_purity(dp_before, dr, TOPK_LIST)
    print(f"  before: pds={result_before['pds']:.4f} reach_raw={result_before['reach_raw']:.4f} "
          f"n_pred_med={n_pred_before:.1f} topk_purity={purity_before}", flush=True)

    # build per-target-per-gene tilt_scale matrix: 1.0 default, 0.0 for layer2
    T, G = len(targets), len(genes)
    tilt_matrix = np.ones((T, G))
    t_idx = {t: i for i, t in enumerate(targets)}
    g_idx = {g: i for i, g in enumerate(genes)}
    n_masked = 0
    for tgt, feat in layer2:
        ti, gi = t_idx.get(tgt), g_idx.get(feat)
        if ti is not None and gi is not None:
            tilt_matrix[ti, gi] = 0.0
            n_masked += 1
    print(f"tilt_matrix: {n_masked}/{len(layer2)} layer2 pairs mapped to tilt_scale=0", flush=True)

    print("=== render_dual_moment (IPF, WITH layer2 tilt dampened) ===", flush=True)
    pp, run_dir = render_and_de(render_dual_moment, real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                WORK, "ipf_after", tilt_scale=tilt_matrix)
    result_after, dp_after = score_and_cleanup("after", pp, run_dir, REAL_PATH)
    n_pred_after = dp_after.filter(pl.col("p_adj") < ALPHA).filter(pl.col("feature") != pl.col("target")) \
        .group_by("target").len()["len"].median()
    purity_after = topk_purity(dp_after, dr, TOPK_LIST)
    print(f"  after: pds={result_after['pds']:.4f} reach_raw={result_after['reach_raw']:.4f} "
          f"n_pred_med={n_pred_after:.1f} topk_purity={purity_after}", flush=True)

    out = REPO / "reports" / "reach_layer_tilt_check.md"
    lines = ["# REACH recovery via layer-separated tilt (2026-09-24)\n",
             f"Jurkat, {FUSION_CFG}, same D_final/seed. Layer2 = IPF-newly-significant "
             f"(target,gene) pairs ({len(layer2)}/{len(sig_ipf)}), tilt_scale set to 0 for "
             "those entries only (per-(target,gene) array), tilt_scale=1 elsewhere.\n",
             f"\n## before (uniform tilt_scale=1)\n",
             f"pds={result_before['pds']:.4f}, reach_raw={result_before['reach_raw']:.4f}, "
             f"fid_raw={result_before['fid_raw']:.4f}, n_pred_median={n_pred_before:.1f}",
             f"topk_purity: {purity_before}",
             f"\n## after (layer2 tilt_scale=0)\n",
             f"pds={result_after['pds']:.4f}, reach_raw={result_after['reach_raw']:.4f}, "
             f"fid_raw={result_after['fid_raw']:.4f}, n_pred_median={n_pred_after:.1f}",
             f"topk_purity: {purity_after}",
             f"\n**Delta: dPDS={result_after['pds']-result_before['pds']:+.4f} "
             f"dREACH={result_after['reach_raw']-result_before['reach_raw']:+.4f} "
             f"dFID={result_after['fid_raw']-result_before['fid_raw']:+.4f} "
             f"dn_pred={n_pred_after-n_pred_before:+.1f}**"]
    out.write_text("\n".join(lines) + "\n")
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
