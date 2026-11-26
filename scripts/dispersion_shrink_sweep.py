"""Problem 2 (2026-09-26 user spec): "station hotel"'s FID/REACH regression
is hypothesized to come from dispersion 1.4 (over-dispersed vs the ~1.06
pre-IPF/real reference) costing detection power -- fewer genes reach
significance even where they should. Sweeps the new `disp_shrink` dial in
exact_moment_emitter.exact_moment_counts (1.0 = full real bootstrap
dispersion/no change, <1.0 blends each cell toward the target group's own
mean profile before the moment solve, reducing dispersion) across a grid,
measuring at each point (no real reference needed):
  - dispersion_ratio (vs real NTC-derived reference, same metric used
    throughout this investigation)
  - null gate significant rate (near-zero-delta genes, want ~0)
  - n_pred distribution (median/mean per target)
Goal: find the point that maximizes n_pred while keeping the null gate
near 0 -- between IPF's 0.57 (over-calling, null gate presumably elevated
too) and the current exact-moment 1.4 (under-calling).

Uses the ALREADY-FIXED exact_moment_emitter (repair_bulk_totals +
row-preserving round, problem 1's fix, verified separately in
reports/exact_moment_harness_check.md and diff_space_moment_check.md).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/dispersion_shrink_sweep.py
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
from exact_moment_emitter import render_exact_moment  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
ALPHA_SIG = 0.05
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
NULL_THRESH = 0.05
GRID = [1.0, 0.85, 0.7, 0.55, 0.4, 0.25]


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
    WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "disp_shrink_sweep"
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
    max_abs_d = np.abs(D_final).max(axis=1)  # per-target perturbation strength

    results = []
    for gamma in GRID:
        print(f"\n=== disp_shrink={gamma} ===", flush=True)
        pred = render_exact_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                   cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                   disp_shrink=gamma)
        dr = dispersion_ratio(pred, real, targets)
        print(f"  dispersion_ratio: {dr:.4f}", flush=True)

        pp = WORK / f"pred_g{gamma}.h5ad"
        pred.write_h5ad(pp)
        del pred
        gc.collect()
        run_dir = WORK / f"run_g{gamma}"
        beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL_PATH), "-o", str(run_dir),
                     "--preset", "vcc2026", "--pert-col", "target_gene",
                     "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
        dp = pl.read_parquet(run_dir / "de_pred.parquet")
        pp.unlink()
        shutil.rmtree(run_dir, ignore_errors=True)
        df = dp.to_pandas()

        small_t, small_g = np.nonzero(np.abs(D_final) < NULL_THRESH)
        null_set = set(zip((targets[i] for i in small_t), (genes[j] for j in small_g)))
        pair_index = pd.MultiIndex.from_arrays([df["target"], df["feature"]])
        df["is_null"] = pair_index.isin(null_set)
        null_df = df[df["is_null"] & (df["target"] != df["feature"])]
        null_sig_rate = (null_df["p_adj"] < ALPHA_SIG).mean() if len(null_df) else float("nan")

        sig = df[df["p_adj"] < ALPHA_SIG]
        sig = sig[sig["target"] != sig["feature"]]
        n_pred_per_t = sig.groupby("target").size().reindex(targets, fill_value=0)

        print(f"  null gate (n={len(null_df)}): significant rate={null_sig_rate:.4f}", flush=True)
        print(f"  n_pred: median={n_pred_per_t.median():.1f} mean={n_pred_per_t.mean():.1f}", flush=True)

        # n_pred vs |delta| (perturbation strength) relationship + plateau check
        strength_bins = pd.qcut(pd.Series(max_abs_d, index=targets), q=4, duplicates="drop")
        by_strength = n_pred_per_t.groupby(strength_bins, observed=True).agg(["median", "mean", "max"])
        print(f"  n_pred by |D_final| quartile (weakest->strongest):\n{by_strength}", flush=True)

        results.append(dict(disp_shrink=gamma, dispersion_ratio=dr, null_sig_rate=float(null_sig_rate),
                            null_n=len(null_df), n_pred_median=float(n_pred_per_t.median()),
                            n_pred_mean=float(n_pred_per_t.mean()),
                            n_pred_p90=float(n_pred_per_t.quantile(0.9))))
        del dp, df
        gc.collect()

    rdf = pd.DataFrame(results)
    print("\n=== SUMMARY ===", flush=True)
    print(rdf.to_string(index=False), flush=True)
    out = REPO / "reports" / "dispersion_shrink_sweep.csv"
    rdf.to_csv(out, index=False)
    print(f"\nwritten {out}", flush=True)

    out_md = REPO / "reports" / "dispersion_shrink_sweep.md"
    out_md.write_text(
        f"# Problem 2: dispersion-shrink sweep ({LINE}, 2026-09-26)\n\n"
        f"exact_moment_emitter's new `disp_shrink` dial (1.0=full real bootstrap "
        f"dispersion, unchanged; <1.0 blends toward the group mean profile before "
        f"the moment solve). Fixed emitter (repair_bulk_totals) used throughout.\n\n"
        f"{rdf.to_markdown(index=False)}\n"
    )
    print(f"written {out_md}", flush=True)


if __name__ == "__main__":
    main()
