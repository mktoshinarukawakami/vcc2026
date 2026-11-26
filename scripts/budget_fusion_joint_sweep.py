"""Joint call-budget x fusion-mechanism sweep (2026-09-19 user spec).

The two pending items interact and must be judged together, not separately:
weighted-average fusion (reports/fusion_mechanism_check.md) shrinks |delta|
amplitude relative to sign-vote (a disagreeing source pulls the average
toward zero; a sign-vote's majority-agreement gate does not) -> changes
`need` (how much z-ramp amplification each gene requires) -> changes the
z-ramp-selected `n_hat` and hence n_pred. So the optimal call-budget
multiplier is expected to differ by fusion mechanism, and testing budget
alone (holding fusion at "vote") would not generalize to a "wmean" adoption
decision, or vice versa.

Motivation (reports/npred_jac_inversion.md): our EXACT re-scored production
n_pred (~5,100-6,150/target) is ~25-100x the memo-implied real reference
(~50-240/target). `de_direction_fidelity_yield_raw = k / max(n_pred, n_conf)`
-- with n_pred this oversized, FID's denominator is pinned to n_pred, not
n_conf, diluting fidelity by roughly the same factor as the overcall. A top
team cut budget 2400->600 (4x) for +0.041 across the 4 DE metrics, PDS
0.7247->0.7623; our overcall is much larger, so a bigger cut is plausible.
The z-ramp ranking-exponent sweep (reports/zramp_alpha_sweep.md) was flat --
plausibly because budget was so oversized that WHICH marginal genes fill it
didn't matter; worth re-testing at a smaller budget once this sweep lands.

6 configs (2 fusion x 3 budget -- narrowed from the requested 2x4=8 per
budget being reduced to 3 points, current/1-10/1-25, when asked to trim):
  fusion:  vote  = v5_k562w3 (combine_vote, current production)
           wmean = v10_weightedmean_w312 (combine_weighted_mean, same 3:1:1 weights)
  budget:  b1    = ramp_mult x1.0   (current)
           b10   = ramp_mult x0.10  (~1/10)
           b25   = ramp_mult x0.04  (~1/25)
(Harness-scale n_pred will NOT numerically match production's 5,100-6,150 --
Jurkat/RPE1's own gene panel/cell-count scale differs from the real
400-cell/target competition contexts -- the ramp_mult MULTIPLIERS are what's
held comparable to the requested 1/4,1/10,1/25 cut; this script measures and
reports the harness's own resulting n_pred/n_real directly rather than
assuming the absolute production numbers transfer.)

D construction differs ONLY by fusion (built once per line x fusion, reused
across all 3 budget levels); z-ramp is recomputed per budget level with a
FIXED zramp seed (rpt.ZRAMP_SEED, matching every other sweep this session --
only render_dual_moment's seed varies across the 3 render seeds).

Reports per (line, config): all 6 scored metrics (avg_score, pds_cosine,
nmae, fid_raw, reach_raw, jac_raw), exact n_pred/n_real (own-gene-excluded,
median across targets, read directly from de_pred.parquet / the line's
cached real de.parquet), |D_raw| amplitude distribution per fusion
(median/p90/p99 over nonzero entries), and lfc_p99/bound from z-ramp's own
diagnostics.

Jurkat + RPE1 only (H1 excluded -- see reports/h1_harness_validation.md).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/budget_fusion_joint_sweep.py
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
from dual_moment_emitter import render_dual_moment  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

PC = 1e5
ALPHA_SIG = 0.05
SEEDS = [int(s) for s in os.environ.get("BFJ_SEEDS", "111101,222202,333303").split(",")]
LINES = os.environ.get("BFJ_LINES", "Jurkat,RPE1").split(",")
FUSIONS = [("vote", "v5_k562w3"), ("wmean", "v10_weightedmean_w312")]
BUDGETS = [("b1", 1.0), ("b10", 0.10), ("b25", 0.04)]
BASE_RAMP_MULT = 1.75
OUT_CSV = REPO / "reports" / "budget_fusion_joint_sweep.csv"
DELTA_DIST_CSV = REPO / "reports" / "budget_fusion_joint_sweep_delta_dist.csv"


def sign_acc_and_npred(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")

    # exact n_pred: own-gene-excluded significant call count per target,
    # median across targets -- matches de_sig_jaccard's convention (#172)
    pred_sig = dp.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    pred_sig = pred_sig.filter(pl.col("feature") != pl.col("tens"))
    n_pred_per_t = pred_sig.group_by("target").len()["len"].to_numpy()
    real_sig = dr.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    real_sig = real_sig.filter(pl.col("feature") != pl.col("tens"))
    n_real_per_t = real_sig.group_by("target").len()["len"].to_numpy()

    j = (dp.select(["target", "feature", "log2_fold_change", "p_adj"])
         .rename({"log2_fold_change": "lp", "p_adj": "pap"})
         .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
               .rename({"log2_fold_change": "lr", "p_adj": "par"}),
               on=["target", "feature"], how="inner")
         .filter(pl.col("par") < ALPHA_SIG))
    j = j.filter(pl.col("lp").is_not_null() & pl.col("lp").is_not_nan() & (pl.col("lp") != 0)
                 & pl.col("lr").is_not_null() & pl.col("lr").is_not_nan() & (pl.col("lr") != 0))
    j = j.with_columns(tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    j = j.filter(pl.col("feature") != pl.col("tens"))
    corr = (np.sign(j["lp"].to_numpy()) == np.sign(j["lr"].to_numpy()))
    sig = (j["pap"] < ALPHA_SIG).to_numpy()
    return dict(sign_acc_modelsig=float(corr[sig].mean()) if sig.any() else float("nan"),
                n_modelsig=int(sig.sum()),
                n_pred_median=float(np.median(n_pred_per_t)) if n_pred_per_t.size else 0.0,
                n_real_median=float(np.median(n_real_per_t)) if n_real_per_t.size else 0.0)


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

    rows, dist_rows = [], []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)
    if DELTA_DIST_CSV.exists():
        dist_rows = pd.read_csv(DELTA_DIST_CSV).to_dict("records")

    all_configs = [(f"{fname}_{bname}", fcfg, bmult) for fname, fcfg in FUSIONS for bname, bmult in BUDGETS]

    for LINE in LINES:
        if all((LINE, cn, s) in done for cn, _, _ in all_configs for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "budget_fusion_joint_sweep"
        WORK.mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(REAL)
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
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

        for fname, fcfg in FUSIONS:
            if all((LINE, f"{fname}_{bname}", s) in done for bname, _ in BUDGETS for s in SEEDS):
                continue
            D, D_raw = build_D_variant(fcfg, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
            nz = np.abs(D_raw[D_raw != 0])
            dist_rows.append(dict(line=LINE, fusion=fname,
                                  median=float(np.median(nz)) if nz.size else 0.0,
                                  p90=float(np.percentile(nz, 90)) if nz.size else 0.0,
                                  p99=float(np.percentile(nz, 99)) if nz.size else 0.0,
                                  n_nonzero=int(nz.size)))
            pd.DataFrame(dist_rows).to_csv(DELTA_DIST_CSV, index=False)
            print(f"  [{LINE}] {fname} |D_raw| nonzero: median={np.median(nz):.4f} p90={np.percentile(nz,90):.4f} "
                  f"p99={np.percentile(nz,99):.4f}", flush=True)
            n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
            del D_raw
            gc.collect()

            for bname, bmult in BUDGETS:
                cname = f"{fname}_{bname}"
                if all((LINE, cname, s) in done for s in SEEDS):
                    continue
                zp = zr.ZRampParams(ramp_mult=BASE_RAMP_MULT * bmult)
                D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp,
                                                    rpt.ZRAMP_SEED)
                D_final = np.clip(D_z, -lfc_bound, lfc_bound)
                del D_z
                for ti, gi, dist in prom:
                    D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
                print(f"    [{LINE}] {cname}: n_hat_mean={diag['n_hat_mean']:.1f} "
                      f"k_selected_mean={diag['k_selected_mean']:.1f} lfc_p99_ratio={diag['lfc_p99_ratio']:.4f}",
                      flush=True)

                for seed in SEEDS:
                    if (LINE, cname, seed) in done:
                        continue
                    pred = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, seed)
                    pp = WORK / f"pred_{cname}_s{seed}.h5ad"
                    pred.write_h5ad(pp)
                    del pred
                    gc.collect()
                    try:
                        import ctypes
                        ctypes.CDLL("libc.so.6").malloc_trim(0)
                    except Exception:
                        pass
                    run_dir = WORK / f"run_{cname}_s{seed}"
                    beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL), "-o", str(run_dir),
                                 "--preset", "vcc2026", "--pert-col", "target_gene",
                                 "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
                    sa = sign_acc_and_npred(run_dir, to_ens)
                    scored = beb.score_against_bundle(f"{cname}_s{seed}", pp, REAL, BUNDLE, WORK)
                    raw = rtb.read_raw_mse(run_dir)
                    raw.update(rpt.read_raw_extra(run_dir))
                    pp.unlink()
                    shutil.rmtree(run_dir, ignore_errors=True)

                    def sv(m):
                        s = scored[scored["metric"] == m]
                        return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                    row = dict(line=LINE, config=cname, fusion=fname, budget=bname, budget_mult=bmult, seed=seed,
                               avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                               nmae=sv("de_wilcoxon_lfc_nmae"),
                               fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                               reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                               jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                               lfc_p99_ratio=diag["lfc_p99_ratio"], lfc_bound=diag["lfc_bound"],
                               n_hat_mean=diag["n_hat_mean"], k_selected_mean=diag["k_selected_mean"],
                               **sa)
                    rows.append(row)
                    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                    print(f"      [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                          f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                          f"jac={row['jac_raw']:.4f} n_pred={row['n_pred_median']:.1f} "
                          f"n_real={row['n_real_median']:.1f}", flush=True)
                del D_final
                gc.collect()
            del D, n_real_est
            gc.collect()
        del real, ctrl_X
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        print(f"\n[{LINE}]")
        for cname, _, _ in all_configs:
            g = d[d.config == cname].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {cname:14s} avg={g.avg_score:.4f} pds={g.pds_cosine:.4f} nmae={g.nmae:.4f} "
                  f"fid={g.fid_raw:.4f} reach={g.reach_raw:.4f} jac={g.jac_raw:.4f} "
                  f"n_pred={g.n_pred_median:.1f} n_real={g.n_real_median:.1f}")


if __name__ == "__main__":
    main()
