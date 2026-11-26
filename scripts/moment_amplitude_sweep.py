"""Independent CPM/pseudobulk moment amplitude sweep (2026-09-21 user spec) --
"rho cliff" hunt.

Confirmed today (reports/dispersion_ratio_ipf_check.md): IPF's dispersion
ratio (C_pred/C_real) is 0.5691, vs ~1.0575 pre-IPF -- our emitted cells are
severely under-dispersed. A 10th-place team hit the SAME situation (their
own dispersion ratio 0.67) and did not fix dispersion at all -- they simply
lowered a single global amplitude (their VCC_ALPHA) until they landed on
"the rho cliff" (their term), reporting MSE raw 1.35 -> 0.91 from a
1.0796 -> 0.838 amplitude change. Under under-dispersion the MSE-vs
-amplitude curve is NOT a smooth quadratic and can drop sharply at some
point -- hence the FINE grid below, to avoid jumping over that cliff. Our
own dispersion (0.5691) is worse than theirs (0.67), so our cliff may sit
at a different amplitude, but the same lever should still apply.

Unlike the 10th-place team (single amplitude), we can decouple CPM and
pseudobulk (`dual_moment_emitter.render_dual_moment`'s `cpm_amplitude`/
`pseudobulk_amplitude`, added 2026-09-21) -- lower ONLY pseudobulk (what
PDS/MSE read) while holding or raising CPM (what the DE metrics read).
Dispersion itself is NOT being fixed here (paused per user decision: IPF's
FID gain 0.478->0.504 likely comes FROM this same dispersion reduction, we
don't have a working fix -- tilt_scale and floor_coef both left n_pred
unchanged -- and top teams succeed without fixing it either).

Grid: pseudobulk absolute {0.6(current),0.5,0.45,0.4,0.375,0.35,0.3,0.25}
x CPM absolute {0.6(current),1.2} = 16 points (ratios = absolute/0.6, since
D already has shrink=0.6 baked in -> ratio 1.0 = today). 1 SEED pilot
(both lines) to locate the cliff cheaply; extend the winning candidate to
3 seeds before considering a real-LB submission (single-variable: pseudobulk
amplitude only).

Per point, also computes `dispersion_ratio` (best available proxy for the
memo's "rho" -- cell_eval2 itself has no literally-named `rho`; this is
C_pred/C_real via the same delete-1 jackknife used in
reports/dispersion_ratio_ipf_check.md) on ONE rendered prediction per
config (expensive, matches amplitude_mse_sweep.py's own established
practice of not repeating it per-seed).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/moment_amplitude_sweep.py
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
from amplitude_mse_sweep import n_pred_vec, dispersion_ratio  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

PC = 1e5
ALPHA_SIG = 0.05
SEEDS = [int(s) for s in os.environ.get("MAS_SEEDS", "111101").split(",")]
LINES = os.environ.get("MAS_LINES", "Jurkat,RPE1").split(",")
FUSION_CFG = "v5_k562w3"
BASE_SHRINK = 0.6  # D already has this baked in upstream -- ratio 1.0 = today
PB_ABS = [0.6, 0.5, 0.45, 0.4, 0.375, 0.35, 0.3, 0.25]
CPM_ABS = [0.6, 1.2]
# (cpm_amplitude_ratio, pseudobulk_amplitude_ratio, name) -- name carries
# the ABSOLUTE values (matching the memo's own convention) for readability.
CONFIGS = [
    (cpm_abs / BASE_SHRINK, pb_abs / BASE_SHRINK, f"cpm{cpm_abs:g}_pb{pb_abs:g}")
    for cpm_abs in CPM_ABS for pb_abs in PB_ABS
]
OUT_CSV = REPO / "reports" / "moment_amplitude_sweep.csv"
DISP_CSV = REPO / "reports" / "moment_amplitude_sweep_dispersion.csv"


def sign_acc_and_npred(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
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

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, cn, s) in done for _, _, cn in CONFIGS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "moment_amplitude_sweep"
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

        D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
        n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()
        zp = zr.ZRampParams()
        D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        del D_z, D, n_real_est
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
        print(f"[{LINE}] D_final ready (shared across all amplitude configs), n_hat_mean={diag['n_hat_mean']:.1f}",
              flush=True)

        disp_rows = []
        if DISP_CSV.exists():
            disp_rows = pd.read_csv(DISP_CSV).to_dict("records")
        disp_done = {(r["line"], r["config"]) for r in disp_rows}

        for cpm_amp, pb_amp, cname in CONFIGS:
            if all((LINE, cname, s) in done for s in SEEDS):
                continue

            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, seed,
                                          cpm_amplitude=cpm_amp, pseudobulk_amplitude=pb_amp)
                if (LINE, cname) not in disp_done:
                    dr = dispersion_ratio(pred, real, targets)
                    disp_rows.append(dict(line=LINE, config=cname, cpm_amplitude=cpm_amp,
                                          pseudobulk_amplitude=pb_amp, dispersion_ratio=dr))
                    pd.DataFrame(disp_rows).to_csv(DISP_CSV, index=False)
                    disp_done.add((LINE, cname))
                    print(f"  [{LINE}] {cname}: dispersion_ratio={dr:.4f}", flush=True)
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

                row = dict(line=LINE, config=cname, cpm_amplitude=cpm_amp, pseudobulk_amplitude=pb_amp, seed=seed,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"),
                           mse_raw=raw.get("expr_mse_unbiased_raw"),
                           mse_capped_raw=raw.get("expr_mse_unbiased_capped_raw"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           **sa)
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} mse_raw={row['mse_raw']} fid={row['fid_raw']:.4f} "
                      f"reach={row['reach_raw']:.4f} jac={row['jac_raw']:.4f} "
                      f"n_pred={row['n_pred_median']:.1f} n_real={row['n_real_median']:.1f}", flush=True)
        del D_final
        gc.collect()
        del real, ctrl_X
        gc.collect()

    print("\ndone.", flush=True)


if __name__ == "__main__":
    main()
