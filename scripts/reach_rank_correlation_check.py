"""REACH root-cause check: does IPF decouple p-value rank from |lfc| rank
within the significant set? (2026-09-24 user spec)

REACH (`cell_eval2.metrics.direction._rank_p` / `_purity_curve`) ranks genes
by P-VALUE (ascending), not |lfc|, then finds the deepest p-value-ranked
prefix whose cumulative sign-purity still clears 0.9 (REACH_PURITY_FLOOR).
If a render's p-values are NOT a clean function of true effect size --
e.g. because IPF's dispersion ratio is 0.569 (severely under-dispersed,
reports/dispersion_ratio_ipf_check.md), giving small-effect genes
artificially tight variance and hence artificially small p-values -- genes
with small/wrong-signed effects contaminate the FRONT of the p-value
ranking, capping purity (and REACH) shallow. Pre-IPF (render_light,
dispersion ~1.0575) should preserve real NB/Poisson noise scaling, keeping
p-value rank a cleaner proxy for |lfc| rank.

Compares, same D (v5_k562w3), same Jurkat harness, same seed:
  render_light (pre-IPF) vs render_dual_moment (current IPF)
Per target, per-gene Spearman rank correlation between rank(p_adj) and
rank(-|lfc|) -- restricted to genes where BOTH real and pred call p_adj <
0.05 (the "adjudicated" pool REACH's raw form uses), matching REACH's own
scored ranking pool as closely as practical without re-implementing it.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/reach_rank_correlation_check.py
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
from scipy.stats import spearmanr  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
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
SEED = 111101
ALPHA = 0.05


def rank_correlation(run_dir: Path) -> pd.DataFrame:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    j = (dp.select(["target", "feature", "log2_fold_change", "p_adj"])
         .rename({"log2_fold_change": "lp", "p_adj": "pp"})
         .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
               .rename({"log2_fold_change": "lr", "p_adj": "pr"}),
               on=["target", "feature"], how="inner")
         .filter((pl.col("pr") < ALPHA) & (pl.col("pp") < ALPHA))
         .filter(pl.col("feature") != pl.col("target")))
    df = j.to_pandas()
    rows = []
    for t, g in df.groupby("target"):
        if len(g) < 5:
            continue
        rho_p_lfc, _ = spearmanr(g["pp"], -g["lp"].abs())  # small p_adj should pair with large |lfc|
        sign_match = np.sign(g["lp"]) == np.sign(g["lr"])
        rows.append(dict(target=t, n=len(g), rho_p_vs_abslfc=rho_p_lfc,
                         purity=float(sign_match.mean())))
    return pd.DataFrame(rows)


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
    WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "reach_rank_check"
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

    results = {}
    for label, render_fn in [("pre_ipf_render_light", render_light), ("ipf_dual_moment", render_dual_moment)]:
        print(f"rendering with {label}...", flush=True)
        pred = render_fn(real, targets, genes, gene_pos, D_final, self_log2fc, SEED)
        pp = WORK / f"pred_{label}.h5ad"
        pred.write_h5ad(pp)
        del pred
        gc.collect()
        run_dir = WORK / f"run_{label}"
        beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL_PATH), "-o", str(run_dir),
                     "--preset", "vcc2026", "--pert-col", "target_gene",
                     "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
        rc = rank_correlation(run_dir)
        results[label] = rc
        pp.unlink()
        shutil.rmtree(run_dir, ignore_errors=True)
        print(f"  {label}: n_targets={len(rc)} median_rho={rc['rho_p_vs_abslfc'].median():.4f} "
              f"mean_purity={rc['purity'].mean():.4f}", flush=True)

    out = REPO / "reports" / "reach_rank_correlation_check.md"
    lines = ["# REACH rank-correlation check: p-value rank vs |lfc| rank (2026-09-24)\n",
             "Jurkat, v5_k562w3, same D_final, same seed. Spearman rho(p_adj, -|lfc|) per target, "
             "restricted to genes both real AND pred call significant (p_adj<0.05, own-gene excluded).\n"]
    for label, rc in results.items():
        lines.append(f"\n## {label}\n")
        lines.append(f"n_targets={len(rc)}, median rho={rc['rho_p_vs_abslfc'].median():.4f}, "
                     f"mean rho={rc['rho_p_vs_abslfc'].mean():.4f}, mean purity={rc['purity'].mean():.4f}")
    rc_pre = results["pre_ipf_render_light"]["rho_p_vs_abslfc"]
    rc_ipf = results["ipf_dual_moment"]["rho_p_vs_abslfc"]
    lines.append(f"\n\n**Delta (IPF - pre-IPF) median rho: {rc_ipf.median() - rc_pre.median():+.4f}**")
    out.write_text("\n".join(lines) + "\n")
    print(f"\nwritten {out}")


if __name__ == "__main__":
    main()
