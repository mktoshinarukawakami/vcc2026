"""z-ramp selection-ranking exponent sweep (2026-09-18 user spec).

Our current production z-ramp ("cheapest-first") ranks candidate genes by
`need` (m_g, the amplification factor required to cross the BH line)
ascending -- equivalent to score = |delta|^0 / need^1, i.e. ALL the ranking
weight on need (~inverse control expression), NONE on the predicted effect
size. This weighting was never itself chosen deliberately or swept -- per
an external-memo framing, since the selected genes cross the significance
threshold either way, this ranking is a free design choice that only
affects WHICH genes among the candidates get the (limited) z-ramp budget.

Generalizes to score = |delta_g|^alpha / need^(1-alpha), rank descending
(scripts/zramp_inflation.py's new `select_mode="score_alpha"`):
  alpha=0   -> reproduces "cheapest" exactly (need-only)
  alpha=1   -> ranks by |delta| alone, need irrelevant
Budget (n_hat = ramp_mult * n_real_est) and candidate-pool cutoffs are held
IDENTICAL to "cheapest" -- only the ranking-among-candidates step changes,
so this isolates the ranking-weight variable alone (not a budget change;
that's a separate, larger lever flagged by the n_pred/JAC finding in
reports/production_npred_check.csv and not conflated here per
single-variable-submissions-required).

D-matrix construction is UNCHANGED, CURRENT production recipe (v5 K562:
HCT:HEK=3:1:1 sign-vote, donor-SVD-4, ctrl_cov_deflate, anti_share=0,
gram_deflate, norm_restore, clip, shrink 0.6) -- built ONCE per line since
none of alpha/select_mode touch D construction, only the z-ramp step after
it. Jurkat/RPE1 only (H1 skipped: its harness scale has intermittently hit
the background-memory-pressure reaper this session -- see
reports/h1_harness_validation.md; run separately, one seed at a time
foreground, if this sweep's result on Jurkat/RPE1 makes an H1 tiebreak
worth the risk).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=4 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/zramp_alpha_sweep.py
"""
from __future__ import annotations

import gc
import shutil
import sys
from pathlib import Path

import os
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

PC = 1e5
ALPHA_SIG = 0.05
SEEDS = [int(s) for s in os.environ.get("ZRA_SEEDS", "111101").split(",")]
LINES = os.environ.get("ZRA_LINES", "Jurkat,RPE1").split(",")
ALPHAS = [float(x) for x in os.environ.get("ZRA_ALPHAS", "0.3,0.5,0.7,1.0").split(",")]
V5_WEIGHTS = {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0}
OUT_CSV = REPO / "reports" / "zramp_alpha_sweep.csv"


def sign_acc(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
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
                n_modelsig=int(sig.sum()))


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

    configs = [("cheapest", "cheapest", 0.0)] + [(f"alpha{a:g}", "score_alpha", a) for a in ALPHAS]

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, cn, s) in done for cn, _, _ in configs for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "zramp_alpha_sweep"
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

        import source_delta
        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
        posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
        loc2ax = np.array([axis_pos.get(g, -1) for g in genes]); ok = loc2ax >= 0
        e2i = {e: i for i, e in enumerate(target_ens)}

        def _remap(canon):
            out = {}
            for e, arr in canon.items():
                v = np.zeros(len(genes)); v[ok] = arr[loc2ax[ok]]
                out[targets[e2i[e]]] = v
            return out

        sources = {"orion_HCT116": _remap({e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}),
                   "orion_HEK293T": _remap({e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}),
                   "replogle_K562gwps": k562}
        del arrs, k562
        try:
            source_delta._PB_CACHE.clear()
        except Exception:
            pass
        gc.collect()

        # D construction is IDENTICAL across every config in this sweep --
        # only the z-ramp select_mode/alpha (applied per-config below)
        # differs -- so build it ONCE per line, not once per config.
        D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, V5_WEIGHTS)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()

        for cname, select_mode, aval in configs:
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            zp = zr.ZRampParams(select_mode=select_mode, score_alpha=aval)
            D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real, zp, rpt.ZRAMP_SEED)
            D_final = np.clip(D_z, -lfc_bound, lfc_bound)
            del D_z
            for ti, gi, dist in prom:
                D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7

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
                sa = sign_acc(run_dir, to_ens)
                scored = beb.score_against_bundle(f"{cname}_s{seed}", pp, REAL, BUNDLE, WORK)
                raw = rtb.read_raw_mse(run_dir)
                raw.update(rpt.read_raw_extra(run_dir))
                pp.unlink()
                shutil.rmtree(run_dir, ignore_errors=True)

                def sv(m):
                    s = scored[scored["metric"] == m]
                    return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                row = dict(line=LINE, config=cname, select_mode=select_mode, alpha=aval, seed=seed,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           **sa)
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                      f"jac={row['jac_raw']:.4f} n_modelsig={row['n_modelsig']} "
                      f"sign_acc_modelsig={row['sign_acc_modelsig']:.4f}", flush=True)
            del D_final
            gc.collect()
        del real, D, sources, ctrl_X
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Delta vs cheapest same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "cheapest"].mean(numeric_only=True)
        print(f"\n[{LINE}] cheapest: avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} nmae {b.nmae:.4f} "
              f"fid {b.fid_raw:.4f} reach {b.reach_raw:.4f} jac {b.jac_raw:.4f}")
        for cn, _, aval in configs:
            if cn == "cheapest":
                continue
            g = d[d.config == cn].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {cn:12s} avg {g.avg_score-b.avg_score:+.4f}  pds {g.pds_cosine-b.pds_cosine:+.4f}  "
                  f"nmae {g.nmae-b.nmae:+.4f}  fid {g.fid_raw-b.fid_raw:+.4f}  reach {g.reach_raw-b.reach_raw:+.4f}  "
                  f"jac {g.jac_raw-b.jac_raw:+.4f}")


if __name__ == "__main__":
    main()
