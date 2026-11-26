"""GSE314342 (marson CD4+ T) as a 4th vote source -- harness verification
(2026-09-11 user spec).

Baseline: 3 sources (orion HCT116, orion HEK293T, K562-GWPS), equal weight.
Test:     + marson_cd4t ("Rest" condition), equal weight (4 sources).
          optionally with SE precision-shrink (delta / (1+lam SE^2)).

Reports per (line, config):
  - 6 harness metrics (avg_score, pds_cosine, nmae, fid_raw, reach_raw, jac_raw)
  - model-significant sign-accuracy of reference-significant genes
    (current 0.715 Jurkat / 0.687 RPE1 -- does a lineage-matched source lift it?)
  - is the Jurkat gain > RPE1 gain?  (context-A-selective => lineage match works)

Vote weights: EQUAL only (user: LOO-CV weight learning overfit K562 to 0.79).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/marson_source_sweep.py
"""
from __future__ import annotations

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
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_override_sweep import render_light  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from marson_cd4t_source import load_marson_cd4t  # noqa: E402

PC = 1e5
ALPHA = 0.05
SEEDS = [int(s) for s in os.environ.get("MARSON_SEEDS", "111101").split(",")]
LINES = os.environ.get("MARSON_LINES", "Jurkat,RPE1").split(",")
COND = os.environ.get("MARSON_COND", "Rest")
CONFIGS = {
    "3src": dict(marson=False, lam=0.0),
    "4src_equal": dict(marson=True, lam=0.0),
    "4src_lam10": dict(marson=True, lam=10.0),
}
OUT_CSV = REPO / "reports" / "marson_source_sweep.csv"


def build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, use_marson, lam):
    """3-source (+ optional marson) post-vote D, via the light Orion loader."""
    import gc
    import source_delta
    # 2026-09-28 bug fix: load_gwps_bulk_k562 (called via rpt.load_sources)
    # keys its {target: delta} dict by ENSEMBL id, not gene symbol -- the
    # original `targets` (symbol) call silently returned near-zero coverage
    # whenever `targets` isn't already ensembl-like (e.g. the real official
    # 300-panel, which uses gene SYMBOLS). Same bug/fix as
    # mean_cpm_call_budget_gate_check.py's build_source_agreement: look up
    # by target_ens, then remap back to symbol keys.
    k562_by_ens = rpt.load_sources(["replogle_K562gwps"], target_ens, genes, axis_pos,
                                   pseudo_count=PC)["replogle_K562gwps"]
    e2i_k562 = {e: i for i, e in enumerate(target_ens)}
    k562 = {targets[e2i_k562[e]]: v for e, v in k562_by_ens.items() if e in e2i_k562}
    print(f"    replogle_K562gwps: {len(k562)}/{len(targets)} targets covered", flush=True)
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
    hct = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
    hek = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
    del arrs
    gc.collect()
    e2i = {e: i for i, e in enumerate(target_ens)}
    # 2026-09-28 bug fix: `genes` (the LOCAL gene axis) is Ensembl-format in
    # every harness real.h5ad (var_names), but gene SYMBOLS on the real
    # official 300-panel (gene_names.csv) -- axis_pos is Ensembl-keyed, so
    # `axis_pos.get(g, -1)` silently returned -1 for every gene there,
    # zeroing out Orion HCT116/HEK293T entirely (same bug class as the K562
    # target-list fix above, this time on the GENE axis). Handle both.
    sym2ens_local = load_symbol_to_ensembl_reference()

    def _gene_to_ens(g):
        return g if str(g).startswith("ENSG") else sym2ens_local.get(g)

    loc2ax = np.array([axis_pos.get(_gene_to_ens(g), -1) for g in genes])
    ok = loc2ax >= 0

    def _remap(canon):
        out = {}
        for e, arr in canon.items():
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            out[targets[e2i[e]]] = v
        return out

    sources = {"orion_HCT116": _remap(hct), "orion_HEK293T": _remap(hek), "replogle_K562gwps": k562}
    if use_marson:
        mars_by_ens = load_marson_cd4t(target_ens, genes, axis_pos, condition=COND, se_shrink_lam=lam)
        # keys are ensembl -> remap to the line's target label
        sources["marson_cd4t"] = {targets[e2i[e]]: v for e, v in mars_by_ens.items() if e in e2i}
        print(f"    marson_cd4t: {len(sources['marson_cd4t'])}/{len(targets)} targets covered", flush=True)
    weights = {s: 1.0 for s in sources}
    D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
    del sources, k562, hct, hek
    try:
        source_delta._PB_CACHE.clear()
    except Exception:
        pass
    gc.collect()
    return D, D_raw


def sign_acc(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    j = (dp.select(["target", "feature", "log2_fold_change", "p_adj"])
         .rename({"log2_fold_change": "lp", "p_adj": "pap"})
         .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
               .rename({"log2_fold_change": "lr", "p_adj": "par"}),
               on=["target", "feature"], how="inner")
         .filter(pl.col("par") < ALPHA))
    j = j.filter(pl.col("lp").is_not_null() & pl.col("lp").is_not_nan() & (pl.col("lp") != 0)
                 & pl.col("lr").is_not_null() & pl.col("lr").is_not_nan() & (pl.col("lr") != 0))
    # exclude on-target
    j = j.with_columns(tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    j = j.filter(pl.col("feature") != pl.col("tens"))
    corr = (np.sign(j["lp"].to_numpy()) == np.sign(j["lr"].to_numpy()))
    sig = (j["pap"] < ALPHA).to_numpy()
    return dict(sign_acc_all=float(corr.mean()),
                sign_acc_modelsig=float(corr[sig].mean()) if sig.any() else float("nan"),
                n_modelsig=int(sig.sum()))


def main() -> None:
    import gc
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}

    for LINE in LINES:
        if all((LINE, c, s) in done for c in CONFIGS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "marson_sweep"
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

        # promoter pairs on this line's axis
        pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                                   [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
        prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
                for r in pairs_df.to_dict("records")
                if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

        for cname, cc in CONFIGS.items():
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            D, D_raw = build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg,
                               cc["marson"], cc["lam"])
            n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
            del D_raw
            gc.collect()
            D_z, _ = zr.zramp_delta_matrix(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                           zr.ZRampParams(), rpt.ZRAMP_SEED)
            D_final = np.clip(D_z, -lfc_bound, lfc_bound)
            del D_z, D
            for ti, gi, dist in prom:
                D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
            npred = float(n_pred_vec(D_final, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED + 5).mean())
            nz = D_final[:, base_gate][D_final[:, base_gate] != 0]
            p99 = float(np.percentile(np.abs(nz), 99))

            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = render_light(real, targets, genes, gene_pos, D_final, self_log2fc, seed)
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

                row = dict(line=LINE, config=cname, seed=seed, cond=COND,
                           n_pred=npred, lfc_p99=p99, lfc_bound=lfc_bound,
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
                      f"fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} jac={row['jac_raw']:.4f}  "
                      f"sign-acc modelsig={row['sign_acc_modelsig']:.3f} (n={row['n_modelsig']})", flush=True)
            del D_final
            gc.collect()
        del real
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Δ vs 3src same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "3src"].mean(numeric_only=True)
        print(f"\n[{LINE}] 3src: avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} fid {b.fid_raw:.4f} "
              f"reach {b.reach_raw:.4f} jac {b.jac_raw:.4f} sign-acc {b.sign_acc_modelsig:.3f}")
        for c in CONFIGS:
            if c == "3src":
                continue
            g = d[d.config == c].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {c:12s} avg {g.avg_score:+.4f}({g.avg_score-b.avg_score:+.4f}) "
                  f"pds {g.pds_cosine-b.pds_cosine:+.4f} fid {g.fid_raw-b.fid_raw:+.4f} "
                  f"reach {g.reach_raw-b.reach_raw:+.4f} jac {g.jac_raw-b.jac_raw:+.4f} "
                  f"sign-acc {g.sign_acc_modelsig:.3f}({g.sign_acc_modelsig-b.sign_acc_modelsig:+.3f})")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
