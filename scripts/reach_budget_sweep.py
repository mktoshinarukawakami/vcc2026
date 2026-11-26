"""REACH-recovery call-budget harness sweep (2026-09-16 user spec).

On top of current self-best ("nikujaga" = v5 K562:HCT:HEK=3:1:1 + gated
promoter override + dual-moment IPF emission): cut each target's called
-gene set to a budget fraction of its current size (scripts/call_budget_select.py)
before feeding D into the emitter. 2 criteria (magnitude, agreement) x 3
budgets (1/2, 1/3, 1/4) + baseline "off" (full budget) = 7 configs, 1 seed
x 2 lines pilot. Promoter-neighbour genes are ALWAYS force-kept regardless
of budget in every non-"off" config.

Goal (user): keep FID raw >= 0.49 (currently 0.504) while recovering REACH
raw from 0.131 back toward >= 0.17 (was 0.192 pre-dual-moment).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/reach_budget_sweep.py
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
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from call_budget_select import select_call_budget, source_agreement_row  # noqa: E402

PC = 1e5
ALPHA = 0.05
SEEDS = [int(s) for s in os.environ.get("RB_SEEDS", "111101").split(",")]
LINES = os.environ.get("RB_LINES", "Jurkat,RPE1").split(",")
FRACS = [float(x) for x in os.environ.get("RB_FRACS", "0.5,0.3333,0.25").split(",")]
CRITERIA = os.environ.get("RB_CRITERIA", "magnitude,agreement").split(",")
V5_WEIGHTS = {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0}
OUT_CSV = REPO / "reports" / "reach_budget_sweep.csv"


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
    j = j.with_columns(tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    j = j.filter(pl.col("feature") != pl.col("tens"))
    corr = (np.sign(j["lp"].to_numpy()) == np.sign(j["lr"].to_numpy()))
    sig = (j["pap"] < ALPHA).to_numpy()
    return dict(sign_acc_modelsig=float(corr[sig].mean()) if sig.any() else float("nan"),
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

    configs = [("off", 1.0, "magnitude")] + [(f"{crit[:4]}_f{f:g}", f, crit) for crit in CRITERIA for f in FRACS]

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
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "reach_budget_sweep"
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
        prom_by_target: dict[int, set[int]] = {}
        for ti, gi, _dist in prom:
            prom_by_target.setdefault(ti, set()).add(gi)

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
        del arrs
        try:
            source_delta._PB_CACHE.clear()
        except Exception:
            pass
        gc.collect()

        D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, V5_WEIGHTS)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real, zr.ZRampParams(), rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        del D_z, D
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

        # per-target agreement rows (only needed for the "agreement" criterion,
        # cheap to precompute for all targets up front)
        agreement_rows = {}
        for i, t in enumerate(targets):
            agreement_rows[i] = source_agreement_row({s: sources[s].get(t) for s in sources}, len(genes))

        for cname, frac, criterion in configs:
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            if frac >= 1.0:
                D_budget = D_final
            else:
                D_budget = D_final.copy()
                n_called_before = int((D_final != 0).sum())
                for i in range(len(targets)):
                    D_budget[i] = select_call_budget(
                        D_final[i], frac, criterion,
                        agreement=agreement_rows[i] if criterion == "agreement" else None,
                        must_keep=prom_by_target.get(i))
                n_called_after = int((D_budget != 0).sum())
                print(f"  [{LINE}] {cname}: n_called {n_called_before} -> {n_called_after} "
                      f"({n_called_after/n_called_before:.1%})", flush=True)

            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = render_dual_moment(real, targets, genes, gene_pos, D_budget, self_log2fc, seed)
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

                row = dict(line=LINE, config=cname, frac=frac, criterion=criterion, seed=seed,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           pds_raw=raw.get("pds_cosine_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           **sa)
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                      f"jac={row['jac_raw']:.4f} n_modelsig={row['n_modelsig']} "
                      f"sign_acc={row['sign_acc_modelsig']:.3f}", flush=True)
        del D_final, real, sources, ctrl_X
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Δ vs off same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "off"].mean(numeric_only=True)
        print(f"\n[{LINE}] off: avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} nmae {b.nmae:.4f} "
              f"fid {b.fid_raw:.4f} reach {b.reach_raw:.4f} jac {b.jac_raw:.4f} n_modelsig {b.n_modelsig:.0f} "
              f"sign_acc {b.sign_acc_modelsig:.3f}")
        for cname, _, _ in configs:
            if cname == "off":
                continue
            g = d[d.config == cname].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {cname:12s} avg {g.avg_score-b.avg_score:+.4f}  pds {g.pds_cosine-b.pds_cosine:+.4f}  "
                  f"nmae {g.nmae-b.nmae:+.4f}  fid {g.fid_raw-b.fid_raw:+.4f}  reach {g.reach_raw-b.reach_raw:+.4f}  "
                  f"jac {g.jac_raw-b.jac_raw:+.4f}  n_modelsig {g.n_modelsig:.0f}({g.n_modelsig-b.n_modelsig:+.0f})  "
                  f"sign_acc {g.sign_acc_modelsig:.3f}({g.sign_acc_modelsig-b.sign_acc_modelsig:+.3f})")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
