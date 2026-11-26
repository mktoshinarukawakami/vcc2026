"""Mass-concentration emitter harness sweep (2026-09-14 user spec).

ENGINE ONLY -- delta (D) is completely unchanged from the current production
recipe (pc=1e5, K562:HCT:HEK=2:1:1 vote, z-ramp, promoter override). Only the
final cell-count REDISTRIBUTION changes (scripts/mass_concentration_emitter.py).
Baseline ("off") reproduces the exact current pipeline; PDS/MSE/nmae must be
UNCHANGED (mean-preserving, verified separately in
mass_concentration_invariant_check.py) -- what should move is FID/REACH/JAC/n_pred.

9 configs (frac x push) + baseline "off", 1 seed x 2 lines first (pilot -- 20
renders; extend to 3 seeds on the leading candidate only, per the resource-
priority instruction: this axis over v5 3:1:1).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/emitter_sweep.py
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
import scipy.sparse as sp  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from mass_concentration_emitter import concentrate_mass  # noqa: E402

PC = 1e5
ALPHA = 0.05
SEEDS = [int(s) for s in os.environ.get("EMIT_SEEDS", "111101").split(",")]
LINES = os.environ.get("EMIT_LINES", "Jurkat,RPE1").split(",")
FRACS = [float(x) for x in os.environ.get("EMIT_FRACS", "0.03,0.05,0.10").split(",")]
PUSHES = [float(x) for x in os.environ.get("EMIT_PUSHES", "0.4,0.6,0.8").split(",")]
OUT_CSV = REPO / "reports" / "emitter_sweep.csv"


def render_concentrated(real, targets, genes, gene_pos, D, self_log2fc, seed, frac, push):
    """render_light (promoter_override_sweep.py) + an optional concentrate_mass
    post-process. frac<=0 reproduces render_light exactly (baseline)."""
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ntc_bulk_cpm = ntc_X.sum(0) / max(ntc_X.sum(), 1.0) * 1e6
    rng_master = np.random.default_rng(seed)
    blocks = [sp.csr_matrix(ntc_X.astype(np.int32))]
    tcol = ["non-targeting"] * n_ctrl
    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self[gi] = False
        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]
        if gi is not None:
            pcl = np.clip(self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n), *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** pcl)
        ot, nt = base.sum(1), modified.sum(1)
        modified *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
        final = stochastic_round(modified, rng)
        if n > 0:
            realized_cpm = final.sum(0).astype(np.float64) / max(final.sum(), 1.0) * 1e6
            tgt_cpm = ntc_bulk_cpm.copy()
            tgt_cpm[non_self] *= 2.0 ** downstream[non_self]
            tgt_cpm = tgt_cpm / tgt_cpm.sum() * 1e6
            corr = np.clip(np.where(realized_cpm > 1e-9, tgt_cpm / realized_cpm, 1.0), 0.2, 5.0)
            if gi is not None:
                corr[gi] = 1.0
            m2 = final.astype(np.float64) * corr[None, :]
            o2, n2 = final.sum(1), m2.sum(1)
            m2 *= np.where(n2 > 0, o2 / np.maximum(n2, 1e-12), 1.0)[:, None]
            final = stochastic_round(m2, rng)
        if frac > 0 and n > 0:
            called = non_self & (downstream != 0)
            final = concentrate_mass(final, downstream, called, rng, frac, push)
        blocks.append(sp.csr_matrix(final.astype(np.int32)))
        tcol += [pert] * n
    X = sp.vstack(blocks, format="csr")
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tcol}), var=pd.DataFrame(index=genes))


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

    configs = [("off", 0.0, 0.0)] + [(f"f{fr:g}_p{pu:g}", fr, pu) for fr in FRACS for pu in PUSHES]

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, c, s) in done for c, _, _ in configs for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "emitter_sweep"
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

        # current production D: K562:HCT:HEK = 2:1:1 vote, unchanged for this whole sweep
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
        weights = {"orion_HCT116": 0.25, "orion_HEK293T": 0.25, "replogle_K562gwps": 0.5}
        D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
        del sources, arrs, k562
        try:
            source_delta._PB_CACHE.clear()
        except Exception:
            pass
        gc.collect()
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()
        D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real, zr.ZRampParams(), rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        del D_z, D
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
        npred_baseline = float(n_pred_vec(D_final, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED + 5).mean())
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}, "
              f"n_pred(delta-only)={npred_baseline:.0f}", flush=True)

        for cname, frac, push in configs:
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = render_concentrated(real, targets, genes, gene_pos, D_final, self_log2fc, seed, frac, push)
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

                row = dict(line=LINE, config=cname, frac=frac, push=push, seed=seed,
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
                      f"jac={row['jac_raw']:.4f} n_modelsig={row['n_modelsig']}", flush=True)
        del D_final, real
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Δ vs off same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "off"].mean(numeric_only=True)
        print(f"\n[{LINE}] off: avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} nmae {b.nmae:.4f} "
              f"fid {b.fid_raw:.4f} reach {b.reach_raw:.4f} jac {b.jac_raw:.4f} n_modelsig {b.n_modelsig:.0f}")
        for cname, _, _ in configs:
            if cname == "off":
                continue
            g = d[d.config == cname].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {cname:12s} avg {g.avg_score-b.avg_score:+.4f}  pds {g.pds_cosine-b.pds_cosine:+.4f}  "
                  f"nmae {g.nmae-b.nmae:+.4f}  fid {g.fid_raw-b.fid_raw:+.4f}  reach {g.reach_raw-b.reach_raw:+.4f}  "
                  f"jac {g.jac_raw-b.jac_raw:+.4f}  n_modelsig {g.n_modelsig:.0f}({g.n_modelsig-b.n_modelsig:+.0f})")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
