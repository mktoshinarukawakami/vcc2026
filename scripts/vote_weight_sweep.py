"""Vote-weighting harness sweep (2026-09-11 user spec, item (2)).

Diagnosis: Orion HCT116 and HEK293T share the same platform/protocol -- highly
correlated with each other, effectively ONE source counted as two votes. The
current equal-weight 3-source vote therefore gives the Orion family 2/3 of the
weight and K562-GWPS 1/3, even though solo sign-accuracy favours K562-GWPS on
both lines (see scripts/k562_solo_sign_acc.py, reports/k562_gwps_health.md).

Six configs, 3 seeds x 2 lines:
  v1_equal          current production: combine_vote({HCT116,HEK293T,K562}, w=1,1,1)
  v2_orionmerge_1to1  Orion HCT116+HEK293T merged into ONE source first (their
                      own 2-source sign-vote), then voted 1:1 against K562.
  v3_k562w2         standard 3-source vote, weights K562=2, HCT116=1, HEK293T=1.
                     ADOPTED into production 2026-09-14 (only config with NMAE
                     up AND PDS not down on both lines; reports/k562_gwps_health.md).
  v4_k562primary    per target: K562-GWPS if it covers (nonzero), else the
                     Orion-merged fallback (K562 271/300, Orion 300/300 in prod).
                     Biggest sign-acc/NMAE gain but PDS drops + Jurkat/RPE1
                     avg-score sign flips -- too risky to adopt outright.
  v5_k562w3         standard 3-source vote, weights K562=3, HCT116=1, HEK293T=1
  v6_k562w4         standard 3-source vote, weights K562=4, HCT116=1, HEK293T=1
                     (2026-09-14: v5/v6 probe the continuum between v3 (2:1:1)
                     and v4's K562-only limit, per user's structural read of
                     why v4's PDS-drop/cross-line-inconsistency happens: v4's
                     hard per-target switch mixes prediction "regimes" (271
                     pure-K562 vs 29 pure-Orion) which distorts PDS's
                     perturbation-to-perturbation geometry, and RPE1 -- being
                     biologically closer to Orion than Jurkat is -- pays more
                     for discarding Orion. A continuous weight avoids the
                     regime-mixing while still tilting toward K562.)

Each config still goes through the SAME downstream pipeline (self-gene zero,
ctrl_cov_deflate, anti_share=0 [unchanged from production -- isolating the
vote-weight variable], clip, shrink 0.6, z-ramp, |lfc|-bound clip, promoter
override) so only the vote mechanism differs.

Uses zramp_delta_matrix_fast (candidate-restricted, verified to match stock)
to keep 4 configs x 2 lines x 3 seeds tractable.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/vote_weight_sweep.py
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
from promoter_override_sweep import render_light  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402

PC = 1e5
ALPHA = 0.05
SEEDS = [int(s) for s in os.environ.get("VOTEW_SEEDS", "111101,222202,333303").split(",")]
LINES = os.environ.get("VOTEW_LINES", "Jurkat,RPE1").split(",")
_DEFAULT_CONFIGS = ["v1_equal", "v2_orionmerge_1to1", "v3_k562w2", "v4_k562primary", "v5_k562w3", "v6_k562w4",
                    "v7_orionmerge_w2", "v8_orionmerge_w3"]
CONFIGS = os.environ.get("VOTEW_CONFIGS", ",".join(_DEFAULT_CONFIGS)).split(",")
# v7/v8 (2026-09-15, external memo "collapse the redundant triplet" item):
# consolidate Orion HCT116+HEK293T into ONE vote (as v2 already does at 1:1),
# but combine THAT merged source with K562 at weights >1 -- v2 alone (1:1,
# unweighted) left NMAE flat vs v1 (both lines), matching the memo's claim
# that consolidation and reweighting are independent effects; v3/v5/v6 showed
# weighting alone (without consolidating Orion first) already helps. This
# tests whether doing BOTH together compounds.
OUT_CSV = REPO / "reports" / "vote_weight_sweep.csv"


def orion_vote_merge(hct: dict, hek: dict) -> dict:
    out = {}
    for t in set(hct) | set(hek):
        vs = [v for v in (hct.get(t), hek.get(t)) if v is not None]
        if not vs:
            continue
        st = np.stack(vs)
        sg = np.sign(st)
        win = np.sign(sg.sum(0))
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        out[t] = win * (agree * np.abs(st)).sum(0) / len(vs)
    return out


def build_D_variant(cname, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg):
    """Mirrors rpt.build_delta_matrix but swaps in the vote-weight variant at
    the combine_vote step."""
    import gc
    import source_delta
    k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
    hct = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
    hek = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
    del arrs
    gc.collect()
    e2i = {e: i for i, e in enumerate(target_ens)}
    loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
    ok = loc2ax >= 0

    def _remap(canon):
        out = {}
        for e, arr in canon.items():
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            out[targets[e2i[e]]] = v
        return out

    sources = {"orion_HCT116": _remap(hct), "orion_HEK293T": _remap(hek), "replogle_K562gwps": k562}
    n_genes = len(genes)
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, cfg["donor_svd_k"])

    if cname == "v1_equal":
        D, covered = rpt.combine_vote(targets, sv, n_genes, {s: 1.0 for s in sv})
    elif cname == "v2_orionmerge_1to1":
        merged = orion_vote_merge(sv["orion_HCT116"], sv["orion_HEK293T"])
        D, covered = rpt.combine_vote(targets, {"orion_merged": merged, "replogle_K562gwps": sv["replogle_K562gwps"]},
                                      n_genes, {"orion_merged": 1.0, "replogle_K562gwps": 1.0})
    elif cname == "v3_k562w2":
        D, covered = rpt.combine_vote(targets, sv, n_genes,
                                      {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 2.0})
    elif cname == "v5_k562w3":
        D, covered = rpt.combine_vote(targets, sv, n_genes,
                                      {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0})
    elif cname == "v6_k562w4":
        D, covered = rpt.combine_vote(targets, sv, n_genes,
                                      {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 4.0})
    elif cname == "v7_orionmerge_w2":
        merged = orion_vote_merge(sv["orion_HCT116"], sv["orion_HEK293T"])
        D, covered = rpt.combine_vote(targets, {"orion_merged": merged, "replogle_K562gwps": sv["replogle_K562gwps"]},
                                      n_genes, {"orion_merged": 1.0, "replogle_K562gwps": 2.0})
    elif cname == "v8_orionmerge_w3":
        merged = orion_vote_merge(sv["orion_HCT116"], sv["orion_HEK293T"])
        D, covered = rpt.combine_vote(targets, {"orion_merged": merged, "replogle_K562gwps": sv["replogle_K562gwps"]},
                                      n_genes, {"orion_merged": 1.0, "replogle_K562gwps": 3.0})
    elif cname == "v4_k562primary":
        merged = orion_vote_merge(sv["orion_HCT116"], sv["orion_HEK293T"])
        D = np.zeros((len(targets), n_genes))
        covered = np.zeros(len(targets), dtype=bool)
        for i, t in enumerate(targets):
            kv = sv["replogle_K562gwps"].get(t)
            if kv is not None and np.any(kv != 0):
                D[i] = kv
                covered[i] = True
            elif t in merged:
                D[i] = merged[t]
                covered[i] = True
        template = D[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
        D[~covered] = template
    elif cname == "v9_weightedmean":
        # matched-weight A/B against v1_equal: ONLY the fusion mechanism
        # differs (coverage-weighted average, kaipengm2 fuse_source_centered
        # -- reports/kaipengm2_repo_review.md item 3), same equal weights.
        D, covered = rpt.combine_weighted_mean(targets, sv, n_genes, {s: 1.0 for s in sv})
    elif cname == "v10_weightedmean_w312":
        # same fusion swap, but at current-production weights (K562=3) so
        # the comparison isn't confounded by also reverting the weight tune.
        D, covered = rpt.combine_weighted_mean(targets, sv, n_genes,
                                               {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0})
    else:
        raise ValueError(cname)

    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        if gi is not None:
            D[i, gi] = 0.0
    D = rpt.ctrl_cov_deflate(D, ctrl_X, cfg["ctrl_cov_k"])
    D, _ = rpt.anti_share(D, rpt.ANTISHARE_LAMBDA)
    D_before = D.copy()
    D = rpt.gram_deflate(D, cfg["gram_deflate_k"])
    D = rpt.norm_restore(D_before, D, cfg["norm_restore"])
    D_raw = np.clip(D, *rpt.CLIP)
    D = np.clip(D * rpt.SHRINKAGE, *rpt.CLIP)
    del sources, sv, k562, hct, hek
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
    print(f"anti_share lambda = {rpt.ANTISHARE_LAMBDA} (unchanged from production)", flush=True)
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
        if all((LINE, c, s) in done for c in CONFIGS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "vote_weight_sweep"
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

        for cname in CONFIGS:
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            D, D_raw = build_D_variant(cname, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
            n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
            del D_raw
            gc.collect()
            D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                             zr.ZRampParams(), rpt.ZRAMP_SEED)
            D_final = np.clip(D_z, -lfc_bound, lfc_bound)
            del D_z, D
            for ti, gi, dist in prom:
                D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7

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

                row = dict(line=LINE, config=cname, seed=seed,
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
                      f"jac={row['jac_raw']:.4f}  sign-acc(modelsig)={row['sign_acc_modelsig']:.3f}", flush=True)
            del D_final
            gc.collect()
        del real
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Δ vs v1_equal same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "v1_equal"].mean(numeric_only=True)
        print(f"\n[{LINE}] v1_equal: avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} nmae {b.nmae:.4f} "
              f"fid {b.fid_raw:.4f} reach {b.reach_raw:.4f} sign-acc {b.sign_acc_modelsig:.3f}")
        for c in CONFIGS:
            if c == "v1_equal":
                continue
            g = d[d.config == c].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  {c:20s} avg {g.avg_score-b.avg_score:+.4f}  pds {g.pds_cosine-b.pds_cosine:+.4f}  "
                  f"nmae {g.nmae-b.nmae:+.4f}  fid {g.fid_raw-b.fid_raw:+.4f}  reach {g.reach_raw-b.reach_raw:+.4f}  "
                  f"sign-acc {g.sign_acc_modelsig-b.sign_acc_modelsig:+.3f}")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
