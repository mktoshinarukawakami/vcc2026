"""REACH ordering diagnostic (2026-09-11 user instruction).

REACH raw ~0.197 (real LB), top teams 0.20-0.38. REACH = k*/N_conf where k* is
the DEEPEST prefix of the reference-significant genes -- ranked by the MODEL's
predicted (p_adj, p_value, |lfc|) -- whose cumulative sign-agreement with the
reference stays >= REACH_PURITY_FLOOR (0.9). z-ramp amplifies cheapest-first
(smallest amplification needed = highest baseline power), which is NOT
sign-confidence order, so low-confidence genes land at the front of the p-rank
and collapse the purity curve early.

This script MEASURES the ceiling, per the user's "先に検証" ask:
  A. current   -- rank ref-sig genes by predicted (p_adj, p_value, |lfc| desc).
                  Reproduces cell-eval2 `de_direction_reach_raw`.
  B. promfirst -- A, but the 66 promoter-neighbour genes forced to the front.
  C. oracle    -- rank by (is_promoter, vote-agreement tier, |D_final| desc):
                  the ceiling if a confidence-tilted amplitude perfectly
                  dominated the p-rank.

Per line: mean reach_raw for A/B/C, median first-break depth, and a breakdown
of what the purity-breaking genes look like in config A (promoter? unanimous
vote? predicted-significant?).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/reach_order_diag.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_override_sweep import render_light  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402

PC = 1e5
FLOOR = 0.9
ALPHA = 0.05
LINES = os.environ.get("REACH_LINES", "Jurkat,RPE1").split(",")
SEED = 111101


def build_sources_and_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, weights):
    """Mirror zramp_fid_sweep.build_D, but also return the post-donor_svd 3-source
    stack so we can compute per-(target,gene) vote agreement."""
    import gc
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
    D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)

    # post-donor_svd source stack (donor_svd mutates dicts in place inside
    # build_delta_matrix, but build_D passes fresh copies -- redo it here on
    # copies so we can inspect agreement the vote actually saw).
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, cfg["donor_svd_k"])
    active = list(sv.keys())
    w = np.array([float(weights.get(s, 1.0)) for s in active])
    w = w / w.sum()
    T, G = len(targets), len(genes)
    n_agree = np.zeros((T, G), dtype=np.int8)
    n_speak = np.zeros((T, G), dtype=np.int8)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sv[s]]
        if not idx:
            continue
        st = np.stack([sv[active[j]][t] for j in idx], axis=0)
        wi = w[idx][:, None]
        sg = np.sign(st)
        win = np.sign((wi * sg).sum(axis=0))
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        n_agree[i] = agree.sum(axis=0)
        n_speak[i] = (sg != 0).sum(axis=0)
    del sources, sv, k562, hct, hek
    try:
        import source_delta
        source_delta._PB_CACHE.clear()
    except Exception:
        pass
    gc.collect()
    return D, D_raw, n_agree, n_speak


def purity_curve_kstar(sub: pl.DataFrame, order_expr, descending) -> tuple[int, int, int]:
    """sub: rows for ONE target, ref-significant only, with lfc_pred/lfc_real/
    p_adj_pred/p_value_pred/abs_lfc_pred and any custom sort cols already attached.
    Returns (k_star, n_conf, first_break_k). Mirrors cell_eval2 _purity_curve /
    _k_star: depth = # adjudicable (real lfc != 0/nan) in prefix; purity =
    matches / depth; k_star = deepest k with purity >= FLOOR."""
    s = sub.sort(order_expr, descending=descending)
    in_denom = (s["lfc_real"].is_not_null() & s["lfc_real"].is_not_nan() & (s["lfc_real"] != 0)).to_numpy()
    committed = (s["lfc_pred"].is_not_null() & s["lfc_pred"].is_not_nan() & (s["lfc_pred"] != 0)).to_numpy()
    match = in_denom & committed & (np.sign(s["lfc_pred"].to_numpy()) == np.sign(s["lfc_real"].to_numpy()))
    ndenom = np.cumsum(in_denom)
    nmatch = np.cumsum(match)
    with np.errstate(divide="ignore", invalid="ignore"):
        purity = np.where(ndenom > 0, nmatch / ndenom, np.nan)
    ok = purity >= FLOOR
    n_conf = len(sub)
    k_star = int(ndenom[ok].max()) if ok.any() else 0
    below = np.where(~ok & (ndenom > 0))[0]
    first_break = int(ndenom[below[0]]) if below.size else n_conf
    return k_star, n_conf, first_break


def main() -> None:
    import gc
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = 0.6
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)
    panel = pl.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].to_list()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    summary = []
    for LINE in LINES:
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "reach_diag"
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

        D, D_raw, n_agree, n_speak = build_sources_and_D(
            targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, weights)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()

        # current pipeline: z-ramp cheapest, clip to +-bound, promoter override mag1.4.
        # Only needed to (re)render -- skip the ~7min z-ramp when the render is cached.
        pp_cached = (WORK / "pred.h5ad").exists() and os.environ.get("REACH_RERENDER") != "1"
        if pp_cached:
            D_final = np.clip(D.copy(), -lfc_bound, lfc_bound)  # placeholder (unused for scoring)
        else:
            D_z, _ = zr.zramp_delta_matrix(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                           zr.ZRampParams(), rpt.ZRAMP_SEED)
            D_final = np.clip(D_z, -lfc_bound, lfc_bound)
            del D_z
        # promoter pairs on THIS line's own axis: targets & genes are Ensembl
        # here, so pass ens as both "sym" and "ens". Same mechanism as the
        # 66-pair 300-panel override, restricted to the 184/185 line targets
        # and the ~8k tested-gene axis. band from dist (mag1.4 config).
        targets_ens_line = {t: to_ens(t) for t in targets}
        panel_tuples = [(g, g, i) for i, g in enumerate(genes)]
        pairs_df = neighbour_pairs(targets_ens_line, panel_tuples, gtf, mode="tss")
        prom_cells = set()
        for r in pairs_df.to_dict("records"):
            tens, nens, dist = r["target"], r["neighbour_ens"], r["dist"]
            if tens in t_pos and nens in gene_pos:
                ti, gi = t_pos[tens], gene_pos[nens]
                D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
                prom_cells.add((ti, gi))
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, "
              f"n_real {n_real.mean():.0f}, promoter cells on-axis {len(prom_cells)}", flush=True)

        pp = WORK / "pred.h5ad"
        if not pp.exists() or os.environ.get("REACH_RERENDER") == "1":
            pred = render_light(real, targets, genes, gene_pos, D_final, self_log2fc, SEED)
            pred.write_h5ad(pp)
            del pred
            gc.collect()
        run_dir = WORK / "run"
        if not (run_dir / "de_pred.parquet").exists() or os.environ.get("REACH_RERENDER") == "1":
            beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL), "-o", str(run_dir),
                         "--preset", "vcc2026", "--pert-col", "target_gene",
                         "--control", "non-targeting", "--input-type", "counts",
                         "--write-degenes"])
        dp = pl.read_parquet(run_dir / "de_pred.parquet")
        dr = pl.read_parquet(run_dir / "de_real.parquet")

        # join, restrict to reference-significant (adjudicated universe)
        j = (dp.select(["target", "feature", "log2_fold_change", "p_value", "p_adj"])
             .rename({"log2_fold_change": "lfc_pred", "p_value": "pv_pred", "p_adj": "padj_pred"})
             .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
                   .rename({"log2_fold_change": "lfc_real", "p_adj": "padj_real"}),
                   on=["target", "feature"], how="inner"))
        j = j.filter(pl.col("padj_real") < ALPHA)
        j = j.with_columns(
            abs_lfc_pred=pl.col("lfc_pred").abs().fill_null(-1.0),
            rank_padj=pl.when(pl.col("padj_pred").is_null() | pl.col("padj_pred").is_nan())
                       .then(float("inf")).otherwise(pl.col("padj_pred")),
            rank_pv=pl.when(pl.col("pv_pred").is_null() | pl.col("pv_pred").is_nan())
                     .then(float("inf")).otherwise(pl.col("pv_pred")),
            sig_pred=(pl.col("padj_pred") < ALPHA).fill_null(False),
        )
        # attach promoter flag + vote agreement (index via gene_pos / t_pos)
        gi_map = {g: i for i, g in enumerate(genes)}
        feat = j["feature"].to_list()
        tgt = j["target"].to_list()
        is_prom = np.zeros(len(j), dtype=bool)
        agree_frac = np.zeros(len(j))
        n_sp = np.zeros(len(j), dtype=np.int8)
        for r in range(len(j)):
            ti = t_pos.get(tgt[r]); gi = gi_map.get(feat[r])
            if ti is None or gi is None:
                continue
            is_prom[r] = (ti, gi) in prom_cells
            sp = n_speak[ti, gi]
            n_sp[r] = sp
            agree_frac[r] = (n_agree[ti, gi] / sp) if sp > 0 else 0.0
        # confidence tier: 0 promoter, 1 unanimous>=2, 2 majority, 3 rest
        tier = np.full(len(j), 3, dtype=np.int8)
        tier[(n_sp >= 2) & (agree_frac >= 0.999)] = 1
        tier[(agree_frac >= 0.5) & (tier == 3)] = 2
        tier[is_prom] = 0
        j = j.with_columns(
            is_prom=pl.Series(is_prom), conf_tier=pl.Series(tier),
            agree_frac=pl.Series(agree_frac),
            not_prom=pl.Series(~is_prom),
        )

        # n_conf per target from dr (ref-sig count, minus on-target gene)
        res = {"A": [], "B": [], "C": []}
        breaks = []
        brk_prom = brk_unan = brk_sig = brk_tot = 0
        for t in targets:
            sub = j.filter(pl.col("target") == t)
            if len(sub) == 0:
                continue
            # exclude on-target gene (feature == target's own ensembl)
            tens = to_ens(t)
            sub = sub.filter(pl.col("feature") != tens)
            if len(sub) == 0:
                continue
            kA, nc, fbA = purity_curve_kstar(
                sub, ["sig_pred", "rank_padj", "rank_pv", "abs_lfc_pred", "feature"],
                [True, False, False, True, False])
            kB, _, _ = purity_curve_kstar(
                sub, ["is_prom", "sig_pred", "rank_padj", "rank_pv", "abs_lfc_pred", "feature"],
                [True, True, False, False, True, False])
            kC, _, _ = purity_curve_kstar(
                sub, ["is_prom", "conf_tier", "abs_lfc_pred", "feature"],
                [True, False, True, False])
            res["A"].append(kA / nc if nc else np.nan)
            res["B"].append(kB / nc if nc else np.nan)
            res["C"].append(kC / nc if nc else np.nan)
            breaks.append(fbA)
            # characterize the gene at the first-break position in config A
            sA = sub.sort(["sig_pred", "rank_padj", "rank_pv", "abs_lfc_pred", "feature"],
                          descending=[True, False, False, True, False])
            idn = (sA["lfc_real"].is_not_null() & sA["lfc_real"].is_not_nan() & (sA["lfc_real"] != 0)).to_numpy()
            mm = idn & (np.sign(sA["lfc_pred"].to_numpy()) == np.sign(sA["lfc_real"].to_numpy()))
            nd = np.cumsum(idn); nmv = np.cumsum(mm)
            pur = np.where(nd > 0, nmv / nd, np.nan)
            bad = np.where((pur < FLOOR) & (nd > 0))[0]
            if bad.size:
                bi = int(bad[0])
                brk_tot += 1
                brk_prom += int(bool(sA["is_prom"].to_numpy()[bi]))
                brk_unan += int(sA["conf_tier"].to_numpy()[bi] == 1)
                brk_sig += int(bool(sA["sig_pred"].to_numpy()[bi]))

        for k in "ABC":
            summary.append((LINE, k, float(np.nanmean(res[k]))))
        print(f"[{LINE}] reach_raw  A(current)={np.nanmean(res['A']):.4f}  "
              f"B(promfirst)={np.nanmean(res['B']):.4f}  C(oracle-conf)={np.nanmean(res['C']):.4f}", flush=True)
        print(f"[{LINE}] first-break depth: median={int(np.median(breaks))} "
              f"p25={int(np.percentile(breaks,25))} p75={int(np.percentile(breaks,75))}", flush=True)
        print(f"[{LINE}] breaking gene (config A, n={brk_tot}): "
              f"promoter={brk_prom} unanimous-vote={brk_unan} model-significant={brk_sig}", flush=True)

        # --- sign-accuracy of ref-sig genes, sliced -- is ANY signal separating? ---
        jj = j.filter(
            pl.col("lfc_pred").is_not_null() & pl.col("lfc_pred").is_not_nan() & (pl.col("lfc_pred") != 0)
            & pl.col("lfc_real").is_not_null() & pl.col("lfc_real").is_not_nan() & (pl.col("lfc_real") != 0))
        corr = (np.sign(jj["lfc_pred"].to_numpy()) == np.sign(jj["lfc_real"].to_numpy()))
        sig = jj["sig_pred"].to_numpy()
        tier_a = jj["conf_tier"].to_numpy()
        af = jj["agree_frac"].to_numpy()
        alp = jj["abs_lfc_pred"].to_numpy()
        padj = jj["rank_padj"].to_numpy()
        print(f"[{LINE}] sign-acc ref-sig (committed n={len(jj)}): overall={corr.mean():.3f}  "
              f"model-sig={corr[sig].mean():.3f} (n={sig.sum()})  model-nonsig={corr[~sig].mean():.3f}", flush=True)
        for tv, tn in [(1, "unanimous"), (2, "majority"), (3, "split/solo")]:
            m = tier_a == tv
            if m.sum():
                print(f"[{LINE}]   tier {tn:10s} n={m.sum():5d} sign-acc={corr[m].mean():.3f}  "
                      f"(model-sig subset {corr[m & sig].mean() if (m&sig).sum() else float('nan'):.3f})", flush=True)
        # top decile by each candidate front-key, among model-significant
        ms = np.where(sig)[0]
        if ms.size > 20:
            for nm, key, desc in [("p_adj-asc", padj[ms], False), ("|lfc|-desc", alp[ms], True),
                                  ("agree_frac-desc", af[ms], True)]:
                order = np.argsort(-key if desc else key, kind="stable")
                top = ms[order[:max(len(ms) // 10, 10)]]
                print(f"[{LINE}]   front-decile by {nm:16s} sign-acc={corr[top].mean():.3f}", flush=True)
        # keep pred.h5ad + run_dir/de_*.parquet for re-analysis without re-render
        del real, D, D_final, n_agree, n_speak, j
        gc.collect()

    print("\n=== SUMMARY reach_raw ===")
    for LINE, k, v in summary:
        print(f"  {LINE:7s} {k}  {v:.4f}")


if __name__ == "__main__":
    main()
