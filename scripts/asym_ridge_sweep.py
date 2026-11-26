"""Asymmetric K562-GWPS -> Orion ridge transfer (2026-09-11 user spec, corrected
design after the bidirectional Orion<->Orion ridge was rejected).

Rejected design (reports/ridge_transfer_harness.md): rank-128 ridge BOTH
directions between Orion HCT116 <-> HEK293T, blend both lines' panel rows.
Harness: no PDS gain, FID collapsed (0.213 -> 0.097). Dropped.

Corrected design (external top-team memo, per user): K562-GWPS is the
DONOR ONLY, never a recipient. Orion HCT116 and HEK293T are RECIPIENTS ONLY --
their panel rows blend with a K562-GWPS-predicted estimate; K562's own panel
rows are untouched. Rationale: feeding a WEAK reference into a STRONG one
degrades the strong one; K562-GWPS (genome-wide, deep) is the strong side here,
Orion the weaker one for downstream-effect estimation -- so transfer flows only
K562 -> Orion.

  W(K562->HCT116)   fit on K562 & HCT116 shared targets, panel excluded
  W(K562->HEK293T)  fit on K562 & HEK293T shared targets, panel excluded
  (NOT fit: Orion -> K562, in either direction)
  HCT116_panel[t]   = (1-w)*HCT116_own[t] + w*predict(K562_own[t], W(K562->HCT116))
  HEK293T_panel[t]  = (1-w)*HEK293T_own[t] + w*predict(K562_own[t], W(K562->HEK293T))
  K562_panel[t]     = K562_own[t]                                    (unchanged)

Also restores shared-component removal (anti_share) to lambda=0.5 (not the
memo's 0.8 -- they reported local PDS +0.0405 at 0.8 but real -0.0040, the
exact local/production asymmetry this whole redesign is about).

DECISION RULE (user, from the memo's core diagnostic -- log2FC/NMAE accuracy
transfers local->prod with the CORRECT SIGN on every past transition; PDS is
ASYMMETRIC: a local PDS DROP reliably predicts a real loss, but a local PDS
RISE buys nothing in production. Matches 6-source, bound_anchor, qmatch,
clip-pre, and the CD4T-source result -- all cases where PDS moved locally and
prod did not move the same way, or moved oppositely):
  local NMAE improves                    -> may adopt
  local PDS improves, NMAE flat/worse    -> NOT sufficient justification
  local PDS drops                        -> reject
So the metric to read here is NMAE (nmae_raw / nmae from_replicate), with PDS
checked only as a must-not-drop guardrail, not a reason to adopt.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/asym_ridge_sweep.py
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
os.environ.setdefault("PDS_TOPLINE_ANTISHARE", "0.5")   # restored per memo, at 0.5 not 0.8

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
from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_override_sweep import render_light  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402

PC = 1e5
ALPHA = 0.05
RANK, K_PROJ = 128, 1024
SEEDS = [int(s) for s in os.environ.get("ARIDGE_SEEDS", "111101").split(",")]
LINES = os.environ.get("ARIDGE_LINES", "Jurkat,RPE1").split(",")
WEIGHTS = [float(w) for w in os.environ.get("ARIDGE_W", "0.0,0.5").split(",")]  # 0.0 = baseline (no blend)
OUT_CSV = REPO / "reports" / "asym_ridge_sweep.csv"

print(f"anti_share lambda = {rpt.ANTISHARE_LAMBDA}", flush=True)
assert rpt.ANTISHARE_LAMBDA == 0.5


def fit_k562_to_orion(axis, axis_pos, held: set[str]):
    """Fit K562-GWPS -> HCT116 and K562-GWPS -> HEK293T ridge maps on the full
    canonical axis, panel/held-out targets excluded from the fit. Returns
    (maps_hct, maps_hek, k562_canon: {ens: (18102,)}, hct_canon, hek_canon)."""
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    idh, Dh = arrs["HCT116"]
    idk, Dk = arrs["HEK293T"]
    hct_canon = {t: Dh[i].astype(np.float64) for i, t in enumerate(idh)}
    hek_canon = {t: Dk[i].astype(np.float64) for i, t in enumerate(idk)}
    del arrs
    needed = sorted(set(idh) | set(idk))
    canon_list = list(axis.ensembl_ids)
    k562_canon = load_gwps_bulk_k562(needed, canon_list, axis_pos, pseudo_count=PC)  # identity remap trick
    print(f"  K562-GWPS: {len(k562_canon)}/{len(needed)} Orion targets covered", flush=True)

    def _fit(orion_canon, orion_ids):
        fit_ids = [t for t in orion_ids if t in k562_canon and t not in held]
        A = np.stack([k562_canon[t] for t in fit_ids])          # K562 space
        B = np.stack([orion_canon[t] for t in fit_ids])         # Orion-line space
        print(f"  fit K562->{('HCT116' if orion_canon is hct_canon else 'HEK293T')}: "
              f"{len(fit_ids)} shared targets (panel excluded)", flush=True)
        return brt.fit_maps(A, B, rank=RANK, k_proj=K_PROJ, seed=0), fit_ids

    maps_hct, fit_hct = _fit(hct_canon, idh)
    maps_hek, fit_hek = _fit(hek_canon, idk)
    print(f"  held-out R^2 (K562->HCT116) = {maps_hct.r2_h2k:.3f}  "
          f"(K562->HEK293T) = {maps_hek.r2_h2k:.3f}", flush=True)
    return maps_hct, maps_hek, k562_canon, hct_canon, hek_canon


def blend_panel(panel_ens: list[str], w: float, maps_hct, maps_hek, k562_canon, hct_canon, hek_canon):
    hct_out = dict(hct_canon)
    hek_out = dict(hek_canon)
    if w == 0.0:
        return hct_out, hek_out
    both_hct = [t for t in panel_ens if t in k562_canon and t in hct_canon]
    both_hek = [t for t in panel_ens if t in k562_canon and t in hek_canon]
    if both_hct:
        Rk = np.stack([k562_canon[t] for t in both_hct])
        pred = brt.predict(Rk, maps_hct.Vk, maps_hct.W_h2k)
        for i, t in enumerate(both_hct):
            hct_out[t] = (1.0 - w) * hct_canon[t] + w * pred[i]
    if both_hek:
        Rk = np.stack([k562_canon[t] for t in both_hek])
        pred = brt.predict(Rk, maps_hek.Vk, maps_hek.W_h2k)
        for i, t in enumerate(both_hek):
            hek_out[t] = (1.0 - w) * hek_canon[t] + w * pred[i]
    print(f"    w={w}: blended {len(both_hct)} HCT116 / {len(both_hek)} HEK293T panel rows", flush=True)
    return hct_out, hek_out


def build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, hct_canon, hek_canon):
    import gc
    import source_delta
    k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
    loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
    ok = loc2ax >= 0
    e2i = {e: i for i, e in enumerate(target_ens)}

    def _remap(canon_dict):
        out = {}
        for e in target_ens:
            arr = canon_dict.get(e)
            if arr is None:
                continue
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            out[targets[e2i[e]]] = v
        return out

    sources = {"orion_HCT116": _remap(hct_canon), "orion_HEK293T": _remap(hek_canon), "replogle_K562gwps": k562}
    weights = {s: 1.0 for s in sources}
    D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
    del sources, k562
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

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["w"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, w, s) in done for w in WEIGHTS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "asym_ridge_sweep"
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

        print(f"[{LINE}] fitting K562->Orion ridge maps (held out = this line's {len(targets)} targets)...", flush=True)
        held = set(t for t in target_ens if t)
        maps_hct, maps_hek, k562_canon, hct_canon, hek_canon = fit_k562_to_orion(axis, axis_pos, held)

        for w in WEIGHTS:
            cname = f"w{w:g}"
            if all((LINE, w, s) in done for s in SEEDS):
                continue
            hct_b, hek_b = blend_panel(target_ens, w, maps_hct, maps_hek, k562_canon, hct_canon, hek_canon)
            D, D_raw = build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, hct_b, hek_b)
            n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
            del D_raw, hct_b, hek_b
            gc.collect()
            D_z, _ = zr.zramp_delta_matrix(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                           zr.ZRampParams(), rpt.ZRAMP_SEED)
            D_final = np.clip(D_z, -lfc_bound, lfc_bound)
            del D_z, D
            for ti, gi, dist in prom:
                D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7

            for seed in SEEDS:
                if (LINE, w, seed) in done:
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

                row = dict(line=LINE, w=w, seed=seed,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           **sa)
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] w={w} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                      f"jac={row['jac_raw']:.4f}  sign-acc={row['sign_acc_modelsig']:.3f}", flush=True)
            del D_final
            gc.collect()
        del real
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Δ vs w=0.0 same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.w == 0.0].mean(numeric_only=True)
        print(f"\n[{LINE}] w=0.0(baseline): avg {b.avg_score:.4f} pds {b.pds_cosine:.4f} nmae {b.nmae:.4f} "
              f"fid {b.fid_raw:.4f} reach {b.reach_raw:.4f} sign-acc {b.sign_acc_modelsig:.3f}")
        for w in WEIGHTS:
            if w == 0.0:
                continue
            g = d[d.w == w].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  w={w:g}  avg {g.avg_score-b.avg_score:+.4f}  pds {g.pds_cosine-b.pds_cosine:+.4f}  "
                  f"nmae {g.nmae-b.nmae:+.4f}  fid {g.fid_raw-b.fid_raw:+.4f}  reach {g.reach_raw-b.reach_raw:+.4f}  "
                  f"sign-acc {g.sign_acc_modelsig-b.sign_acc_modelsig:+.3f}")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
