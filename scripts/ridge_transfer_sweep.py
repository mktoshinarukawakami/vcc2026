"""Bidirectional reduced-rank ridge transfer -- harness validation sweep
(2026-09-09 user instruction).

Baseline = the fixed production config: pc=1e5, shrink 0.6, clip_mult 1.0,
z-ramp on, 3-source vote (HCT116 + HEK293T + K562-GWPS). The ridge blend
(scripts/bidirectional_ridge_transfer.py) replaces the two Orion sources with
w-blended versions BEFORE donor-SVD / vote, so all confidence bins recompute.

Sweep: w in {0, 0.25, 0.5, 0.75} at rank 128, plus rank {64, 256} at w=0.5.
w=0 == baseline (blend is a no-op). 3 seeds x {Jurkat, RPE1}.

FAST substrate: z-ramp (NB Monte-Carlo, ~15 min/config x 6 configs x 2 lines)
is SKIPPED here -- D_final = clip(D * shrink, +-clip_val) directly. The blend
acts on the delta BEFORE z-ramp and z-ramp is a monotone coverage transform,
so the w-ORDERING (is there an interior optimum at 0.5?) is preserved on this
lighter substrate. Absolute FID will sit below production (no coverage boost);
that is expected. Set RIDGE_SWEEP_ZRAMP=1 to run the full pipeline on a
focused (w,rank) once the ordering is confirmed.

Target check: the external memo reports an INTERIOR optimum at w=0.5
(avg_score delta HepG2 +0.0059 / Jurkat +0.0080 / RPE1 +0.0044; w 0.25/0.5/0.75
-> 0.0031/0.0059/0.0028). If our harness reproduces w=0.5 > w=0.25, w=0.75 that
is evidence the implementation is right.

Per (line, w, rank, seed): avg_score, pds, nmae, fid, reach, jac (from_replicate
+ *_rawagg), plus the map's held-out fold R^2 and n_blended.

CLI: uv run --no-sync python scripts/ridge_transfer_sweep.py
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
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

PC = 1e5
SHRINK = 0.6
CLIP_MULT = 1.0
K_PROJ = 512
SEEDS = [int(s) for s in os.environ.get("RIDGE_SWEEP_SEEDS", "111101,222202").split(",")]
LINES = os.environ.get("RIDGE_SWEEP_LINES", "Jurkat,RPE1").split(",")
FIT_SEED = 0
# (w, rank) -- override with RIDGE_SWEEP_CONFIGS="0:128,0.5:128"
CONFIGS = ([tuple(map(float, c.split(":"))) for c in os.environ["RIDGE_SWEEP_CONFIGS"].split(",")]
           if os.environ.get("RIDGE_SWEEP_CONFIGS") else
           [(0.0, 128), (0.25, 128), (0.5, 128), (0.75, 128), (0.5, 64), (0.5, 256)])
CONFIGS = [(w, int(r)) for (w, r) in CONFIGS]
OUT_CSV = REPO / "reports" / "ridge_transfer_sweep.csv"


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    rows: list[dict] = []
    done: set[tuple] = set()
    if OUT_CSV.exists():
        prev = pd.read_csv(OUT_CSV)
        rows = prev.to_dict("records")
        done = {(r["line"], float(r["w"]), int(r["rank"]), int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} points done", flush=True)

    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = SHRINK

    for LINE in LINES:
        if all((LINE, w, r, s) in done for (w, r) in CONFIGS for s in SEEDS):
            print(f"[{LINE}] all done", flush=True)
            continue
        REAL_PATH = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE_DIR = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "ridge_sweep"

        real = ad.read_h5ad(REAL_PATH)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        self_log2fc = brt.load_orion_self_log2fc(targets)
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        lfc_bound = zr.ntc_interguide_lfc_bound(
            ctrl_X, (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN,
            np.random.default_rng(rpt.ZRAMP_SEED + 99))
        clip_val = CLIP_MULT * lfc_bound
        print(f"[{LINE}] {len(targets)} targets, |lfc| bound {lfc_bound:.4f}", flush=True)

        # K562 source (fixed) + raw Orion arrays for the fit (loaded once, then freed)
        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        idh, Dh = arrs["HCT116"]; idk, Dk = arrs["HEK293T"]
        posh = {t: i for i, t in enumerate(idh)}; posk = {t: i for i, t in enumerate(idk)}
        held = set(targets)
        fit_ids = [t for t in idh if t in posk and t not in held]
        both_panel = [t for t in targets if t in posh and t in posk]
        raw_hct = {t: Dh[posh[t]].astype(np.float64) for t in both_panel}     # only the ~162 panel rows
        raw_hek = {t: Dk[posk[t]].astype(np.float64) for t in both_panel}
        Rh = np.stack([raw_hct[t] for t in both_panel]) if both_panel else np.zeros((0, len(genes)))
        Rk = np.stack([raw_hek[t] for t in both_panel]) if both_panel else np.zeros((0, len(genes)))
        need_ranks = sorted({r for (w0, r) in CONFIGS if not all((LINE, w0, r, s) in done for s in SEEDS)})
        # extract the fit sub-matrices, then free the full 17k-row arrays immediately
        Dh_fit = np.ascontiguousarray(Dh[[posh[t] for t in fit_ids]], dtype=np.float32) if need_ranks else None
        Dk_fit = np.ascontiguousarray(Dk[[posk[t] for t in fit_ids]], dtype=np.float32) if need_ranks else None
        import gc
        del arrs, Dh, Dk
        gc.collect()
        print(f"[{LINE}] fit targets {len(fit_ids)}  panel-in-both {len(both_panel)}  (Orion full arrays freed)", flush=True)

        maps_by_rank: dict[int, brt.RidgeMaps] = {}
        if need_ranks:
            print(f"[{LINE}] projecting (k_proj={K_PROJ})...", flush=True)
            Vk, Ah, Bk = brt.project(Dh_fit, Dk_fit, k_proj=K_PROJ, seed=FIT_SEED)
            del Dh_fit, Dk_fit
            gc.collect()
            for rank in need_ranks:
                print(f"[{LINE}] RRR rank={rank}...", flush=True)
                maps_by_rank[rank] = brt.rrr_from_projection(Vk, Ah, Bk, rank=rank, n_common=len(fit_ids), seed=FIT_SEED)
                mm = maps_by_rank[rank]
                print(f"  rank {rank}: lambda {mm.lam:.4g}  R2 h2k {mm.r2_h2k:.4f}  k2h {mm.r2_k2h:.4f}", flush=True)
            del Ah, Bk
            gc.collect()
        print(f"[{LINE}] maps ready; render loop", flush=True)

        for (w, rank) in CONFIGS:
            if all((LINE, w, rank, s) in done for s in SEEDS):
                continue
            m = maps_by_rank[rank]

            hct_canon = dict(raw_hct)
            hek_canon = dict(raw_hek)
            n_bl = 0
            if w != 0.0 and both_panel:
                h_from_k = brt.predict(Rk, m.Vk, m.W_k2h)
                k_from_h = brt.predict(Rh, m.Vk, m.W_h2k)
                for i, t in enumerate(both_panel):
                    hct_canon[t] = (1 - w) * Rh[i] + w * h_from_k[i]
                    hek_canon[t] = (1 - w) * Rk[i] + w * k_from_h[i]
                n_bl = len(both_panel)

            sources = {
                "orion_HCT116": rpt.remap_to_local(hct_canon, targets, genes, axis_pos),
                "orion_HEK293T": rpt.remap_to_local(hek_canon, targets, genes, axis_pos),
                "replogle_K562gwps": k562,
            }
            D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
            base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
            if os.environ.get("RIDGE_SWEEP_ZRAMP") == "1":
                from amplitude_mse_sweep import n_pred_vec
                mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
                n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
                D_z, zd = zr.zramp_delta_matrix(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                                zr.ZRampParams(), rpt.ZRAMP_SEED)
                D_final = np.clip(D_z, -clip_val, clip_val)
                npred_c = float(n_pred_vec(D_final, targets, gene_pos, mean_c, var_c, base_gate,
                                           rpt.ZRAMP_SEED + 5).mean())
                null_gate = zd["null_gate"]
            else:
                D_final = np.clip(D, -clip_val, clip_val)
                npred_c, null_gate = np.nan, np.nan
            p99_c = float(np.percentile(np.abs(D_final[:, base_gate][D_final[:, base_gate] != 0]), 99))

            out_dir = OUT_ROOT / f"w{w}_r{rank}"
            out_dir.mkdir(parents=True, exist_ok=True)
            for seed in SEEDS:
                if (LINE, w, rank, seed) in done:
                    continue
                pred = rpt.build_prediction(real, targets, genes, gene_pos, D_final, self_log2fc, seed, True)
                pp = out_dir / f"pred_s{seed}.h5ad"
                pred.write_h5ad(pp)
                del pred                     # ~11GB dense int X -- must not coexist with cell-eval2
                gc.collect()
                try:
                    import ctypes
                    ctypes.CDLL("libc.so.6").malloc_trim(0)   # return freed arenas to the OS
                except Exception:
                    pass
                scored = rpt.score_against_bundle(f"s{seed}", pp, REAL_PATH, BUNDLE_DIR, out_dir)
                run_dir = out_dir / f"run_s{seed}"
                raw = rtb.read_raw_mse(run_dir); raw.update(rpt.read_raw_extra(run_dir))
                pp.unlink()
                if run_dir.exists():
                    shutil.rmtree(run_dir)

                def sv(metric):
                    sub = scored[scored["metric"] == metric]
                    return float(sub["from_replicate"].iloc[0]) if len(sub) else np.nan

                row = dict(line=LINE, w=w, rank=rank, seed=seed, k_proj=K_PROJ,
                           n_blended=n_bl, lam=m.lam, r2_h2k=m.r2_h2k, r2_k2h=m.r2_k2h,
                           n_pred_clip=npred_c, lfc_p99_clip=p99_c, lfc_bound=lfc_bound,
                           null_gate=null_gate,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"), mse_capped_norm=sv("expr_mse_unbiased_capped_norm"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           pds_raw=raw.get("pds_cosine_rawagg"),
                           mse_capped_norm_raw=raw.get("expr_mse_unbiased_capped_norm_raw"))
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] w={w} r={rank} s{seed}: avg={row['avg_score']:.4f} "
                      f"pds={row['pds_cosine']:.4f} nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} "
                      f"n_pred={npred_c:.0f}", flush=True)
        del real, k562, maps_by_rank, raw_hct, raw_hek, Rh, Rk
        gc.collect()

    # summary
    df = pd.DataFrame(rows)
    print("\n=== mean over seeds (Δ vs w=0 same line) ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        base = d[d.w == 0.0].groupby("rank")["avg_score"].mean().mean()
        g = d.groupby(["w", "rank"]).agg(avg=("avg_score", "mean"), pds=("pds_cosine", "mean"),
                                          nmae=("nmae", "mean"), fid=("fid_raw", "mean")).reset_index()
        print(f"\n[{LINE}]  baseline avg_score={base:.4f}")
        for _, r in g.iterrows():
            print(f"  w={r.w} r={int(r['rank'])}: avg {r.avg:.4f} (Δ{r.avg-base:+.4f})  "
                  f"pds {r.pds:.4f}  nmae {r.nmae:.4f}  fid {r.fid:.4f}")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
