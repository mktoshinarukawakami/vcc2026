"""z-ramp coverage / FID-recovery sweep (2026-09-10 user instruction).

Real LB: FID raw ~0.468 (< chance 0.5); top teams 0.505-0.523. Cause: pc=1e5
shrinkage cut n_pred (pc=3e4 ~537/505 -> pc=1e5 ~430/407). z-ramp is supposed
to amplify shrunk genes across the BH line, but m_cap=2.5 caps the amplification
so k_selected < n_hat and coverage stays short.

FID = k / max(n_pred, n_conf) -- helped by raising n_pred toward n_conf, HURT by
over-calling (n_pred >> n_conf). So: raise m_cap (genes CAN cross) AND set n_hat
near n_real*1.3 (the shrink-1.0 ratio; don't over-inflate).

Configs (pc=1e5, shrink 0.6, clip x1.0):
  base          ZRampParams()              m_cap 2.5, ramp_mult 1.75
  mcap3.5       m_cap=3.5                   (m_cap only)
  mcap5.0       m_cap=5.0                   (m_cap only, more)
  mcap3.5_r1.3  m_cap=3.5, ramp_mult=1.3    (m_cap + n_hat ~ 1.3*n_real)
  mcap5.0_r1.3  m_cap=5.0, ramp_mult=1.3

Per (line, config, seed): n_pred post-zramp / post-clip vs n_real, FID/NMAE/
REACH/PDS raw (pdex), |lfc| p99 vs bound (guardrail), null_gate (must be ~0).
Memory-safe: light Orion loader + sparse render (mirrors promoter_override_sweep).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     uv run --no-sync python scripts/zramp_fid_sweep.py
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
import scipy.sparse as sp  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
from promoter_override_sweep import render_light  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402

# candidate-restricted z-ramp (zramp_fast): ~3-4x faster than the stock
# zr.zramp_delta_matrix, verified to match n_pred / D_out to sampling noise.
_ZRAMP = zramp_delta_matrix_fast if os.environ.get("ZFID_SLOW") != "1" else zr.zramp_delta_matrix

PC = 1e5
SHRINK = 0.6
CLIP_MULT = 1.0
MGRID = float(os.environ.get("ZFID_MGRID", "0.2"))
SEEDS = [int(s) for s in os.environ.get("ZFID_SEEDS", "111101,222202,333303").split(",")]
LINES = os.environ.get("ZFID_LINES", "Jurkat,RPE1").split(",")

# 2026-09-10 user redesign: the mid-sweep diagnostic showed the |lfc| bound-clip
# (applied AFTER z-ramp in the current pipeline) undoes z-ramp's amplification --
# z-ramp lifts genes past BH, |lfc| goes over the NTC-guide bound (~0.58), the
# clip rounds them back to the bound, and n_pred_clip stays pinned (~50 vs
# n_real ~90). Raising m_cap cannot help because the clip cuts at the same
# place. Fix (mirrors the promoter-override win): swap the order --
#   current:  D -> z-ramp -> clip(+-bound)
#   new:      D -> clip(+-bound) -> z-ramp   (z-ramp output may exceed the bound;
#             the clip's job is to kill sampling-noise spikes in the raw delta,
#             not the deliberate amplification z-ramp adds).
# `loose`: optional post-z-ramp cap at loose*bound (0 = none). Set it if |lfc|
# p99 jumps a lot -- a looser ceiling than the raw-delta clip.
CONFIGS = {
    "cur_mcap2.5":       dict(p=zr.ZRampParams(m_grid_step=MGRID),                          clip_pre=False, loose=0.0),
    "clippre_mcap2.5":   dict(p=zr.ZRampParams(m_grid_step=MGRID),                          clip_pre=True,  loose=0.0),
    "clippre_mcap3.5":   dict(p=zr.ZRampParams(m_cap=3.5, m_grid_step=MGRID),               clip_pre=True,  loose=0.0),
    # 2026-09-10: clippre_mcap3.5 over-calls (n_pred 1.26x n_real); the FID
    # coverage term saturates at 1.0 so the 26% surplus is wasted and dirties
    # PDS. Pull n_hat down via ramp_mult so n_pred lands ~1.0-1.1x n_real.
    "clippre_mc3.5_r1.5": dict(p=zr.ZRampParams(m_cap=3.5, ramp_mult=1.5, m_grid_step=MGRID), clip_pre=True, loose=0.0),
    "clippre_mc3.5_r1.4": dict(p=zr.ZRampParams(m_cap=3.5, ramp_mult=1.4, m_grid_step=MGRID), clip_pre=True, loose=0.0),
}
OUT_CSV = REPO / "reports" / "zramp_fid_sweep_cliporder.csv"


def build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, weights):
    """pc=1e5 D via the LIGHT Orion loader (pyarrow) + build_delta_matrix."""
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
    loc2ax = np.array([axis_pos.get(g, -1) for g in genes]); ok = loc2ax >= 0

    def _remap(canon):
        out = {}
        for e, arr in canon.items():
            v = np.zeros(len(genes)); v[ok] = arr[loc2ax[ok]]
            out[targets[e2i[e]]] = v
        return out

    sources = {"orion_HCT116": _remap(hct), "orion_HEK293T": _remap(hek), "replogle_K562gwps": k562}
    D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
    del sources, k562, hct, hek
    try:
        import source_delta
        source_delta._PB_CACHE.clear()
    except Exception:
        pass
    gc.collect()
    return D, D_raw


def main() -> None:
    import gc
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = SHRINK

    rows: list[dict] = []
    done: set = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    def _to_ens(t):
        from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
        s2e = load_symbol_to_ensembl_reference()
        return t.split(".")[0] if str(t).startswith("ENSG") else s2e.get(t)

    for LINE in LINES:
        if all((LINE, c, s) in done for c in CONFIGS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "zfid_sweep"
        real = ad.read_h5ad(REAL)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        target_ens = [_to_ens(t) for t in targets]
        self_log2fc = brt.load_orion_self_log2fc(targets)
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
        base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))
        clip_val = CLIP_MULT * lfc_bound

        D, D_raw = build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, weights)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        n_real_mean = float(n_real.mean())
        print(f"[{LINE}] {len(targets)} targets, |lfc| bound {lfc_bound:.4f}, n_real mean {n_real_mean:.0f}", flush=True)
        del D_raw
        gc.collect()

        for cname, cc in CONFIGS.items():
            cp = cc["p"]
            if all((LINE, cname, s) in done for s in SEEDS):
                continue
            order = "clip->zramp" if cc["clip_pre"] else "zramp->clip"
            print(f"[{LINE}] {cname}: {order} m_cap={cp.m_cap} ramp_mult={cp.ramp_mult} "
                  f"loose={cc['loose']}...", flush=True)
            D_in = np.clip(D, -clip_val, clip_val) if cc["clip_pre"] else D
            D_z, zd = _ZRAMP(D_in.copy(), targets, gene_pos, ctrl_X, n_real, cp, rpt.ZRAMP_SEED)
            npred_z = float(n_pred_vec(D_z, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED + 5).mean())
            if cc["clip_pre"]:
                D_final = D_z if cc["loose"] <= 0 else np.clip(D_z, -cc["loose"] * lfc_bound, cc["loose"] * lfc_bound)
            else:
                D_final = np.clip(D_z, -clip_val, clip_val)
            npred_c = float(n_pred_vec(D_final, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED + 5).mean())
            nz_z = D_z[:, base_gate][D_z[:, base_gate] != 0]
            nz_c = D_final[:, base_gate][D_final[:, base_gate] != 0]
            p99_z = float(np.percentile(np.abs(nz_z), 99))
            p99_c = float(np.percentile(np.abs(nz_c), 99))
            print(f"  n_pred_z={npred_z:.0f} n_pred_clip={npred_c:.0f} (n_real={n_real_mean:.0f}, "
                  f"ratio_z {npred_z/n_real_mean:.2f} ratio_c {npred_c/n_real_mean:.2f})  "
                  f"k_sel={zd['k_selected_mean']:.0f} n_hat={zd['n_hat_mean']:.0f} null_gate={zd['null_gate']}  "
                  f"|lfc|p99 z={p99_z:.3f}/bound {lfc_bound:.3f} (x{p99_z/lfc_bound:.2f}) clip={p99_c:.3f}", flush=True)
            del D_z, nz_z, nz_c
            gc.collect()

            out_dir = OUT_ROOT / cname
            out_dir.mkdir(parents=True, exist_ok=True)
            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = render_light(real, targets, genes, gene_pos, D_final, self_log2fc, seed)
                pp = out_dir / f"pred_s{seed}.h5ad"
                pred.write_h5ad(pp)
                del pred
                gc.collect()
                try:
                    import ctypes
                    ctypes.CDLL("libc.so.6").malloc_trim(0)
                except Exception:
                    pass
                scored = rpt.score_against_bundle(f"s{seed}", pp, REAL, BUNDLE, out_dir)
                run_dir = out_dir / f"run_s{seed}"
                raw = rtb.read_raw_mse(run_dir); raw.update(rpt.read_raw_extra(run_dir))
                pp.unlink()
                if run_dir.exists():
                    shutil.rmtree(run_dir)

                def sv(m):
                    s = scored[scored["metric"] == m]
                    return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                row = dict(line=LINE, config=cname, seed=seed, m_cap=cp.m_cap, ramp_mult=cp.ramp_mult,
                           clip_pre=cc["clip_pre"], loose=cc["loose"],
                           n_real=n_real_mean, n_pred_z=npred_z, n_pred_clip=npred_c,
                           ratio_z=npred_z / n_real_mean, ratio_clip=npred_c / n_real_mean,
                           k_sel=zd["k_selected_mean"], n_hat=zd["n_hat_mean"], null_gate=zd["null_gate"],
                           lfc_bound=lfc_bound, lfc_p99_z=p99_z, lfc_p99_clip=p99_c, lfc_p99_ratio=p99_z / lfc_bound,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"), nmae=sv("de_wilcoxon_lfc_nmae"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           pds_raw=raw.get("pds_cosine_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"))
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"    [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} fid={row['fid_raw']:.4f} "
                      f"nmae_raw={row['nmae_raw']:.4f} reach={row['reach_raw']:.4f} pds={row['pds_cosine']:.4f}",
                      flush=True)
        del real, D
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds (Δ vs base same line) ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d.config == "cur_mcap2.5"][["avg_score", "fid_raw", "nmae_raw", "reach_raw", "pds_cosine", "n_pred_clip", "lfc_p99_ratio"]].mean()
        print(f"\n[{LINE}] cur_mcap2.5: avg {b.avg_score:.4f} fid {b.fid_raw:.4f} nmae_raw {b.nmae_raw:.4f} "
              f"reach {b.reach_raw:.4f} n_pred {b.n_pred_clip:.0f} |lfc|p99/bound {b.lfc_p99_ratio:.2f}")
        for c in CONFIGS:
            g = d[d.config == c][["avg_score", "fid_raw", "nmae_raw", "reach_raw", "pds_cosine", "n_pred_clip", "lfc_p99_ratio", "null_gate"]].mean()
            print(f"  {c:13s} avg {g.avg_score:.4f} ({g.avg_score-b.avg_score:+.4f})  "
                  f"fid {g.fid_raw:.4f} ({g.fid_raw-b.fid_raw:+.4f})  nmae_raw {g.nmae_raw:.4f} ({g.nmae_raw-b.nmae_raw:+.4f})  "
                  f"reach {g.reach_raw:.4f}  n_pred {g.n_pred_clip:.0f}  p99/bnd {g.lfc_p99_ratio:.2f}  ngate {g.null_gate:.0f}")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
