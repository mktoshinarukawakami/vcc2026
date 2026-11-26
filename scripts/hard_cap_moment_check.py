"""Single-condition check for the corrected hard-cap design (2026-09-21 user
spec): Jurkat, vote fusion, N=250, alpha=0.5 -- confirms PDS stays invariant
(group mean untouched) and n_pred actually drops (the free variable, the
per-cell depth-tilt, is the only thing that changed) before committing to
the full sweep.

Design: `D` is NEVER touched (unlike the first hard-cap attempt, which
zeroed D for non-kept genes and dropped Jurkat PDS 0.837->0.786 -- confirmed
the cause, not a coincidence). Ranking/keep-mask computed exactly as
before (score = |delta|^alpha * control_cpm^(1-alpha), top-N per target),
but now only used to select `dual_moment_emitter.render_dual_moment`'s new
`bulk_keep_mask` argument: kept genes get the normal delta-derived depth
-tilt target; non-kept genes get their tilt target collapsed to their own
mean (ratio=1, no tilt) while their GROUP MEAN keeps its full delta.

Runs nocap and capped back-to-back from the SAME D and SAME render seed so
any PDS difference is attributable ONLY to the mask, not seed/D noise.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/hard_cap_moment_check.py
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
from vote_weight_sweep import build_D_variant  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
N, ALPHA_RANK = 250, 0.5
SEED = 111101
ALPHA_SIG = 0.05
OUT = REPO / "reports" / "hard_cap_moment_check.md"


def sign_acc_and_npred(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    pred_sig = dp.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    pred_sig = pred_sig.filter(pl.col("feature") != pl.col("tens"))
    n_pred_per_t = pred_sig.group_by("target").len()["len"].to_numpy()
    real_sig = dr.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    real_sig = real_sig.filter(pl.col("feature") != pl.col("tens"))
    n_real_per_t = real_sig.group_by("target").len()["len"].to_numpy()
    return dict(n_pred_median=float(np.median(n_pred_per_t)) if n_pred_per_t.size else 0.0,
                n_real_median=float(np.median(n_real_per_t)) if n_real_per_t.size else 0.0)


def run_one(cname, real, targets, genes, gene_pos, D_final, self_log2fc, seed, bulk_keep_mask,
           REAL_PATH, BUNDLE, WORK, to_ens):
    pred = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, seed,
                              bulk_keep_mask=bulk_keep_mask)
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
    beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL_PATH), "-o", str(run_dir),
                 "--preset", "vcc2026", "--pert-col", "target_gene",
                 "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
    npred = sign_acc_and_npred(run_dir, to_ens)
    scored = beb.score_against_bundle(f"{cname}_s{seed}", pp, REAL_PATH, BUNDLE, WORK)
    raw = rtb.read_raw_mse(run_dir)
    raw.update(rpt.read_raw_extra(run_dir))
    pp.unlink()
    shutil.rmtree(run_dir, ignore_errors=True)

    def sv(m):
        s = scored[scored["metric"] == m]
        return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

    return dict(config=cname, avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                nmae=sv("de_wilcoxon_lfc_nmae"),
                fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                **npred)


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
    BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
    WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "hard_cap_moment_check"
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
    ntc_bulk = ctrl_X.sum(0)
    ctrl_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    base_gate = ctrl_cpm >= zr.GATE_CPM_MIN
    lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

    pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                               [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
    prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
            for r in pairs_df.to_dict("records")
            if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
    print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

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
    print(f"z-ramp: n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

    # per-target top-N keep mask, computed on D_final (post-zramp, what's
    # actually rendered), score = |delta|^alpha * ctrl_cpm^(1-alpha)
    T, G = D_final.shape
    keep_mask = np.zeros((T, G), dtype=bool)
    for i, t in enumerate(targets):
        gate = base_gate.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            gate[gi] = False
            keep_mask[i, gi] = True  # always keep the target's own gene
        gidx = np.flatnonzero(gate)
        if gidx.size <= N:
            keep_mask[i, gidx] = True
            continue
        delta_g = np.abs(D_final[i, gidx])
        cpm_g = np.maximum(ctrl_cpm[gidx], 1e-9)
        score = (delta_g ** ALPHA_RANK) * (cpm_g ** (1.0 - ALPHA_RANK))
        top = np.argpartition(-score, N - 1)[:N]
        keep_mask[i, gidx[top]] = True

    print(f"mean genes kept per target: {keep_mask.sum(axis=1).mean():.1f}", flush=True)

    rows = []
    rows.append(run_one("nocap", real, targets, genes, gene_pos, D_final, self_log2fc, SEED, None,
                        REAL_PATH, BUNDLE, WORK, to_ens))
    print(f"  nocap: {rows[-1]}", flush=True)
    rows.append(run_one(f"cap_N{N}_a{ALPHA_RANK:g}_bulkonly", real, targets, genes, gene_pos, D_final,
                        self_log2fc, SEED, keep_mask, REAL_PATH, BUNDLE, WORK, to_ens))
    print(f"  capped: {rows[-1]}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(REPO / "reports" / "hard_cap_moment_check.csv", index=False)
    pds_delta = df.iloc[1].pds_cosine - df.iloc[0].pds_cosine
    lines_out = ["# Hard-cap (bulk-only) single-condition check (2026-09-21)\n",
                 f"Jurkat, vote fusion, N={N}, alpha={ALPHA_RANK}. D UNCHANGED; only the "
                 "IPF's bulk/tilt target differs for non-kept genes (group mean preserved).\n",
                 df.to_csv(index=False),
                 f"\n**PDS delta (capped - nocap): {pds_delta:+.6f}** "
                 f"({'PASS: bit-invariant, group mean untouched' if abs(pds_delta) < 1e-4 else 'FAIL: PDS moved -- group mean was touched somewhere'})",
                 f"\n**n_pred: nocap={df.iloc[0].n_pred_median:.1f} -> capped={df.iloc[1].n_pred_median:.1f}** "
                 f"(target N={N}, n_real={df.iloc[0].n_real_median:.1f}) "
                 f"({'dropped toward N as intended' if df.iloc[1].n_pred_median < df.iloc[0].n_pred_median else 'DID NOT DROP -- mean-shift-alone significance concern is real, see module docstring'})"]
    OUT.write_text("\n".join(lines_out) + "\n")
    print(f"\nwritten {OUT}", flush=True)


if __name__ == "__main__":
    main()
