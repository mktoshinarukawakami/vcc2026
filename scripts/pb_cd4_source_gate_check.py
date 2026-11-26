"""Harness verification for "add CD4+ T (GSE314342/marson) as a 4th
equal-weight source, PSEUDOBULK TARGET ONLY" (2026-09-27 user spec).

Base: self-best "initial d" (IPF, CPM=0.6/pb=0.2, anti_share lambda=0.75
already applied to the pseudobulk target). Change: the pseudobulk target's
UNDERLYING D is rebuilt from a 4-source equal-weight vote (K562-GWPS +
Orion HCT116 + Orion HEK293T + marson_cd4t, matching
`marson_source_sweep.py`'s "4src_equal" config exactly) instead of the
current 3-source ratio-weighted (K562:HCT:HEK=3:1:1) vote -- run through
the SAME z-ramp/clip/promoter-override pipeline as the CPM target uses,
then anti_share(lambda=0.75) applied on top (matching the "initial d"
treatment). mean-of-CPM's D stays EXACTLY the current self-best D_final
(3-source ratio-weighted, no CD4, no anti_share) -- separate deltas for
the two IPF moments is ALREADY supported by
`dual_moment_emitter.render_dual_moment`'s `D_pseudobulk` parameter, no
new plumbing needed, just a new D construction.

Rationale (user): the 2026-09-11 CD4 experiment
(reports/marson_source_sweep.csv) showed PDS rising consistently on BOTH
lines (Jurkat +0.013, RPE1 +0.0095) but was parked because (a) PDS gains
were not yet confirmed to transfer to production, and (b) DE metrics
didn't improve. (a) was overturned by "initial d"'s real-LB confirmation
that pseudobulk-only PDS changes DO transfer; (b) is moot once CD4 is
pseudobulk-only (DE metrics read mean-of-CPM, untouched).

Checks: (1) mean-of-CPM invariance, (2) difference-space pseudobulk
cosine (mandatory), (4) PDS direction on BOTH lines via full bundle
scoring. (3) 3-context production convergence is deferred to the
production build, not checked here.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/pb_cd4_source_gate_check.py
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
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from marson_source_sweep import build_D as build_D_4src  # noqa: E402
from dual_moment_emitter import desired_profile, render_dual_moment  # noqa: E402

FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
ANTI_SHARE_LAMBDA = 0.75
LINES = os.environ.get("CD4_LINES", "Jurkat,RPE1").split(",")


def realized_mean_cpm_per_target(pred, targets):
    out = {}
    for t in targets:
        mask = (pred.obs["target_gene"] == t).to_numpy()
        n = int(mask.sum())
        if n == 0:
            continue
        block = np.asarray(pred.X[mask].todense(), dtype=np.float64)
        lib = block.sum(1, keepdims=True)
        out[t] = (block / np.maximum(lib, 1)).mean(0)
    return out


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

    results = {}
    for LINE in LINES:
        print(f"\n=== {LINE} ===", flush=True)
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "cd4_source_check"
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

        # CPM target D -- current self-best recipe, UNCHANGED
        D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
        n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        zp = zr.ZRampParams()
        D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
        print(f"[{LINE}] CPM D_final ready, n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

        # pseudobulk target D -- NEW: 4-source equal-weight vote (+CD4),
        # same z-ramp/clip/promoter-override pipeline, then anti_share
        D4, D4_raw = build_D_4src(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg,
                                  use_marson=True, lam=0.0)
        n_real_est4 = n_pred_vec(D4_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        D4_z, diag4 = zramp_delta_matrix_fast(D4.copy(), targets, gene_pos, ctrl_X, n_real_est4, zp, rpt.ZRAMP_SEED)
        D_final_4src = np.clip(D4_z, -lfc_bound, lfc_bound)
        for ti, gi, dist in prom:
            D_final_4src[ti, gi] = -1.4 if dist <= 1000 else -0.7
        D_pb_new, ashare_diag = rpt.anti_share(D_final_4src, ANTI_SHARE_LAMBDA)
        print(f"[{LINE}] 4-source pseudobulk D ready, n_hat_mean={diag4['n_hat_mean']:.1f}, "
              f"anti_share norm_drift_median={ashare_diag['norm_drift_median']:.6f}", flush=True)

        # baseline pseudobulk D -- current self-best (3-source + anti_share only)
        D_pb_base, _ = rpt.anti_share(D_final, ANTI_SHARE_LAMBDA)

        print(f"[{LINE}] rendering baseline (self-best)...", flush=True)
        pred_base = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                       cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                       D_pseudobulk=D_pb_base)
        mc_base = realized_mean_cpm_per_target(pred_base, targets)
        pp_base = WORK / "pred_base.h5ad"
        pred_base.write_h5ad(pp_base)
        del pred_base
        gc.collect()

        print(f"[{LINE}] rendering CD4-source candidate...", flush=True)
        pred_new = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, SEED,
                                      cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                      D_pseudobulk=D_pb_new)

        # check 1: mean-of-CPM invariance
        mc_new = realized_mean_cpm_per_target(pred_new, targets)
        common = [t for t in targets if t in mc_base and t in mc_new]
        cos1 = np.array([float(np.dot(mc_base[t], mc_new[t]) /
                              (np.linalg.norm(mc_base[t]) * np.linalg.norm(mc_new[t]) + 1e-30))
                         for t in common])
        print(f"[{LINE}] [1] realized mean-of-CPM cosine: min={cos1.min():.6f} median={np.median(cos1):.6f}",
              flush=True)

        # check 2: diff-space pseudobulk cosine (new candidate vs its own target)
        bulk_p_base = ctrl_X.sum(0) / ctrl_X.sum()
        cos2 = []
        for i, t in enumerate(targets):
            mask = (pred_new.obs["target_gene"] == t).to_numpy()
            if mask.sum() == 0:
                continue
            block = np.asarray(pred_new.X[mask].todense(), dtype=np.float64)
            realized_pb = block.sum(0) / max(block.sum(), 1.0)
            gi = gene_pos.get(t)
            d_row_pb = D_pb_new[i].copy()
            if gi is not None:
                d_row_pb[gi] = self_log2fc.get(t, 0.0)
            d_pb = PB_AMPLITUDE_RATIO * d_row_pb
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            a, b = realized_pb - bulk_p_base, Bt - bulk_p_base
            cos2.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30)))
        cos2 = np.array(cos2)
        print(f"[{LINE}] [2] diff-space pseudobulk cosine: min={cos2.min():.6f} median={np.median(cos2):.6f}",
              flush=True)

        pp_new = WORK / "pred_new.h5ad"
        pred_new.write_h5ad(pp_new)
        del pred_new
        gc.collect()

        # check 4: PDS direction, both configs, full bundle scoring
        pds = {}
        for name, pp in (("baseline", pp_base), ("cd4_source", pp_new)):
            run_dir = WORK / f"run_{name}"
            scored = beb.score_against_bundle(name, pp, REAL, BUNDLE, WORK)
            s = scored[scored["metric"] == "pds_cosine"]
            pds[name] = float(s["from_replicate"].iloc[0]) if len(s) else float("nan")
            shutil.rmtree(run_dir, ignore_errors=True)
        pp_base.unlink()
        pp_new.unlink()
        print(f"[{LINE}] [4] PDS: baseline={pds['baseline']:.4f} cd4_source={pds['cd4_source']:.4f} "
              f"delta={pds['cd4_source']-pds['baseline']:+.4f}", flush=True)

        results[LINE] = dict(cos1_min=float(cos1.min()), cos1_median=float(np.median(cos1)),
                             cos2_min=float(cos2.min()), cos2_median=float(np.median(cos2)),
                             pds_baseline=pds["baseline"], pds_new=pds["cd4_source"])

    out = REPO / "reports" / "pb_cd4_source_gate_check.md"
    lines_txt = [f"# CD4-source pseudobulk-only candidate: harness gate checks (2026-09-27)\n"]
    for LINE, r in results.items():
        lines_txt.append(
            f"\n## {LINE}\n"
            f"1. mean-of-CPM cosine: min={r['cos1_min']:.6f} median={r['cos1_median']:.6f}\n"
            f"2. diff-space pseudobulk cosine: min={r['cos2_min']:.6f} median={r['cos2_median']:.6f}\n"
            f"4. PDS: baseline={r['pds_baseline']:.4f} cd4_source={r['pds_new']:.4f} "
            f"delta={r['pds_new']-r['pds_baseline']:+.4f}\n"
        )
    (out).write_text("".join(lines_txt))
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
