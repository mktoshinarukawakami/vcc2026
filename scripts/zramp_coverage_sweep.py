"""z-ramp coverage-recovery sweep (2026-09-08, user instruction): shrinkage
(pc=3e4) cut n_pred/n_real from the shrink-1.0 baseline's ~1.30 to ~0.9,
which is the direct cause of FID -0.074 -> -0.127 on the real LB (slot A,
model "udon", entry wuNSDztfGfw6wYNHdpom). Hypothesis: smaller delta -> higher
per-gene amplification `need` -> more genes hit m_cap=2.5 without crossing the
BH line -> k_selected < n_hat -> n_pred short.

Configs (pc=3e4, shrink=0.6, clip_mult=1.0 all fixed):
  base       : ZRampParams()                       (m_cap 2.5, ramp_mult 1.75)
  mcap3.5    : m_cap=3.5
  mcap5.0    : m_cap=5.0
  mcap3.5_nh : m_cap=3.5, ramp_mult=2.5            (raise n_hat / loosen p_target)

Per (line, config, seed) reports:
  n_pred_postzramp / n_real   -- coverage the z-ramp achieves (pre-clip)
  n_pred_postclip  / n_real   -- coverage that survives the clip (what's rendered)
  FID raw, NMAE raw            -- from cell-eval2 vcc2026 scoring of the render
  |lfc| p99 (post-zramp, post-clip) and the NTC-guide bound  -- the guardrail
  null_gate                   -- must stay ~0
  k_selected_mean, n_hat_mean

Source load + D build + n_real_est done ONCE per line; z-ramp + n_pred sims +
render + score done per (config, seed). 3 seeds x {Jurkat, RPE1}.

CLI: uv run --no-sync python scripts/zramp_coverage_sweep.py
"""
from __future__ import annotations

import os
import shutil
import sys
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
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
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

PC = 3e4
SHRINK = 0.6
CLIP_MULT = 1.0
SEEDS = [111101, 222202, 333303]
LINES = ["Jurkat", "RPE1"]
CONFIGS = {
    "base":       zr.ZRampParams(),
    "mcap3.5":    zr.ZRampParams(m_cap=3.5),
    "mcap5.0":    zr.ZRampParams(m_cap=5.0),
    "mcap3.5_nh": zr.ZRampParams(m_cap=3.5, ramp_mult=2.5),
}
OUT_CSV = REPO / "reports" / "zramp_coverage_sweep.csv"


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    rows: list[dict] = []
    done: set[tuple] = set()
    if OUT_CSV.exists():
        prev = pd.read_csv(OUT_CSV)
        rows = prev.to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} points done", flush=True)

    for LINE in LINES:
        REAL_PATH = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE_DIR = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "zramp_cov_sweep"
        if all((LINE, c, s) in done for c in CONFIGS for s in SEEDS):
            print(f"[{LINE}] all configs/seeds done, skipping", flush=True)
            continue

        real = ad.read_h5ad(REAL_PATH)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
        ntc_bulk = ctrl_X.sum(0)
        ntc_cpm_axis = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
        base_gate_axis = ntc_cpm_axis >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate_axis, np.random.default_rng(rpt.ZRAMP_SEED + 99))
        print(f"[{LINE}] NTC-guide |lfc| bound = {lfc_bound:.4f}", flush=True)

        weights = {s: 1.0 for s in rpt.SOURCE3}
        cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
        print(f"[{LINE}] loading {len(rpt.SOURCE3)} sources (pc={PC:g})...", flush=True)
        sources = rpt.load_sources(rpt.SOURCE3, targets, genes, axis_pos, pseudo_count=PC)
        rpt.SHRINKAGE = SHRINK
        D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate_axis, rpt.ZRAMP_SEED)
        n_real_mean = float(n_real.mean())
        print(f"[{LINE}] n_real (from D_raw) mean = {n_real_mean:.1f}", flush=True)

        clip_val = CLIP_MULT * lfc_bound
        for cname, cparams in CONFIGS.items():
            if all((LINE, cname, s) in done for s in SEEDS):
                print(f"[{LINE}] {cname}: all seeds done, skipping zramp", flush=True)
                continue
            print(f"[{LINE}] {cname}: z-ramp (m_cap={cparams.m_cap} ramp_mult={cparams.ramp_mult})...", flush=True)
            D_z, zd = zr.zramp_delta_matrix(D.copy(), targets, gene_pos, ctrl_X, n_real, cparams, rpt.ZRAMP_SEED)
            npred_z = float(n_pred_vec(D_z, targets, gene_pos, mean_c, var_c, base_gate_axis, rpt.ZRAMP_SEED + 5).mean())
            D_final = np.clip(D_z, -clip_val, clip_val)
            npred_c = float(n_pred_vec(D_final, targets, gene_pos, mean_c, var_c, base_gate_axis, rpt.ZRAMP_SEED + 5).mean())
            p99_z = float(np.percentile(np.abs(D_z[:, base_gate_axis][D_z[:, base_gate_axis] != 0]), 99))
            p99_c = float(np.percentile(np.abs(D_final[:, base_gate_axis][D_final[:, base_gate_axis] != 0]), 99))
            print(f"  [{LINE}] {cname}: n_pred_z={npred_z:.0f} n_pred_clip={npred_c:.0f} (n_real={n_real_mean:.0f}) "
                  f"k_sel={zd['k_selected_mean']:.0f} n_hat={zd['n_hat_mean']:.0f} null_gate={zd['null_gate']} "
                  f"|lfc|p99 z={p99_z:.3f} clip={p99_c:.3f} (bound {lfc_bound:.3f}, ratio {p99_z/lfc_bound:.2f})",
                  flush=True)

            out_dir = OUT_ROOT / cname
            out_dir.mkdir(parents=True, exist_ok=True)
            for seed in SEEDS:
                if (LINE, cname, seed) in done:
                    continue
                pred = rpt.build_prediction(real, targets, genes, gene_pos, D_final, self_log2fc, seed, True)
                pred_path = out_dir / f"pred_s{seed}.h5ad"
                pred.write_h5ad(pred_path)
                rpt.score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
                run_dir = out_dir / f"run_s{seed}"
                raw = rtb.read_raw_mse(run_dir)
                raw.update(rpt.read_raw_extra(run_dir))
                pred_path.unlink()
                if run_dir.exists():
                    shutil.rmtree(run_dir)
                row = dict(line=LINE, config=cname, seed=seed, m_cap=cparams.m_cap, ramp_mult=cparams.ramp_mult,
                           n_real=n_real_mean, n_pred_zramp=npred_z, n_pred_clip=npred_c,
                           ratio_zramp=npred_z / n_real_mean, ratio_clip=npred_c / n_real_mean,
                           k_sel_mean=zd["k_selected_mean"], n_hat_mean=zd["n_hat_mean"],
                           null_gate=zd["null_gate"], lfc_bound=lfc_bound,
                           lfc_p99_zramp=p99_z, lfc_p99_clip=p99_c, lfc_p99_ratio=p99_z / lfc_bound,
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           pds_cosine_raw=raw.get("pds_cosine_rawagg"),
                           mse_capped_norm_raw=raw.get("expr_mse_unbiased_capped_norm_raw"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"))
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"    [{LINE}] {cname} s{seed}: fid={row['fid_raw']:.4f} nmae_raw={row['nmae_raw']:.4f} "
                      f"reach={row['reach_raw']:.4f} pds={row['pds_cosine_raw']:.4f}", flush=True)
        del real, sources
    print(f"\ndone -- {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
