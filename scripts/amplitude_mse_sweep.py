"""Amplitude (delta-scale) sweep on the clip1.0 production config (2026-09-05,
explicit user instruction, following an external leaderboard-structure memo):

  top-10 teams: MSE raw 0.730-0.855 (scaled 0.140-0.271); we clamp to 0 ->
  gap ~0.20. FID: leader is -0.060 (raw 0.494), everyone else ~0 -> gap
  ~0.05. MSE is the bigger, untouched axis.
  claimed anecdote: "alpha_in 0.5 (SCALE 1/3), the one amplitude with a
  production point that scored the MSE member positive (0.1254) and the
  highest PDS (0.6898)" -- i.e. after clip was introduced, lowering
  amplitude may no longer cost PDS the way it did in pre-clip sweeps
  (memory: vcc2026_backbone_mechanism_confirmed.md's old amplitude ladder).

Sweeps amplitude (multiplicative, ON TOP OF the production SHRINK=0.6) at
{1.0, 0.5, 0.33, 0.2, 0.1}, holding the |lfc| bound-clip mult FIXED at 1.0
(clip1.0, the current self-best config: V11_WEIGHTS=equal V11_NO_STRUCT=1
V11_SHRINK=0.6 V11_ZRAMP=1 V11_LFC_CLIP_MULT=1.0), 3 seeds x {Jurkat, RPE1}
harness lines -- reuses renderer_pds_topline.py's exact build_delta_matrix /
zramp / build_prediction / score_against_bundle pipeline (the same one used
to validate clip1.0 pre-submission), just varying amplitude instead of cfg.

Reports per (line, amplitude, seed): PDS (raw, from agg mean row -- not the
scored/clamped CLI output), MSE raw (expr_mse_unbiased, NOT the capped
version that's actually scored -- capped is what's clamped to 0 in
production; raw is what the user's memo's numbers refer to), MSE capped raw
(for reference), NMAE raw, FID raw. Also the C_pred/C_real delete-1
jackknife dispersion ratio (measure_dispersion_ratio.py's method) on one
representative seed's rendered prediction per (line, amplitude) -- expensive,
so not repeated per-seed.

CLI: uv run --no-sync python scripts/amplitude_mse_sweep.py
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from cell_eval2 import moments as ce_moments  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

BASE_SHRINK = 0.6  # production self-best (clip1.0) SHRINK -- amplitude=1.0 reproduces it exactly
AMPLITUDES = [1.0, 0.5, 0.33, 0.2, 0.1]
CLIP_MULT = 1.0  # clip1.0 -- held fixed per explicit user instruction
SEEDS = [111101, 222202, 333303]
LINES = ["Jurkat", "RPE1"]
BULK_TARGET_SUM = 5e4  # cell_eval2's own shipped default (moments.py), confirmed not assumed
OUT_CSV = REPO_ROOT / "reports" / "amplitude_mse_sweep.csv"


def n_pred_vec(D: np.ndarray, targets: list[str], gene_pos: dict, mean_c: np.ndarray,
               var_c: np.ndarray, base_gate_axis: np.ndarray, seed: int) -> np.ndarray:
    """Mirrors renderer_pds_topline.main()'s local n_pred_vec closure exactly."""
    rng = np.random.default_rng(seed)
    out = np.zeros(len(targets))
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        g = base_gate_axis.copy()
        if gi is not None:
            g[gi] = False
        gidx = np.flatnonzero(g)
        if gidx.size == 0:
            continue
        r_g, p_g = zr.nb_from_moments(mean_c[gidx], var_c[gidx])
        padj = zr.simulate_padj(D[i, gidx], r_g, p_g, rng)
        out[i] = int((padj < 0.05).sum())
    return out


def dispersion_ratio(pred: ad.AnnData, real: ad.AnnData, targets: list[str]) -> float:
    """median C_pred/C_real via cell_eval2's own delete-1 jackknife, per
    measure_dispersion_ratio.py's method (full gene set, BULK_TARGET_SUM=5e4)."""
    label_to_code = {t: i for i, t in enumerate(targets)}

    def codes_for(obs_tg: pd.Series) -> tuple[np.ndarray, np.ndarray]:
        codes = obs_tg.map(label_to_code)
        mask = codes.notna()
        return codes[mask].to_numpy(dtype=np.intp), mask.to_numpy()

    pred_codes, pred_mask = codes_for(pred.obs["target_gene"])
    real_codes, real_mask = codes_for(real.obs["target_gene"])
    n_groups = len(targets)
    pred_X = pred.X[pred_mask]
    real_X = real.X[real_mask]
    # 2026-09-21: fixed a pre-existing bug -- `np.asarray(sparse_matrix)`
    # does NOT densify a scipy sparse matrix (wraps it in a 0-d object
    # array instead, raising "setting an array element with a sequence" in
    # the jackknife call below). `.toarray()`/`.todense()` is required.
    pred_X = pred_X.toarray() if hasattr(pred_X, "toarray") else np.asarray(pred_X)
    real_X = real_X.toarray() if hasattr(real_X, "toarray") else np.asarray(real_X)
    C_pred = ce_moments.jackknife_correction(pred_X.astype(np.float64), pred_codes, n_groups, BULK_TARGET_SUM)
    C_real = ce_moments.jackknife_correction(real_X.astype(np.float64), real_codes, n_groups, BULK_TARGET_SUM)
    valid = (C_real > 0) & np.isfinite(C_pred) & np.isfinite(C_real)
    if not valid.any():
        return float("nan")
    return float(np.median(C_pred[valid] / C_real[valid]))


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    rows: list[dict] = []
    done_seeds: set[tuple[str, float, int]] = set()
    if OUT_CSV.exists():
        prev = pd.read_csv(OUT_CSV)
        rows = prev.to_dict("records")
        done_seeds = {(r["line"], round(float(r["amplitude"]), 6), int(r["seed"])) for r in rows}
        print(f"resuming: {len(done_seeds)} (line, amplitude, seed) points already done", flush=True)

    for LINE in LINES:
        REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "amp_sweep"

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
        lfc_bound_line = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate_axis, np.random.default_rng(rpt.ZRAMP_SEED + 99))
        print(f"[{LINE}] NTC-guide |lfc| bound = {lfc_bound_line:.4f}", flush=True)

        weights = {s: 1.0 for s in rpt.SOURCE3}
        print(f"[{LINE}] loading {len(rpt.SOURCE3)} sources for {len(targets)} targets...", flush=True)
        sources = rpt.load_sources(rpt.SOURCE3, targets, genes, axis_pos)
        cfg = rpt.parse_cfg("amp:vote:4:20:0:none")  # donor_svd=4, ctrl_cov=20, no gram deflate -- matches NO_STRUCT prod cfg

        for amplitude in AMPLITUDES:
            rpt.SHRINKAGE = BASE_SHRINK * amplitude
            D, covered, D_raw, as_diag = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
            n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate_axis, rpt.ZRAMP_SEED)
            D, zdiag = zr.zramp_delta_matrix(D, targets, gene_pos, ctrl_X, n_real_est, zr.ZRampParams(), rpt.ZRAMP_SEED)
            clip_val = CLIP_MULT * lfc_bound_line
            p99_pre = float(np.percentile(np.abs(D), 99))
            D = np.clip(D, -clip_val, clip_val)
            p99_post = float(np.percentile(np.abs(D), 99))
            print(f"[{LINE}] amplitude={amplitude:g} shrink_eff={rpt.SHRINKAGE:.4f} "
                  f"|D|p99 {p99_pre:.4f} -> {p99_post:.4f} (clip_val={clip_val:.4f})", flush=True)

            out_dir = OUT_ROOT / f"amp{amplitude:g}"
            out_dir.mkdir(parents=True, exist_ok=True)

            for si, seed in enumerate(SEEDS):
                if (LINE, round(amplitude, 6), seed) in done_seeds:
                    print(f"  [{LINE}] amp={amplitude:g} seed={seed}: already done, skipping", flush=True)
                    continue
                pred = rpt.build_prediction(real, targets, genes, gene_pos, D, self_log2fc, seed, True)
                pred_path = out_dir / f"pred_s{seed}.h5ad"
                pred.write_h5ad(pred_path)
                rpt.score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
                run_dir = out_dir / f"run_s{seed}"
                raw = rtb.read_raw_mse(run_dir)
                raw.update(rpt.read_raw_extra(run_dir))

                dr = np.nan
                if si == 0:
                    dr = dispersion_ratio(pred, real, targets)

                pred_path.unlink()
                if run_dir.exists():
                    shutil.rmtree(run_dir)

                row = dict(line=LINE, amplitude=amplitude, seed=seed, shrink_effective=rpt.SHRINKAGE,
                           clip_mult=CLIP_MULT, lfc_bound_line=lfc_bound_line,
                           pds_cosine_raw=raw.get("pds_cosine_rawagg"),
                           mse_raw=raw.get("expr_mse_unbiased_raw"),
                           mse_capped_raw=raw.get("expr_mse_unbiased_capped_raw"),
                           # pre-CLI-clamp ratio of expr_mse_unbiased_capped_norm -- per
                           # renderer_transfer_backbone.read_raw_mse's own docstring this is
                           # the quantity that "floors at 0 once the raw ratio exceeds ~1" once
                           # it goes through the scoring CLI's [0,1] clamp; the external memo's
                           # "MSE raw 0.73-0.855 (top-10), we clamp to 0" almost certainly refers
                           # to THIS ratio, not the small-absolute-scale expr_mse_unbiased above.
                           mse_capped_norm_raw=raw.get("expr_mse_unbiased_capped_norm_raw"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           dispersion_ratio=dr)
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)

                def fmt(v):
                    return f"{v:.4f}" if isinstance(v, float) and not np.isnan(v) else str(v)
                print(f"  [{LINE}] amp={amplitude:g} seed={seed}: pds={fmt(row['pds_cosine_raw'])} "
                      f"mse_raw={fmt(row['mse_raw'])} mse_capped_raw={fmt(row['mse_capped_raw'])} "
                      f"mse_capped_norm_raw={fmt(row['mse_capped_norm_raw'])} "
                      f"nmae_raw={fmt(row['nmae_raw'])} fid_raw={fmt(row['fid_raw'])}"
                      + (f" disp_ratio={fmt(dr)}" if si == 0 else ""), flush=True)

    print(f"\ndone -- written {OUT_CSV}")


if __name__ == "__main__":
    main()
