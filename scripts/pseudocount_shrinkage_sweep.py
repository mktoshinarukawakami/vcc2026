"""Absolute-pseudocount reference-shrinkage sweep (2026-09-06), per explicit
user instruction relaying a third external memo: each source's per-target
reference pool is small (Orion median ~150 cells/target, confirmed via
pb['n_cells'].describe() -- matches the memo's "155 to 204 cells" almost
exactly), so low-CPM genes' ratios are dominated by reference-side sampling
noise, not real signal. Proposed fix: blend each source's per-target CPM
toward that source's own control CPM shape by a FIXED ABSOLUTE pseudo-count
mass (not depth-proportional -- the memo reports depth-proportional made
every config worse, since sources here differ enormously in effective pool
depth: Orion ~150 cells/target vs K562-GWPS-bulk-reconstructed). See
pseudocount_shrinkage.py for the exact algebra, applied inside
source_delta.load_source_delta (Orion) and
renderer_transfer_backbone_gwps.load_gwps_bulk_k562 (K562-GWPS) at
source-loading time, before donor-SVD/combine/ctrl-cov/zramp/clip.

Fixed at amplitude=1.0 (shrink=0.6, i.e. the current self-best point --
2026-09-05/06's amplitude sweep found no better point in {0.1..1.0}, see
reports/amplitude_mse_sweep.md), sweeping:
  - pseudo_count in {0 (off/current), 3e4, 1e5, 3e5} at clip_mult=1.0 (clip1.0)
  - AND, at the two candidate pseudo_counts the external memo names (1e5
    "submitted", 3e5 "harness-preferred"), the clip interaction:
    clip_mult in {1.0 (already covered above), 1.5, 0 (off)} -- testing
    whether shrinkage reduces the NEED for clip (their hypothesis: if
    shrinkage removes reference-side noise, clip's job shrinks too, and
    loosening/removing clip might recover FID that clip1.0 currently
    sacrifices).
3 seeds x {Jurkat, RPE1} harness lines, same renderer_pds_topline.py pipeline
used to validate clip1.0 pre-submission and the amplitude sweep. Source
loading + delta build + zramp is done ONCE per (line, pseudo_count) and reused
across clip variants (clip is a cheap post-process, no need to reload/rebuild).

CLI: uv run --no-sync python scripts/pseudocount_shrinkage_sweep.py
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from amplitude_mse_sweep import dispersion_ratio, n_pred_vec  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

SHRINK_FIXED = 0.6  # amplitude=1.0, the best point found by the 2026-09-05/06 amplitude sweep
# 2026-09-08 user directive: Jurkat's full sweep (committed) established that
# clip stays REQUIRED (pc=1e5 clip-off -> MSE raw 1.092, PDS 0.846, both worse)
# and pc=3e5 is clearly inferior to {3e4, 1e5}. So RPE1 only needs the two
# live submission candidates confirmed: pc in {3e4, 1e5} x clip 1.0 x 3 seeds.
# No clip-off, no clip1.5, no pc=3e5. Resume logic skips the RPE1 points
# already in the CSV (pc=0/3e4 all seeds, pc=1e5 seed 111101).
PSEUDO_COUNTS = [3e4, 1e5]
CLIP_SWEEP_PSEUDO_COUNTS = set()   # no clip-interaction sweep for RPE1
EXTRA_CLIP_MULTS = []
SEEDS = [111101, 222202, 333303]
LINES = ["RPE1"]
OUT_CSV = REPO_ROOT / "reports" / "pseudocount_shrinkage_sweep.csv"


def clip_delta(D: np.ndarray, clip_mult: float, lfc_bound_line: float) -> np.ndarray:
    if clip_mult <= 0:
        return D
    clip_val = clip_mult * lfc_bound_line
    return np.clip(D, -clip_val, clip_val)


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    rows: list[dict] = []
    done: set[tuple] = set()
    if OUT_CSV.exists():
        prev = pd.read_csv(OUT_CSV)
        rows = prev.to_dict("records")
        done = {(r["line"], round(float(r["pseudo_count"]), 6), round(float(r["clip_mult"]), 6), int(r["seed"]))
                for r in rows}
        print(f"resuming: {len(done)} (line, pseudo_count, clip_mult, seed) points already done", flush=True)

    for LINE in LINES:
        REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "pseudocount_sweep"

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
        cfg = rpt.parse_cfg("pc:vote:4:20:0:none")

        for pseudo_count in PSEUDO_COUNTS:
            clip_mults = [1.0] + (EXTRA_CLIP_MULTS if pseudo_count in CLIP_SWEEP_PSEUDO_COUNTS else [])
            all_done_for_pc = all((LINE, round(pseudo_count, 6), round(cm, 6), seed) in done
                                  for cm in clip_mults for seed in SEEDS)
            if all_done_for_pc:
                print(f"[{LINE}] pseudo_count={pseudo_count:g}: all clip/seed points already done, "
                      f"skipping source reload", flush=True)
                continue

            print(f"[{LINE}] pseudo_count={pseudo_count:g}: loading {len(rpt.SOURCE3)} sources "
                  f"for {len(targets)} targets...", flush=True)
            sources = rpt.load_sources(rpt.SOURCE3, targets, genes, axis_pos, pseudo_count=pseudo_count)
            rpt.SHRINKAGE = SHRINK_FIXED
            D, covered, D_raw, as_diag = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
            n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate_axis, rpt.ZRAMP_SEED)
            D_z, zdiag = zr.zramp_delta_matrix(D, targets, gene_pos, ctrl_X, n_real_est, zr.ZRampParams(), rpt.ZRAMP_SEED)
            print(f"[{LINE}] pseudo_count={pseudo_count:g}: |D| p99 preclip={np.percentile(np.abs(D_z), 99):.4f}",
                  flush=True)

            for clip_mult in clip_mults:
                if all((LINE, round(pseudo_count, 6), round(clip_mult, 6), seed) in done for seed in SEEDS):
                    print(f"  [{LINE}] pc={pseudo_count:g} clip={clip_mult:g}: already done, skipping", flush=True)
                    continue
                D_final = clip_delta(D_z, clip_mult, lfc_bound_line)
                p99_post = float(np.percentile(np.abs(D_final), 99))
                print(f"  [{LINE}] pc={pseudo_count:g} clip_mult={clip_mult:g}  |D|p99_post={p99_post:.4f}", flush=True)

                out_dir = OUT_ROOT / f"pc{pseudo_count:g}_clip{clip_mult:g}"
                out_dir.mkdir(parents=True, exist_ok=True)

                for si, seed in enumerate(SEEDS):
                    if (LINE, round(pseudo_count, 6), round(clip_mult, 6), seed) in done:
                        print(f"    seed={seed}: already done, skipping", flush=True)
                        continue
                    pred = rpt.build_prediction(real, targets, genes, gene_pos, D_final, self_log2fc, seed, True)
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

                    row = dict(line=LINE, pseudo_count=pseudo_count, clip_mult=clip_mult, seed=seed,
                               shrink=SHRINK_FIXED, lfc_bound_line=lfc_bound_line,
                               pds_cosine_raw=raw.get("pds_cosine_rawagg"),
                               mse_raw=raw.get("expr_mse_unbiased_raw"),
                               mse_capped_raw=raw.get("expr_mse_unbiased_capped_raw"),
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
                    print(f"    [{LINE}] pc={pseudo_count:g} clip={clip_mult:g} seed={seed}: "
                          f"pds={fmt(row['pds_cosine_raw'])} mse_raw={fmt(row['mse_raw'])} "
                          f"mse_capped_norm_raw={fmt(row['mse_capped_norm_raw'])} "
                          f"nmae_raw={fmt(row['nmae_raw'])} fid_raw={fmt(row['fid_raw'])}"
                          + (f" disp_ratio={fmt(dr)}" if si == 0 else ""), flush=True)

    print(f"\ndone -- written {OUT_CSV}")


if __name__ == "__main__":
    main()
