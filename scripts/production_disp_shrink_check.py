"""Production-scale disp_shrink check (2026-09-26): the calibration script
(reports/dispersion_measurement_calibration.md) showed the harness's
proxy-vs-honest dispersion measurement bias is small and stable (~1.05x),
which does NOT explain why harness (honest ~1.07 at disp_shrink=1.0,
near-ideal) and production (proxy 1.41, i.e. honest-equivalent ~1.34,
genuinely over-dispersed) disagree so much for the nominally-same setting.
That gap is real, not a measurement artifact -- likely because the harness
Jurkat check uses a DIFFERENT D-construction (FUSION_CFG=v5_k562w3) and a
much smaller control pool than actual production (context_A.h5ad, the real
D matrices from the "ratio_r3-1-1..._prom" recipe). disp_shrink's effect
on dispersion is therefore scale/config-dependent -- this checks it
directly on the REAL production D matrix and REAL context_A controls
(cheap: dispersion proxy only, no DE) before trusting any harness-picked
disp_shrink value for a production build.

CLI: uv run --no-sync python scripts/production_disp_shrink_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from exact_moment_emitter import render_context_exact_moment  # noqa: E402

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, "/home/user/vcc/.venv-ce/lib/python3.11/site-packages")
    import cell_eval2.moments as ce_moments

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 0.6
BULK_TARGET_SUM = 5e4
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
GRID = [1.0, 0.85, 0.7]


def jackknife_c(X: np.ndarray, group_codes: np.ndarray, n_groups: int) -> np.ndarray:
    return ce_moments.jackknife_correction(X.astype(np.float64), group_codes.astype(np.intp),
                                           n_groups, BULK_TARGET_SUM)


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    D_final = np.load(REPO / "data" / "interim" / f"v11_D_final_A_{TAG}.npy")
    print(f"D_final loaded: {D_final.shape}", flush=True)

    pb_ratio = PB_AMPLITUDE_ABS / BASE_SHRINK
    cpm_ratio = CPM_AMPLITUDE_ABS / BASE_SHRINK

    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()
    ntc_dense = np.asarray(ctrl_X.todense(), dtype=np.float64)
    n_ctrl_groups = ntc_dense.shape[0] // 400
    ctrl_codes = np.repeat(np.arange(n_ctrl_groups), 400)[:n_ctrl_groups * 400]
    C_ctrl = jackknife_c(ntc_dense[:n_ctrl_groups * 400], ctrl_codes, n_ctrl_groups)
    valid_c = C_ctrl[np.isfinite(C_ctrl) & (C_ctrl > 0)]
    print(f"C_ctrl ready: median={np.median(valid_c):.2f} (n_groups={n_ctrl_groups})", flush=True)

    rows = []
    for gamma in GRID:
        rng_master = np.random.default_rng(SEED)
        print(f"\n[gamma={gamma}] rendering context A...", flush=True)
        X, reuse = render_context_exact_moment("A", ctrl_X, D_final, perts, genes, gene_pos, self_log2fc,
                                               rng_master, cpm_amplitude=cpm_ratio, pseudobulk_amplitude=pb_ratio,
                                               disp_shrink=gamma)
        print(f"[gamma={gamma}] rendered {X.shape} nnz={X.nnz} reuse={reuse}", flush=True)
        group_codes = np.repeat(np.arange(len(perts)), 400)
        C_pred = jackknife_c(np.asarray(X.todense()), group_codes, len(perts))
        valid_p = C_pred[np.isfinite(C_pred) & (C_pred > 0)]
        proxy = float(np.median(valid_p) / np.median(valid_c)) if len(valid_p) else float("nan")
        print(f"[gamma={gamma}] dispersion proxy: median(C_pred)={np.median(valid_p):.2f} ratio={proxy:.4f}",
              flush=True)
        rows.append((gamma, proxy))
        del X
        gc.collect()

    print("\n=== SUMMARY (production, context A) ===", flush=True)
    for gamma, proxy in rows:
        print(f"  disp_shrink={gamma}: proxy_dispersion_ratio={proxy:.4f}", flush=True)

    out = REPO / "reports" / "production_disp_shrink_check.md"
    out.write_text(
        f"# Production-scale disp_shrink check (context A, 2026-09-26)\n\n"
        f"Real production D matrix ({TAG}), real context_A.h5ad controls, dispersion PROXY only "
        f"(pred vs real control pseudo-groups -- same method as reports/exact_moment_production_check.md).\n\n"
        f"| disp_shrink | proxy dispersion ratio |\n|---|---|\n" +
        "\n".join(f"| {g} | {p:.4f} |" for g, p in rows) + "\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
