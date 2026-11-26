"""Exact-moment emitter, Problem 1 (difference-space pseudobulk breakdown),
production scale (2026-09-27 user spec, "light computation" -- render +
diff-space cosine only, no DE needed).

Harness (Jurkat) already confirmed the repair_bulk_totals fix recovers
most of the "station hotel" regression: min=0.9019 median=0.9825 in
difference space (reports/diff_space_moment_check.md), vs the broken
pre-fix pipeline's min=0.2595. This checks whether that recovery holds at
PRODUCTION scale (real context_A.h5ad, real D matrix) -- dispersion
already showed a harness-vs-production gap (1.07 vs 1.34-1.41 honest-
equivalent, reports/production_disp_shrink_check.md), so difference-space
accuracy needs its own direct production check rather than assuming the
harness number transfers.

Uses CPM=0.6/pb=0.2 (matches self-best "yakisoba"'s amplitudes, same as
"station hotel"'s config) and disp_shrink=1.0 (the fix's default, dispersion
dial untouched, not the subject of this check).

CLI: uv run --no-sync python scripts/exactmoment_diffspace_production_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from exact_moment_emitter import render_context_exact_moment, desired_profile  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 0.6
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"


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
    bulk_p_base = ntc_dense.sum(0) / ntc_dense.sum()

    rng_master = np.random.default_rng(SEED)
    print("rendering context A (exact-moment emitter, disp_shrink=1.0)...", flush=True)
    X, reuse = render_context_exact_moment("A", ctrl_X, D_final, perts, genes, gene_pos, self_log2fc,
                                           rng_master, cpm_amplitude=cpm_ratio, pseudobulk_amplitude=pb_ratio)
    print(f"rendered {X.shape} nnz={X.nnz} reuse={reuse}", flush=True)

    cos_list = []
    for i, t in enumerate(perts):
        block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.float64)
        realized_pb = block.sum(0) / max(block.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_final[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = pb_ratio * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        a = realized_pb - bulk_p_base
        b = Bt - bulk_p_base
        cos = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))
        cos_list.append(cos)
        if (i + 1) % 50 == 0:
            print(f"  {i + 1}/{len(perts)}", flush=True)

    cos = np.array(cos_list)
    worst_idx = np.argsort(cos)[:10]
    print(f"\ndiff-space pseudobulk cosine (production, context A, n={len(perts)}): "
          f"min={cos.min():.6f} p10={np.percentile(cos,10):.6f} median={np.median(cos):.6f}", flush=True)
    print("worst 10 targets:", flush=True)
    for i in worst_idx:
        print(f"  {perts[i]:14s} cosine={cos[i]:.6f}", flush=True)

    out = REPO / "reports" / "exactmoment_diffspace_production_check.md"
    out.write_text(
        f"# Exact-moment emitter: difference-space pseudobulk cosine, production scale (context A, 2026-09-27)\n\n"
        f"Harness (Jurkat) reference after the repair_bulk_totals fix: min=0.9019 median=0.9825 "
        f"(reports/diff_space_moment_check.md). Same emitter, real production D matrix + context_A.h5ad, "
        f"cpm_amplitude={CPM_AMPLITUDE_ABS}, pseudobulk_amplitude={PB_AMPLITUDE_ABS}, disp_shrink=1.0 (default).\n\n"
        f"diff-space pseudobulk cosine (n={len(perts)}): min={cos.min():.6f} "
        f"p10={np.percentile(cos,10):.6f} median={np.median(cos):.6f}\n\n"
        f"Worst 10 targets: " + ", ".join(f"{perts[i]}={cos[i]:.6f}" for i in worst_idx) + "\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
