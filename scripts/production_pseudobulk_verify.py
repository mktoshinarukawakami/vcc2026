"""Pre-submission verification: does IPF actually hit separated CPM/pseudobulk
targets at production scale? (2026-09-21 user spec, gate before using 2
real-LB slots on pseudobulk_amplitude in {0.3, 0.2}, CPM held at current.)

No held-out reference needed -- this only checks that OUR OWN render
converges to what we asked it for:
  1. realized pseudobulk (depth-weighted pooled CPM) vs the INTENDED
     pseudobulk target (`b_i`, computed the same way render_context does
     internally) -- cosine sim per target, want >=0.9999
  2. realized mean-of-CPM (per-cell average) vs the INTENDED CPM target
     (`p_i`) -- same check
  3. that the two moments actually DIVERGED as intended: CPM amplitude
     stays at 1.0 (today), pseudobulk amplitude is 0.5 or 0.3333 (0.3/0.2
     absolute / today's 0.6) -- a 2x/3x gap. Compares the realized delta
     magnitude (log2fc vs the pb_amp=1.0 baseline) between the two moments.

Context A only, same D matrix as every other production-scale check this
session.

CLI: uv run --no-sync python scripts/production_pseudobulk_verify.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

os.environ.setdefault("V11_TAG_IN", "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom")

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_v11_dualmoment_render import render_context, control_moments  # noqa: E402
from dual_moment_emitter import desired_profile, seed_for  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
CTX = "A"
BASE_SHRINK = 0.6
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
D_PATH = REPO / "data" / "interim" / f"v11_D_final_{CTX}_{TAG}.npy"
N_CELLS_PER_PERT = 400
CPM_AMP = 0.4  # 2026-09-25: candidate slot 2 (lowering, NMAE-favoring direction)
PB_AMPS_ABS = [0.2]  # absolute; ratio = abs/0.6


def pseudobulk_and_meancpm(X_csr, n_targets: int, n_cells_per: int, n_genes: int) -> tuple[np.ndarray, np.ndarray]:
    """Returns (pseudobulk_cpm, mean_of_cpm), both (n_targets, n_genes)."""
    pb = np.zeros((n_targets, n_genes))
    mc = np.zeros((n_targets, n_genes))
    for i in range(n_targets):
        block = X_csr[i * n_cells_per:(i + 1) * n_cells_per].toarray().astype(np.float64)
        pooled = block.sum(axis=0)
        pb[i] = pooled / max(pooled.sum(), 1.0) * 1e6
        lib = block.sum(axis=1, keepdims=True)
        lib[lib == 0] = 1.0
        mc[i] = (block / lib * 1e6).mean(axis=0)
    return pb, mc


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    D = np.load(D_PATH)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{CTX}.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()
    ntc_dense = np.asarray(ctrl_X.todense(), dtype=np.int64)
    mean_p_base, bulk_p_base = control_moments(ntc_dense)
    del ntc_dense
    gc.collect()

    rows = []
    for pb_abs in PB_AMPS_ABS:
        pb_ratio = pb_abs / BASE_SHRINK
        print(f"\n=== pseudobulk_amplitude={pb_abs} (ratio {pb_ratio:.4f}), cpm_amplitude={CPM_AMP} ===",
              flush=True)
        rng_master = np.random.default_rng(SEED)
        X, reuse = render_context(CTX, ctrl_X, D, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=CPM_AMP, pseudobulk_amplitude=pb_ratio)
        print(f"rendered {X.shape}, nnz={X.nnz}", flush=True)

        realized_pb, realized_mc = pseudobulk_and_meancpm(X, len(perts), N_CELLS_PER_PERT, len(genes))
        del X
        gc.collect()

        # recompute the INTENDED targets exactly as render_context does internally
        intended_pb = np.zeros((len(perts), len(genes)))
        intended_mc = np.zeros((len(perts), len(genes)))
        for i, pert in enumerate(perts):
            gi = gene_pos.get(pert)
            d_row = D[i].copy()
            if gi is not None:
                d_row[gi] = self_log2fc.get(pert, 0.0)
            d_cpm = CPM_AMP * d_row
            d_pb = pb_ratio * d_row
            clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            intended_mc[i] = desired_profile(mean_p_base, d_cpm, clip=clip_cpm) * 1e6
            intended_pb[i] = desired_profile(bulk_p_base, d_pb, clip=clip_pb) * 1e6

        def cos_per_row(a, b):
            num = (a * b).sum(axis=1)
            den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1) + 1e-30
            return num / den

        cos_pb = cos_per_row(realized_pb, intended_pb)
        cos_mc = cos_per_row(realized_mc, intended_mc)
        print(f"realized-pseudobulk vs intended: cosine min={cos_pb.min():.6f} median={np.median(cos_pb):.6f}",
              flush=True)
        print(f"realized-mean-CPM vs intended:   cosine min={cos_mc.min():.6f} median={np.median(cos_mc):.6f}",
              flush=True)

        # divergence check: log2fc magnitude of realized pseudobulk vs its
        # OWN control baseline (bulk_p_base), compared to realized mean-CPM
        # vs ITS control baseline (mean_p_base) -- ratio should track
        # CPM_AMP/pb_ratio if the two moments genuinely diverged.
        eps = 1e-9
        lfc_pb = np.log2((realized_pb + eps) / (bulk_p_base[None, :] * 1e6 + eps))
        lfc_mc = np.log2((realized_mc + eps) / (mean_p_base[None, :] * 1e6 + eps))
        gate = (bulk_p_base * 1e6 >= 5.0) & (mean_p_base * 1e6 >= 5.0)
        med_abs_lfc_pb = np.median(np.abs(lfc_pb[:, gate]))
        med_abs_lfc_mc = np.median(np.abs(lfc_mc[:, gate]))
        observed_ratio = med_abs_lfc_mc / max(med_abs_lfc_pb, 1e-9)
        expected_ratio = CPM_AMP / pb_ratio
        print(f"median |lfc| gated genes: pseudobulk={med_abs_lfc_pb:.4f} mean-CPM={med_abs_lfc_mc:.4f} "
              f"observed_ratio(meanCPM/pb)={observed_ratio:.3f} expected={expected_ratio:.3f}", flush=True)

        rows.append(dict(pb_amp_abs=pb_abs, pb_ratio=pb_ratio, cos_pb_min=cos_pb.min(), cos_pb_median=np.median(cos_pb),
                         cos_mc_min=cos_mc.min(), cos_mc_median=np.median(cos_mc),
                         med_abs_lfc_pb=med_abs_lfc_pb, med_abs_lfc_mc=med_abs_lfc_mc,
                         observed_ratio=observed_ratio, expected_ratio=expected_ratio))
        del realized_pb, realized_mc, intended_pb, intended_mc
        gc.collect()

    df = pd.DataFrame(rows)
    out = REPO / "reports" / "production_pseudobulk_verify_cpm0.4_pb0.2.csv"
    df.to_csv(out, index=False)
    print(f"\nwritten {out}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
