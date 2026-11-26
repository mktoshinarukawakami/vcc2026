"""PRIORITY CHECK (2026-09-28 user spec): production-scale difference-space
pseudobulk verification of the CURRENT SELF-BEST itself (IPF, "initial d"
recipe -- CPM=0.6/pb=0.2, anti_share lambda=0.75 on the pseudobulk target),
not yet run. If IPF's own self-best ALSO shows the same small-|D| diff
-space breakdown pattern found in the exact-moment emitter
(reports/exactmoment_diffspace_production_check.md: min=0.33, p10=0.918,
concentrated on the WEAKEST-|D| targets, not the strongest), that would be
an existing, currently-active flaw suppressing PDS/MSE on every real
submission built on this self-best -- higher expected value to fix than
any new candidate (CD4-source, further whitening, etc.), since it's
foundational rather than incremental.

cos(realized_pseudobulk - control, target_pseudobulk - control), IPF
renderer (dual_moment_emitter.dual_moment_counts via
build_v11_dualmoment_render.render_context), real context_A.h5ad, real
production D matrix + anti_share(lambda=0.75) (the actual self-best
recipe). Reports min, p10, median, AND the relationship with |D_pb|
(post-anti_share pseudobulk-target magnitude) per target -- specifically
checking whether failures cluster at LOW |D_pb| (as found for the
exact-moment emitter) or HIGH |D_pb|.

CLI: uv run --no-sync python scripts/selfbest_diffspace_production_check.py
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
import renderer_pds_topline as rpt  # noqa: E402
from dual_moment_emitter import desired_profile  # noqa: E402
from build_v11_dualmoment_render import render_context  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 0.6
ANTI_SHARE_LAMBDA = 0.75
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    D_final = np.load(REPO / "data" / "interim" / f"v11_D_final_A_{TAG}.npy")
    print(f"D_final loaded: {D_final.shape}", flush=True)
    D_pb, ashare_diag = rpt.anti_share(D_final, ANTI_SHARE_LAMBDA)
    print(f"anti_share lambda={ANTI_SHARE_LAMBDA}: norm_drift_median={ashare_diag['norm_drift_median']:.6f}",
          flush=True)

    pb_ratio = PB_AMPLITUDE_ABS / BASE_SHRINK
    cpm_ratio = CPM_AMPLITUDE_ABS / BASE_SHRINK

    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()
    ntc_dense = np.asarray(ctrl_X.todense(), dtype=np.float64)
    bulk_p_base = ntc_dense.sum(0) / ntc_dense.sum()

    rng_master = np.random.default_rng(SEED)
    print("rendering context A (IPF, self-best recipe)...", flush=True)
    X, reuse = render_context("A", ctrl_X, D_final, perts, genes, gene_pos, self_log2fc, rng_master,
                              cpm_amplitude=cpm_ratio, pseudobulk_amplitude=pb_ratio, D_pseudobulk=D_pb)
    print(f"rendered {X.shape} nnz={X.nnz} reuse={reuse}", flush=True)

    cos_list, maxabs_pb_list, maxabs_d_list = [], [], []
    for i, t in enumerate(perts):
        block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.float64)
        realized_pb = block.sum(0) / max(block.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row_pb = D_pb[i].copy()
        d_row_cpm = D_final[i].copy()
        if gi is not None:
            d_row_pb[gi] = self_log2fc.get(t, 0.0)
            d_row_cpm[gi] = self_log2fc.get(t, 0.0)
        d_pb = pb_ratio * d_row_pb
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        a, b = realized_pb - bulk_p_base, Bt - bulk_p_base
        cos = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))
        cos_list.append(cos)
        maxabs_pb_list.append(float(np.max(np.abs(d_row_pb))))
        maxabs_d_list.append(float(np.max(np.abs(d_row_cpm))))
        if (i + 1) % 50 == 0:
            print(f"  {i + 1}/{len(perts)}", flush=True)

    cos = np.array(cos_list)
    maxabs_pb = np.array(maxabs_pb_list)
    maxabs_d = np.array(maxabs_d_list)
    print(f"\ndiff-space pseudobulk cosine (IPF self-best, production, context A, n={len(perts)}): "
          f"min={cos.min():.6f} p10={np.percentile(cos,10):.6f} median={np.median(cos):.6f}", flush=True)

    # relationship with |D| -- correlation + quartile breakdown
    corr_pb = float(np.corrcoef(cos, maxabs_pb)[0, 1])
    corr_d = float(np.corrcoef(cos, maxabs_d)[0, 1])
    print(f"corr(cosine, |D_pb| post-anti_share) = {corr_pb:.4f}", flush=True)
    print(f"corr(cosine, |D_final| pre-anti_share/CPM) = {corr_d:.4f}", flush=True)

    order = np.argsort(maxabs_pb)
    q = np.array_split(order, 4)
    print("cosine by |D_pb| quartile (weakest -> strongest):", flush=True)
    quartile_lines = []
    for qi, idx in enumerate(q):
        line = (f"  Q{qi+1} (|D_pb| {maxabs_pb[idx].min():.3f}-{maxabs_pb[idx].max():.3f}): "
                f"cosine min={cos[idx].min():.4f} median={np.median(cos[idx]):.4f}")
        print(line, flush=True)
        quartile_lines.append(line)

    worst_idx = np.argsort(cos)[:15]
    print("worst 15 targets:", flush=True)
    worst_lines = []
    for i in worst_idx:
        line = f"  {perts[i]:14s} cosine={cos[i]:.6f} |D_pb|={maxabs_pb[i]:.4f} |D_final|={maxabs_d[i]:.4f}"
        print(line, flush=True)
        worst_lines.append(line)

    out = REPO / "reports" / "selfbest_diffspace_production_check.md"
    out.write_text(
        f"# Self-best (IPF) difference-space pseudobulk cosine, production scale (context A, 2026-09-28)\n\n"
        f"Recipe: D_final (3-source ratio-weighted, z-ramp+clip+promoter-override) + "
        f"anti_share(lambda={ANTI_SHARE_LAMBDA}) for pseudobulk target -- the actual \"initial d\" self-best "
        f"recipe, CPM={CPM_AMPLITUDE_ABS}, pseudobulk={PB_AMPLITUDE_ABS}.\n\n"
        f"diff-space pseudobulk cosine (n={len(perts)}): min={cos.min():.6f} "
        f"p10={np.percentile(cos,10):.6f} median={np.median(cos):.6f}\n\n"
        f"corr(cosine, |D_pb| post-anti_share) = {corr_pb:.4f}\n"
        f"corr(cosine, |D_final| pre-anti_share/CPM) = {corr_d:.4f}\n\n"
        f"### Cosine by |D_pb| quartile (weakest -> strongest)\n" + "\n".join(quartile_lines) + "\n\n"
        f"### Worst 15 targets\n" + "\n".join(worst_lines) + "\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
