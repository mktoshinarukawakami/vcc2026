"""2026-08-30 diagnostic: which v11 step inflates amplitude vs v9?

v9 real MSE raw 22.204 / NMAE raw 1.198  ->  v11 real 35.912 / 1.278.
User asks: analytic render or control-covariance removal?

Measures |D| p99 and mean row-L2 at every pipeline stage, compares the vote
combine to a v9-style blend combine on the identical source set, and simulates
the render (plain vs analytic bulk-match) on real context-A control cells to
quantify how each maps a target delta onto realised pseudobulk log2FC.

CLI: uv run --no-sync python scripts/diag_v11_amplitude.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_vcc_submission_v9_3src_gwps import build_3source_deltas  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from renderer_pds_topline import combine_blend, combine_vote, ctrl_cov_deflate, donor_svd  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
import json  # noqa: E402

DONOR_SVD_K, CTRL_COV_K, CLIP = 4, 20, (-3.0, 3.0)


def amp(D, label):
    rn = np.linalg.norm(D, axis=1)
    print(f"  {label:38s} |D|p99={np.percentile(np.abs(D),99):7.4f}  "
          f"|D|p999={np.percentile(np.abs(D),99.9):7.4f}  "
          f"mean_row_L2={rn.mean():8.3f}  frac|d|>3={(np.abs(D)>3).mean():.4f}")


def main():
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    sym2ens = load_symbol_to_ensembl_reference()
    axis_pos = {g: i for i, g in enumerate(resolve_active_axis().ensembl_ids)}
    wj = json.loads((REPO_ROOT / "reports" / "pds_topline_weights_official.json").read_text())
    eqw = dict(wj["equal_weights"])

    print("building 3 delta-suppliers...")
    sources0 = build_3source_deltas(perts, genes, sym2ens, axis_pos)

    print("\n=== STAGE-BY-STAGE AMPLITUDE (context-independent stages) ===")
    src_svd = donor_svd({s: dict(d) for s, d in sources0.items()}, perts, DONOR_SVD_K)

    D_blend, cov_b = combine_blend(perts, {s: dict(d) for s, d in src_svd.items()}, n_genes, 1.30)
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        if gi is not None:
            D_blend[i, gi] = 0.0
    D_blend_clip = np.clip(D_blend, *CLIP)
    amp(D_blend, "v9-style BLEND (donorSVD, a=1.3) preclip")
    amp(D_blend_clip, "v9-style BLEND postclip (no ctrlcov)")

    D_vote, cov_v = combine_vote(perts, {s: dict(d) for s, d in src_svd.items()}, n_genes, eqw)
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        if gi is not None:
            D_vote[i, gi] = 0.0
    amp(D_vote, "v11 VOTE (equal w) preclip, pre-ctrlcov")

    # ctrl-cov on context A (representative)
    print("\n=== ctrl-cov effect on VOTE D (context A) ===")
    ctx_ctrl = {}
    for ctx in ["A"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        cx = np.asarray(a.X.todense(), dtype=np.float64)
        ctx_ctrl[ctx] = cx
        Dc = ctrl_cov_deflate(D_vote.copy(), cx, CTRL_COV_K)
        amp(Dc, f"ctx {ctx}: VOTE after ctrl-cov-{CTRL_COV_K} (preclip)")
        amp(np.clip(Dc, *CLIP), f"ctx {ctx}: VOTE after ctrl-cov + clip  (== saved npy)")
        # also: blend D through the same ctrl-cov, for apples-to-apples
        Db = ctrl_cov_deflate(D_blend.copy(), cx, CTRL_COV_K)
        amp(np.clip(Db, *CLIP), f"ctx {ctx}: BLEND after ctrl-cov + clip")

    saved = np.load(REPO_ROOT / "data/interim/v11_D_final_A_equal.npy")
    amp(saved, "ctx A: saved v11_D_final_A_equal.npy")

    # ---- render simulation on context A ----
    print("\n=== RENDER SIM (context A, 40 perts, seed 111101): realised bulk log2FC vs target ===")
    self_log2fc, _, _ = v4.compute_signals(genes, perts)
    cx = ctx_ctrl["A"]
    D = np.clip(ctrl_cov_deflate(D_vote.copy(), cx, CTRL_COV_K), *CLIP)
    ntc_bulk = cx.sum(axis=0)
    ntc_cpm = ntc_bulk / ntc_bulk.sum() * 1e6
    gate = ntc_cpm > 5.0
    rng_master = np.random.default_rng(111101)
    sample = list(range(0, len(perts), max(1, len(perts) // 40)))[:40]

    rows_plain, rows_analytic, rows_target = [], [], []
    for i in sample:
        pert = perts[i]
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.choice(cx.shape[0], size=400, replace=False)
        base = cx[idx].copy()
        gi = gene_pos.get(pert)
        non_self = np.ones(n_genes, dtype=bool)
        if gi is not None:
            non_self[gi] = False
        downstream = D[i]
        modified = base.copy()
        modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]
        if gi is not None:
            pcl = np.clip(self_log2fc[pert] + rng.normal(0, v4.SELF_PER_CELL_SD, 400), *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** pcl)
        ot, nt = base.sum(1), modified.sum(1)
        modified *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
        plain = stochastic_round(modified, rng)

        realized = plain.sum(0)
        realized_cpm = realized / realized.sum() * 1e6
        tgt_cpm = ntc_cpm.copy()
        tgt_cpm[non_self] *= 2.0 ** downstream[non_self]
        tgt_cpm = tgt_cpm / tgt_cpm.sum() * 1e6
        corr = np.clip(np.where(realized_cpm > 1e-9, tgt_cpm / realized_cpm, 1.0), 0.2, 5.0)
        if gi is not None:
            corr[gi] = 1.0
        m2 = plain.astype(np.float64) * corr[None, :]
        ot2, nt2 = plain.sum(1), m2.sum(1)
        m2 *= np.where(nt2 > 0, ot2 / np.maximum(nt2, 1e-12), 1.0)[:, None]
        analytic = stochastic_round(m2, rng)

        g = gate & non_self
        pc = plain.sum(0); pc = pc / pc.sum() * 1e6
        ac = analytic.sum(0); ac = ac / ac.sum() * 1e6
        l2fc_plain = np.log2((pc[g] + 1e-9) / (ntc_cpm[g] + 1e-9))
        l2fc_analytic = np.log2((ac[g] + 1e-9) / (ntc_cpm[g] + 1e-9))
        l2fc_target = downstream[g]
        rows_plain.append(l2fc_plain); rows_analytic.append(l2fc_analytic); rows_target.append(l2fc_target)

    P = np.concatenate(rows_plain); A = np.concatenate(rows_analytic); Tt = np.concatenate(rows_target)
    for nm, V in [("target delta (input)", Tt), ("PLAIN realised l2fc", P), ("ANALYTIC realised l2fc", A)]:
        print(f"  {nm:26s} RMS={np.sqrt((V**2).mean()):.4f}  p99|.|={np.percentile(np.abs(V),99):.4f}  "
              f"mean|.|={np.abs(V).mean():.4f}")
    # slope realised ~ target (through origin)
    for nm, V in [("PLAIN", P), ("ANALYTIC", A)]:
        slope = (V * Tt).sum() / (Tt * Tt).sum()
        rms_err = np.sqrt(((V - Tt) ** 2).mean())
        print(f"  {nm:9s} realised = {slope:.3f} * target   RMS(realised-target)={rms_err:.4f}")
    print(f"\n  ratio ANALYTIC/PLAIN of mean|l2fc| = {np.abs(A).mean()/np.abs(P).mean():.3f}")
    print(f"  ratio ANALYTIC/PLAIN of RMS l2fc    = {np.sqrt((A**2).mean())/np.sqrt((P**2).mean()):.3f}")


if __name__ == "__main__":
    main()
