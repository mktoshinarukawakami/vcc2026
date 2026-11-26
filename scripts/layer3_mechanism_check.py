"""Layer 3 mechanism check (2026-08-27): does S_p actually control the
significant gene set, or is JAC/FID staying flat (0.089/0.622 across
S_p=30/5/OFF) because the compression isn't actually separating S_p from
noise? Builds the S_p=30 prediction for a sample of Jurkat perturbations,
runs REAL Wilcoxon DE (same compute_de_vcc2026 path as everywhere else this
session) on prediction-vs-its-own-control, and checks:

  1. n_real per perturbation vs |S_p|=30
  2. overlap between the significant set and S_p
  3. p-value distribution: S_p genes vs non-S_p genes (expect S_p skewed
     toward small p, non-S_p roughly uniform/null-like)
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
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
REPORT_PATH = REPO_ROOT / "reports" / "layer3_mechanism_check.md"
KAPPA = 0.3
LAMBDA = 1.0
SIGMA = 0.1
N_PRED = 30
N_SAMPLE_PERTS = 20
SEED = 999


def main() -> None:
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    all_targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    rng_pick = np.random.default_rng(SEED)
    sample_targets = list(rng_pick.choice(all_targets, size=min(N_SAMPLE_PERTS, len(all_targets)), replace=False))
    print(f"sampling {len(sample_targets)} perturbations for this check")

    delta, z, self_log2fc = compute_signals_ensembl(genes, sample_targets)
    resolved = np.ones(len(genes), dtype=bool)

    rng_master = np.random.default_rng(SEED + 1)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    s_p_by_pert = {}

    for pert in sample_targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        d_raw, zg = delta[pert], z[pert]
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d_raw * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
        apply_mask = resolved & non_self_mask

        # Stage 1 (2026-08-27): delta applied ONLY within S_p, matching the
        # ORIGINAL spec -- non-S_p genes are pure, unmodified bootstrap (no
        # shift at all). This deliberately reintroduces the PDS-across-slots
        # mismatch (accepted for this stage) to isolate whether S_p properly
        # controls the significant set once it's the ONLY source of any
        # deterministic per-gene shift.
        candidate_idx = np.flatnonzero(apply_mask)
        order = candidate_idx[np.argsort(-np.abs(d_raw[candidate_idx]))]
        n_pred = min(N_PRED, len(order))
        s_p = order[:n_pred]
        s_p_by_pert[pert] = set(s_p.tolist())

        # non-S_p: literally the bootstrapped real cell values, no extra Poisson
        # layer on top -- testing whether double-resampling (already-real counts
        # treated as a fresh Poisson MEAN) was itself adding enough spurious
        # variance/asymmetry to trigger significance broadly.
        final = base.copy()
        if n_pred > 0:
            shifted = base[:, s_p] * (2.0 ** downstream_log2fc[s_p][None, :])
            mean_shifted = shifted.mean(axis=0, keepdims=True)
            compressed = mean_shifted + SIGMA * (shifted - mean_shifted)
            final[:, s_p] = np.maximum(np.round(compressed), 0.0)

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

        rows.append(final.astype(np.int64))
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))

    print("computing real Wilcoxon DE on the S_p=30 prediction vs its own control...")
    de = compute_de_vcc2026(pred, groupby="target_gene").to_pandas()

    lines = ["# Layer 3 mechanism check: does S_p actually control significance?\n"]
    lines.append(f"kappa={KAPPA}, lambda={LAMBDA}, sigma={SIGMA}, |S_p|={N_PRED}, "
                 f"{len(sample_targets)} sampled Jurkat perturbations.\n")
    lines.append("Expected if the mechanism works: n_real close to 30, high overlap between the "
                 "significant set and S_p, S_p p-values skewed low, non-S_p p-values ~uniform.\n")

    gene_pos_arr = {g: i for i, g in enumerate(genes)}
    summary_rows = []
    all_sp_p, all_nonsp_p = [], []
    for pert in sample_targets:
        sub = de[de["target"] == pert]
        sig = sub[sub["p_adj"] < 0.05]
        n_real = len(sig)
        s_p_idx = s_p_by_pert[pert]
        s_p_genes = {genes[i] for i in s_p_idx}
        sig_genes = set(sig["feature"])
        overlap = len(s_p_genes & sig_genes)

        sub_indexed = sub.set_index("feature")
        for g in genes:
            if g not in sub_indexed.index:
                continue
            pv = sub_indexed.loc[g, "p_value"]
            if isinstance(pv, pd.Series):
                pv = pv.iloc[0]
            if gene_pos_arr[g] in s_p_idx:
                all_sp_p.append(pv)
            else:
                all_nonsp_p.append(pv)

        summary_rows.append({"target": pert, "n_real": n_real, "|S_p|": len(s_p_idx),
                             "overlap(sig, S_p)": overlap, "overlap_frac_of_Sp": overlap / max(len(s_p_idx), 1)})

    summary = pd.DataFrame(summary_rows)
    lines.append("## Per-perturbation n_real vs S_p overlap\n")
    lines.append(summary.to_string(index=False))
    lines.append("")
    lines.append(f"mean n_real = {summary['n_real'].mean():.1f} (target: ~{N_PRED})")
    lines.append(f"mean overlap fraction of S_p that IS significant = {summary['overlap_frac_of_Sp'].mean():.3f}\n")

    sp_p = np.array(all_sp_p)
    nonsp_p = np.array(all_nonsp_p)
    lines.append("## p-value distributions\n")
    lines.append(f"S_p genes (n={len(sp_p)}): median p={np.median(sp_p):.4f}, "
                 f"fraction p<0.05 = {(sp_p < 0.05).mean():.4f}")
    lines.append(f"non-S_p genes (n={len(nonsp_p)}): median p={np.median(nonsp_p):.4f}, "
                 f"fraction p<0.05 = {(nonsp_p < 0.05).mean():.4f}")
    lines.append("(non-S_p should be close to a uniform[0,1] null: median~0.5, fraction p<0.05~0.05)\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(f"mean n_real={summary['n_real'].mean():.1f}, mean overlap_frac={summary['overlap_frac_of_Sp'].mean():.3f}")
    print(f"S_p median p={np.median(sp_p):.4f}, non-S_p median p={np.median(nonsp_p):.4f}")


if __name__ == "__main__":
    main()
