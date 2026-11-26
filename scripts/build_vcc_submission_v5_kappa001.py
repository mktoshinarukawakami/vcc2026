"""Final V5 submission (2026-08-27): plain v4-style renderer only (no Layer3,
no zero-floor, no sharpening -- all confounds off, matching exactly what was
harness-validated), with KAPPA lowered to 0.01. This is the config selected
by scripts/nmae_kappa_pds_reach_sweep.py (Jurkat: NMAE=1.019 at kappa=0.01,
only kappa under the 1.02 target) and confirmed on RPE-1
(scripts/nmae_kappa_rpe1_confirm.py: NMAE=1.010 at kappa=0.01). Goal: raw
NMAE close to the scaled-0 floor (was -0.950 at kappa=0.3), recovering
Overall by roughly +0.158 vs the prior slot-A submission.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from delta_centering_experiment import resolved_mask_for  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "vcc_submission_v5_kappa001"
CELLS_PER_PERT = 400
KAPPA = 0.01
LAMBDA = 1.0


def build_prediction(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed) -> ad.AnnData:
    rng_master = np.random.default_rng(seed)
    gene_pos = {g: i for i, g in enumerate(genes)}
    context_pieces, context_labels, target_labels = [], [], []

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        for pert in perts:
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            d, zg = delta[pert], z[pert]
            shrink = (zg**2) / (zg**2 + LAMBDA)
            downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
            apply_mask = resolved & non_self_mask

            modified = base.copy()
            modified[:, apply_mask] *= 2.0 ** downstream_log2fc[apply_mask][None, :]
            final = rng.poisson(modified).astype(np.float64)

            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

            context_pieces.append(sp.csr_matrix(final.astype(np.int64)))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT
        print(f"context {ctx} done")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def validate_submission(pred: ad.AnnData, genes: list[str], perts: list[str]) -> list[str]:
    problems = []
    if list(pred.var_names) != genes:
        problems.append("var_names do not match gene_names.csv order exactly")
    if "non-targeting" in set(pred.obs["target_gene"]):
        problems.append("found non-targeting rows -- must not be present")
    for ctx in ["A", "B", "C"]:
        sub = pred.obs[pred.obs["context"] == ctx]
        counts = sub["target_gene"].value_counts()
        if set(counts.index) != set(perts):
            problems.append(f"context {ctx}: target set does not match the 300 official perts exactly")
        if not (counts == CELLS_PER_PERT).all():
            bad = counts[counts != CELLS_PER_PERT]
            problems.append(f"context {ctx}: {len(bad)} perturbations do not have exactly {CELLS_PER_PERT} cells")
    X = pred.X
    if X.min() < 0:
        problems.append("negative values present")
    if not np.allclose(X.data, np.round(X.data)):
        problems.append("non-integer values present")
    if not sp.issparse(X):
        problems.append("X is not sparse")
    return problems


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets, KAPPA={KAPPA}")

    print("computing orion transfer signals (self_log2fc, delta, z)...")
    self_log2fc, delta, z = v4.compute_signals(genes, perts)
    resolved = resolved_mask_for(genes)
    print(f"resolved: {resolved.sum()}/{len(genes)} genes")

    print("loading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    print("\n=== building prediction (kappa=0.01, Layer3 off) ===")
    pred = build_prediction(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed=5005)
    problems = validate_submission(pred, genes, perts)
    print(f"validation: {'OK' if not problems else problems}")
    print(pred)
    out_path = OUT_ROOT / "prediction_v5_kappa001.h5ad"
    pred.write_h5ad(out_path)
    print(f"written {out_path}")

    if problems:
        print("\n*** VALIDATION PROBLEMS FOUND -- DO NOT PACKAGE/SUBMIT UNTIL FIXED ***")
        print(problems)


if __name__ == "__main__":
    main()
