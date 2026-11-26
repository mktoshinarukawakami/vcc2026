"""VCC2026 leaderboard submission v2: adds real target-gene self-knockdown
signal (from orion's pseudobulk self_log2fc, which covers all 300 official
targets since orion is genome-wide) on top of the v1 noise baseline.

v1 (random-baseline-v1) predicted pure noise around real control cells --
zero perturbation-specific information, and scored at the discrimination
metrics' chance level (~0.5 scaled) as expected. This version keeps the
same control-resample + jitter base (so it's still "roughly random" for
every gene EXCEPT the target), but additionally suppresses each
perturbation's own target gene by its orion-measured fold change --
transferred across cell line/context, since a guide's suppression of its
own transcript is a direct mechanistic effect, not a downstream one.

self_log2fc is clipped to [-5, 2] before use: orion's pseudobulk-level
epsilon artifact (documented in reports/adapter_orion.md's pooled_kd_check
discussion) produces some values as extreme as -33 for genes that hit exact
zero in the aggregated pseudobulk sum -- not a real 8-billion-fold
knockdown, just a division-by-near-zero artifact. -5 (~97% reduction) is
already a strong/complete knockdown; there is no biological reason to go
further than that from a single aggregate point estimate.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference

REPO_ROOT = Path(__file__).resolve().parents[1]
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_DIR = REPO_ROOT / "data" / "interim" / "vcc_submission_v2"
CELLS_PER_PERT = 400
LOG2FC_CLIP = (-5.0, 2.0)
SEED = 43


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()

    sym2ens = load_symbol_to_ensembl_reference()
    target_ensembl = {p: sym2ens[p] for p in perts if p in sym2ens}
    print(f"resolved {len(target_ensembl)}/{len(perts)} official targets to Ensembl")

    orion_pb = pd.read_parquet(
        REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet",
        columns=["target_gene", "kd_quality", "self_log2fc"],
    )
    orion_pb = orion_pb[orion_pb["kd_quality"].isin(["pass", "fail"])]
    avg_log2fc = orion_pb.groupby("target_gene")["self_log2fc"].mean()

    target_fc: dict[str, float] = {}
    n_covered = 0
    for p in perts:
        ens = target_ensembl.get(p)
        log2fc = avg_log2fc.get(ens) if ens else None
        if log2fc is None:
            target_fc[p] = 1.0  # no orion signal for this target -- leave unperturbed (honest, not invented)
            continue
        clipped = float(np.clip(log2fc, *LOG2FC_CLIP))
        target_fc[p] = float(2.0**clipped)
        n_covered += 1
    print(f"applying orion-derived self-knockdown to {n_covered}/{len(perts)} targets")

    context_pieces = []
    context_labels: list[str] = []
    target_labels: list[str] = []

    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        n_ctrl = ctrl_X.shape[0]
        for pert in perts:
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            factors = rng.lognormal(mean=0.0, sigma=0.15, size=CELLS_PER_PERT)
            jittered = base * factors[:, None]
            gi = gene_pos[pert]
            jittered[:, gi] *= target_fc[pert]
            noisy = rng.poisson(jittered).astype(np.int64)
            context_pieces.append(sp.csr_matrix(noisy))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT
        print(f"context {ctx} done, n_ctrl={n_ctrl}")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    print(pred)
    print("max counts per cell:", np.asarray(X.sum(axis=1)).max())
    print("nnz:", X.nnz)
    out_path = OUT_DIR / "prediction_v2.h5ad"
    pred.write_h5ad(out_path)
    print(f"written {out_path}")


if __name__ == "__main__":
    main()
