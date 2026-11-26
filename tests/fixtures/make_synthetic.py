"""Synthetic AnnData + ground truth for Phase 0 validation.

Generates a small, fully-known perturb-seq-like dataset: some target genes get
a real injected knockdown-like effect on themselves (and, for a couple, on a
downstream gene), the rest are true nulls. Used to prove that:

1. the four normalized tables (pseudobulk / guide_level / de_table /
   noise_model) can be assembled and pass their pandera schemas, and
2. `vcc2026.de.recompute.compute_de_vcc2026` recovers the injected truth
   (seeded genes significant, null genes at ~5% FDR).

All randomness goes through `numpy.random.default_rng(seed)` per CLAUDE.md R4.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd

DATASET_ID = "vcc2025"
CELL_LINE = "SYN1"
CONTEXT = "none"
CONTROL_LABEL = "non-targeting"

N_GENES = 400
N_LOW_EXPR_GENES = 60  # fail the 5 CPM gate by construction
N_TARGETS = 24
N_NTC_IDS = 4
GUIDES_PER_TARGET = 2
CELLS_PER_GROUP = 250

# Which of the N_TARGETS get a real self-knockdown effect, and by how much
# (log2fc of the target gene's own expression). The rest are true nulls
# (no injected effect anywhere) so their DE hits define the false-positive rate.
KNOCKDOWN_LOG2FC = -2.5
N_TRUE_KNOCKDOWNS = 12


@dataclass
class SyntheticFixture:
    adata: ad.AnnData  # cells x genes, obs: target_gene, guide_id, cell_line, context
    genes: list[str]
    target_genes: list[str]
    true_knockdown_targets: set[str]  # target genes with a real injected self-effect
    null_targets: set[str]  # target genes with NO injected effect anywhere (true nulls)
    low_expr_genes: set[str]  # genes below the 5 CPM control-mean gate


def make_synthetic(seed: int = 0) -> SyntheticFixture:
    rng = np.random.default_rng(seed)

    genes = [f"ENSG{i:08d}" for i in range(N_GENES)]
    targets = [f"ENSG{i:08d}" for i in range(N_GENES - N_TARGETS, N_GENES)]  # last N_TARGETS genes are also targets
    low_expr = set(rng.choice(genes[:-N_TARGETS], size=N_LOW_EXPR_GENES, replace=False))

    true_kd = set(rng.choice(targets, size=N_TRUE_KNOCKDOWNS, replace=False))
    null_targets = set(targets) - true_kd

    base_mean = rng.uniform(20.0, 300.0, size=N_GENES)
    low_idx = [genes.index(g) for g in low_expr]
    base_mean[low_idx] = rng.uniform(0.01, 0.3, size=len(low_idx))  # ~<5 CPM once normalized

    def sample_block(n_cells: int, means: np.ndarray) -> np.ndarray:
        lib_scale = rng.uniform(0.85, 1.15, size=(n_cells, 1))
        return rng.poisson(means[None, :] * lib_scale).astype(np.float32)

    blocks = []
    obs_target = []
    obs_guide = []

    # NTC cells, split across several ntc_ids (batches), all drawn from the same baseline
    for i in range(N_NTC_IDS):
        n = CELLS_PER_GROUP // N_NTC_IDS
        blocks.append(sample_block(n, base_mean))
        obs_target += [CONTROL_LABEL] * n
        obs_guide += [f"NTC_{i}"] * n

    # perturbed cells: one group per target gene, split across its guides
    gene_index = {g: i for i, g in enumerate(genes)}
    for tgt in targets:
        pert_mean = base_mean.copy()
        if tgt in true_kd:
            pert_mean[gene_index[tgt]] = base_mean[gene_index[tgt]] * (2.0**KNOCKDOWN_LOG2FC)
        n_per_guide = CELLS_PER_GROUP // GUIDES_PER_TARGET
        for g in range(GUIDES_PER_TARGET):
            blocks.append(sample_block(n_per_guide, pert_mean))
            obs_target += [tgt] * n_per_guide
            obs_guide += [f"{tgt}_g{g}"] * n_per_guide

    X = np.vstack(blocks)
    obs = pd.DataFrame(
        {
            "target_gene": obs_target,
            "guide_id": obs_guide,
            "cell_line": CELL_LINE,
            "context": CONTEXT,
        }
    )
    var = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=X, obs=obs, var=var)

    return SyntheticFixture(
        adata=adata,
        genes=genes,
        target_genes=targets,
        true_knockdown_targets=true_kd,
        null_targets=null_targets,
        low_expr_genes=low_expr,
    )
