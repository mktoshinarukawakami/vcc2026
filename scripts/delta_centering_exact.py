"""Why population-weighted centering (delta_centering_experiment.py, all 5
variants including the Jensen-corrected "linear" one) still failed: it
computes m from the CONTROL POPULATION's mean CPM, but restore_factor for any
one cell depends on THAT CELL's own raw counts, which are sparse and highly
uneven across genes (a handful of genes typically carry most of one cell's
UMI budget, and which genes those are varies cell to cell). A population
average is not that cell's actual weight vector, so a population-level m
cannot exactly cancel a per-cell effect.

Exact fix: solve for m PER CELL, and restrict the whole renormalization to
ONLY the touched-gene subset (target gene + orion-resolved non-self genes),
leaving every other gene in the transcriptome completely untouched (no
whole-transcriptome restore at all). Per cell, for the touched mask T:

    m_cell = log2( sum_{g in T} base[cell,g] * 2**delta_g / sum_{g in T} base[cell,g] )
    final[cell,g] = base[cell,g] * 2**(delta_g - m_cell)   for g in T
    final[cell,g] = base[cell,g]                            otherwise

By construction sum_g final[cell,g] = sum_g base[cell,g] EXACTLY for every
cell (algebra in the module docstring below), so the old blanket "restore
total across all 18,533 genes" step is no longer needed at all -- it's
replaced by an exact, local, per-cell identity on just the touched genes.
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
from nmae_diagnosis import (  # noqa: E402
    CONTROLS_DIR, GATE_CPM_MIN, CELLS_PER_PERT, N_SUBSAMPLE_PERTS,
    real_control_cpm_mean, group_cpm_mean,
)
from delta_centering_experiment import resolved_mask_for  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "delta_centering_exact.md"
KAPPA = 0.15
FLOOR_MEAN = 0.01


def build_exact(genes, perts, contexts, self_on, delta_on, self_log2fc, delta, z,
                 resolved, ctrl_cpm, apply_floor, seed_master):
    gene_pos = {g: i for i, g in enumerate(genes)}
    rng_master = np.random.default_rng(seed_master)
    non_target_gate_lfc = []

    for ctx in contexts:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        n_ctrl = ctrl_X.shape[0]
        gate_mask_ctx = ctrl_cpm[ctx] >= GATE_CPM_MIN
        for pert in perts:
            seed = rng_master.integers(0, 2**31 - 1)
            rng = np.random.default_rng(seed)
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            # combined per-gene log2fc: target's own self_log2fc (varies per cell) +
            # downstream shrink*kappa*delta on resolved non-self genes. Build as a
            # (n_cells, n_genes) array directly so target and downstream share ONE
            # exact per-cell renormalization pass.
            combined = np.zeros((CELLS_PER_PERT, len(genes)))
            touched = np.zeros(len(genes), dtype=bool)

            if self_on and gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                combined[:, gi] = per_cell_log2fc
                touched[gi] = True

            if delta_on:
                d, zg = delta[pert], z[pert]
                shrink = (zg**2) / (zg**2 + v4.LAMBDA)
                downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
                apply_mask = resolved & non_self_mask
                combined[:, apply_mask] = downstream_log2fc[apply_mask][None, :]
                touched |= apply_mask

            if not touched.any():
                final = base.copy()
            else:
                base_t = base[:, touched]              # (400, k)
                lin = 2.0 ** combined[:, touched]        # (400, k)
                weighted_lin_sum = (base_t * lin).sum(axis=1)   # (400,)
                base_t_sum = base_t.sum(axis=1)                  # (400,)
                with np.errstate(divide="ignore", invalid="ignore"):
                    m_cell = np.where(base_t_sum > 0, np.log2(weighted_lin_sum / np.maximum(base_t_sum, 1e-300)), 0.0)
                final = base.copy()
                final[:, touched] = base_t * (2.0 ** (combined[:, touched] - m_cell[:, None]))

            if apply_floor:
                final[:, gate_mask_ctx] = np.maximum(final[:, gate_mask_ctx], FLOOR_MEAN)

            noisy = rng.poisson(final).astype(np.float64)
            pred_cpm, _ = group_cpm_mean(noisy)
            lfc = np.log2((pred_cpm + 1e-9) / (ctrl_cpm[ctx] + 1e-9))
            gate_mask = non_self_mask & gate_mask_ctx
            non_target_gate_lfc.append(lfc[gate_mask])

    arr = np.concatenate(non_target_gate_lfc)
    return {
        "n": len(arr),
        "median": float(np.median(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p95": float(np.percentile(arr, 95)),
        "frac_positive": float((arr > 0).mean()),
    }


def main() -> None:
    genes_ctrl = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    all_perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    contexts = ["A", "B", "C"]

    print("loading real control CPM means per context...")
    ctrl_cpm = {}
    for ctx in contexts:
        m, genes_c, _ = real_control_cpm_mean(ctx)
        assert genes_c == genes_ctrl
        ctrl_cpm[ctx] = m

    print("computing orion transfer signals...")
    self_log2fc, delta, z = v4.compute_signals(genes_ctrl, all_perts)
    resolved = resolved_mask_for(genes_ctrl)

    rng = np.random.default_rng(777)
    sub_perts = list(rng.choice(all_perts, size=N_SUBSAMPLE_PERTS, replace=False))

    conditions = [
        ("A: self OFF/delta OFF, no floor", False, False, False, 9001),
        ("C: self OFF/delta ON, no floor", False, True, False, 9002),
        ("D: self ON/delta ON, no floor", True, True, False, 9003),
        ("C: self OFF/delta ON, with floor", False, True, True, 9002),
        ("D: self ON/delta ON, with floor", True, True, True, 9003),
    ]

    lines = ["# Exact per-cell, touched-subset-only renormalization\n"]
    lines.append(f"kappa={KAPPA}, floor_mean={FLOOR_MEAN}, {N_SUBSAMPLE_PERTS}-pert subsample (seed 777).\n")
    lines.append("| condition | median | p5 | p95 | positive% |")
    lines.append("|---|---|---|---|---|")
    for label, self_on, delta_on, floor_on, seed in conditions:
        summary = build_exact(genes_ctrl, sub_perts, contexts, self_on, delta_on, self_log2fc, delta, z,
                               resolved, ctrl_cpm, floor_on, seed)
        ok = abs(summary["median"]) < 0.005 and 0.45 < summary["frac_positive"] < 0.55
        lines.append(f"| {label} | {summary['median']:.6f} | {summary['p5']:.4f} | {summary['p95']:.4f} | "
                      f"{summary['frac_positive']*100:.2f}% |" + (" **PASS**" if ok else ""))
        print(label, summary, "PASS" if ok else "")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
