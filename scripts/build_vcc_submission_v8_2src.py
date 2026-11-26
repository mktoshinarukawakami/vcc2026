"""VCC2026 submission v8 (2026-08-29) -- bare transfer backbone, 2-source
baseline (HCT116 + HEK293T), per explicit user instruction.

This is the "2-source" half of a planned A/B comparison: K562 (replogle) is
being investigated as a 3rd source in parallel (K562-essential gives 0/300
coverage on the official panel; K562-genome-wide bulk file gives 271/300, a
65.8GB full-fidelity singlecell download is still pending a go/no-go decision
-- see reports/backbone_300panel_coverage.md and
reports/replogle_gwps_bulk_investigation.md). This script deliberately builds
the 2-source version as an independent, submittable baseline NOW so its real
leaderboard result becomes the reference point the eventual 3-source design
is measured against -- do not wait on the K562 decision to submit this.

Design (bare backbone, no accumulated tricks -- see
reports/backbone_ladder_and_mechanism.md and reports/backbone_param_sweep.md
for the harness validation this is built from):
  refs = orion HCT116 + orion HEK293T (2 sources)
  decomposition: template_weight=0 (template fully removed, specific_p only)
  conserved_score = abs_sum_n = |sum(sign(delta_s))| / 2   (2 sources here,
    not 3 -- the denominator always equals the number of ACTIVE sources,
    matching renderer_transfer_backbone.combine_and_decompose)
  conserved_alpha = 1.30
  shrinkage = 1.0 (no damping)
  denoiser: none
  Poisson-free rendering kept (bootstrap w/o replacement + stochastic
  rounding, no per-cell Poisson resampling) -- orthogonal to the backbone
  question, kept from all prior designs.
Explicitly EXCLUDED: Gram whitening, z-branch alpha-compression, |r|
co-expression tiering, tiered kappa. Self-target log2FC injection (the
target's own KD magnitude) is kept, sourced from v4.compute_signals'
orion-POOLED self_log2fc -- unrelated to the source-decomposition question,
unchanged from all prior designs including the harness backbone script.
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
from build_vcc_submission_v7 import validate_submission  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from renderer_transfer_backbone import combine_and_decompose  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "vcc_submission_v8_2src"
CELLS_PER_PERT = 400
TEMPLATE_WEIGHT = 0.0
CONSERVED_ALPHA = 1.30
SHRINKAGE = 1.0
CONS_DEF = "abs_sum_n"
CLIP = (-3.0, 3.0)
MAX_TOTAL_PER_CELL = 1e6
MAX_NNZ = 4.75e9
SEED = 80801


def build_2source_deltas(perts: list[str], genes: list[str], sym2ens: dict, axis_pos: dict):
    """{source_name: {pert_symbol: delta_on_official_18533_symbol_axis}} for
    HCT116/HEK293T, mirroring renderer_transfer_backbone.build_three_source_deltas
    but keyed by SYMBOL (perts/genes here are the official panel's symbols,
    not the canonical Ensembl axis the harness used directly)."""
    local_to_axis = np.array([axis_pos.get(sym2ens.get(g), -1) if sym2ens.get(g) else -1 for g in genes])
    valid = local_to_axis >= 0
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"  gene axis: {int(valid.sum())}/{len(genes)} official genes resolve to the canonical axis")

    def remap(delta_full_by_ens: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        out = {}
        for p in perts:
            ens = sym2ens.get(p)
            if ens is None:
                continue
            arr = delta_full_by_ens.get(ens)
            if arr is None:
                continue
            local_arr = np.zeros(len(genes))
            local_arr[valid] = arr[local_to_axis[valid]]
            gi = gene_pos.get(p)  # zero the self-position (handled separately via self_log2fc)
            if gi is not None:
                local_arr[gi] = 0.0
            out[p] = local_arr
        return out

    hct116 = remap(load_source_delta("orion", "HCT116", "none"))
    hek293t = remap(load_source_delta("orion", "HEK293T", "none"))
    return {"HCT116": hct116, "HEK293T": hek293t}


def build_prediction(genes, perts, contexts_data, self_log2fc, D, seed):
    gene_pos = {g: i for i, g in enumerate(genes)}
    rng_master = np.random.default_rng(seed)
    context_pieces, context_labels, target_labels = [], [], []
    reuse_stats = {}

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        cell_use_count = np.zeros(n_ctrl, dtype=np.int64)

        for i, pert in enumerate(perts):
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            idx = rng.choice(n_ctrl, size=CELLS_PER_PERT, replace=False)
            cell_use_count[idx] += 1
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            downstream = D[i]
            modified = base.copy()
            modified[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

            original_total = base.sum(axis=1)
            new_total = modified.sum(axis=1)
            restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
            modified *= restore_factor[:, None]

            final = stochastic_round(modified, rng)
            context_pieces.append(sp.csr_matrix(final))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT

        reuse_stats[ctx] = {
            "n_ctrl": int(n_ctrl), "total_draws": int(cell_use_count.sum()),
            "cells_used_gt1x": int((cell_use_count > 1).sum()),
            "max_reuse": int(cell_use_count.max()),
        }
        print(f"context {ctx} done. reuse: {reuse_stats[ctx]}")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)), reuse_stats


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets")
    print(f"config: n_sources=2 (HCT116,HEK293T), template_weight={TEMPLATE_WEIGHT}, "
          f"conserved_alpha={CONSERVED_ALPHA}, shrinkage={SHRINKAGE}, cons_def={CONS_DEF}, "
          f"no z-branch, no whitening, no |r| tiering")

    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print("\ncomputing self_log2fc (orion-pooled, unchanged from all prior designs)...")
    self_log2fc, _old_delta, _old_z = v4.compute_signals(genes, perts)

    print("\nbuilding 2-source deltas (HCT116, HEK293T)...")
    sources = build_2source_deltas(perts, genes, sym2ens, axis_pos)
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} targets covered")

    print("\ncombining + decomposing...")
    D, covered = combine_and_decompose(perts, sources, len(genes), n_sources=2,
                                        template_weight=TEMPLATE_WEIGHT,
                                        conserved_alpha=CONSERVED_ALPHA,
                                        shrinkage=SHRINKAGE, cons_def=CONS_DEF)
    n_fallback = int((~covered).sum())
    print(f"  {n_fallback}/{len(perts)} targets fell back to panel-mean (no source speaks)")

    print("\nloading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    print("\n=== building prediction (v8: bare backbone, 2-source, tw=0, alpha=1.3, shrink=1.0) ===")
    pred, reuse_stats = build_prediction(genes, perts, contexts_data, self_log2fc, D, seed=SEED)
    print(pred)

    print("\n=== validating ===")
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for p in problems:
        print(" -", p)

    out_path = OUT_ROOT / "prediction_v8_2src_bare_backbone.h5ad"
    pred.write_h5ad(out_path)
    print(f"\nwritten {out_path}")

    hard_problems = [p for p in problems if not p.startswith("[EXPECTED") and not p.startswith("[CHECK")]
    report_lines = [
        "# VCC2026 submission v8: bare backbone, 2-source (HCT116+HEK293T) baseline\n",
        f"File: `{out_path}`\n",
        f"Config: no-Poisson renderer, decomposition (template_weight={TEMPLATE_WEIGHT}), "
        f"conserved_alpha={CONSERVED_ALPHA} (cons_def={CONS_DEF}, n_sources=2), "
        f"shrinkage={SHRINKAGE}. NO z-branch, NO Gram whitening, NO |r| tiering.\n",
        f"Shape: {pred.shape}\n",
        f"{n_fallback}/{len(perts)} targets fell back to panel-mean (no source among HCT116/HEK293T speaks)\n",
    ]
    if hard_problems:
        report_lines.append("## HARD VALIDATION FAILURES -- DO NOT SUBMIT UNTIL FIXED\n")
        for p in hard_problems:
            report_lines.append(f"- {p}")
    else:
        report_lines.append("## All hard validation checks PASSED\n")
    report_lines.append("\n## Expected/informational notes (not failures)\n")
    for p in problems:
        if p.startswith("[EXPECTED") or p.startswith("[CHECK"):
            report_lines.append(f"- {p}")
    report_text = "\n".join(report_lines)
    (REPO_ROOT / "reports" / "vcc_submission_v8_2src_validation.md").write_text(report_text)
    print(f"\nwritten {REPO_ROOT / 'reports' / 'vcc_submission_v8_2src_validation.md'}")
    print(report_text)


if __name__ == "__main__":
    main()
