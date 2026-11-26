"""VCC2026 submission v10 shrinkage sweep (2026-08-29c) -- direct real-leaderboard
calibration, per explicit user instruction: harness MSE raw (4.70 Jurkat /
2.56 RPE-1) diverged from the real val-LB MSE raw (22.204, v9's actual
result) by 5-8x, so harness-optimal shrinkage is not trustworthy for picking
the real value -- with 2 submission slots/day, measuring directly on the
real leaderboard is faster than more harness calibration.

IDENTICAL to v9 (build_vcc_submission_v9_3src_gwps.py) in every respect
EXCEPT shrinkage, per explicit instruction ("shrinkage 以外は一切変えないで
ください"): 3-source (HCT116+HEK293T+K562-GWPS-bulk), template_weight=0,
conserved_alpha=1.30, cons_def=abs_sum_n, denoiser off, no z-branch/whitening/
|r| tiering, Poisson-free stochastic rounding, same self_log2fc (v4-pooled-
orion). Two slots planned for "tomorrow" (fresh daily allowance):

  slot A: shrinkage=0.5   -- python3 build_vcc_submission_v10_shrink_sweep.py A 0.5
  slot B: shrinkage=0.25  -- python3 build_vcc_submission_v10_shrink_sweep.py B 0.25

Combined with v9's already-real shrinkage=1.0 point (MSE raw=22.204,
PDS=0.641, Overall=0.0091), gives 3 points to plot the real MSE-vs-shrinkage
and PDS-vs-shrinkage curves and locate where MSE raw crosses 1.0, what PDS
costs at that point, and where Overall peaks. NOT submitted by this script --
build + validate only; submission is a separate explicit step per slot,
saved for "tomorrow" per user's own timing.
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
from build_vcc_submission_v7 import validate_submission  # noqa: E402
from build_vcc_submission_v8_2src import build_prediction  # noqa: E402
from build_vcc_submission_v9_3src_gwps import build_3source_deltas, check_delta_matrix_variance  # noqa: E402
from renderer_transfer_backbone import combine_and_decompose  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
TEMPLATE_WEIGHT = 0.0
CONSERVED_ALPHA = 1.30
CONS_DEF = "abs_sum_n"

SLOT = sys.argv[1] if len(sys.argv) > 1 else "A"
SHRINKAGE = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
SEED = 90901 + (1 if SLOT == "A" else 2)  # distinct seed per slot, same family as v9's 90901

OUT_ROOT = REPO_ROOT / "data" / "interim" / f"vcc_submission_v10_slot{SLOT}_shrink{SHRINKAGE}"


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets")
    print(f"config: n_sources=3 (HCT116,HEK293T,K562-GWPS-bulk), template_weight={TEMPLATE_WEIGHT}, "
          f"conserved_alpha={CONSERVED_ALPHA}, shrinkage={SHRINKAGE} (slot {SLOT}), cons_def={CONS_DEF}, "
          f"no z-branch, no whitening, no |r| tiering -- ONLY shrinkage differs from v9")

    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print("\ncomputing self_log2fc (orion-pooled, unchanged from v9)...")
    self_log2fc, _old_delta, _old_z = v4.compute_signals(genes, perts)

    print("\nbuilding 3-source deltas (HCT116, HEK293T, K562-GWPS-bulk)...")
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos)
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} targets covered")

    print("\ncombining + decomposing...")
    D, covered = combine_and_decompose(perts, sources, len(genes), n_sources=3,
                                        template_weight=TEMPLATE_WEIGHT,
                                        conserved_alpha=CONSERVED_ALPHA,
                                        shrinkage=SHRINKAGE, cons_def=CONS_DEF)
    n_fallback = int((~covered).sum())
    print(f"  {n_fallback}/{len(perts)} targets fell back to panel-mean (no source speaks)")

    print("\nchecking delta-matrix degeneracy...")
    variance_checks = check_delta_matrix_variance(D, perts)
    for p in variance_checks:
        print(" -", p)

    print("\nloading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    print(f"\n=== building prediction (v10 slot {SLOT}: bare backbone, 3-source, shrink={SHRINKAGE}) ===")
    pred, reuse_stats = build_prediction(genes, perts, contexts_data, self_log2fc, D, seed=SEED)
    print(pred)

    print("\n=== validating ===")
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for p in problems:
        print(" -", p)
    problems = problems + variance_checks

    out_path = OUT_ROOT / f"prediction_v10_slot{SLOT}_shrink{SHRINKAGE}.h5ad"
    pred.write_h5ad(out_path)
    print(f"\nwritten {out_path}")

    hard_problems = [p for p in problems if not p.startswith("[EXPECTED") and not p.startswith("[CHECK")]
    report_lines = [
        f"# VCC2026 submission v10 slot {SLOT}: bare backbone, 3-source, shrinkage={SHRINKAGE}\n",
        f"File: `{out_path}`\n",
        f"Config: identical to v9 except shrinkage={SHRINKAGE} (v9 was 1.0). "
        f"template_weight={TEMPLATE_WEIGHT}, conserved_alpha={CONSERVED_ALPHA} (cons_def={CONS_DEF}, "
        f"n_sources=3), no z-branch, no Gram whitening, no |r| tiering, K562=GWPS-bulk.\n",
        f"Shape: {pred.shape}\n",
        f"{n_fallback}/{len(perts)} targets fell back to panel-mean\n",
        "**NOT YET SUBMITTED** -- built and validated only, per user's own timing (\"明日の2枠\").\n",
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
    report_path = REPO_ROOT / "reports" / f"vcc_submission_v10_slot{SLOT}_shrink{SHRINKAGE}_validation.md"
    report_path.write_text(report_text)
    print(f"\nwritten {report_path}")
    print(report_text)


if __name__ == "__main__":
    main()
