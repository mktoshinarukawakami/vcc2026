"""Re-learn the PDS-topline sign-vote transfer weights on the OFFICIAL 300-target
panel (2026-08-30). MANDATORY per user instruction: the harness weights
(reports/pds_topline_weights_{Jurkat,RPE1}.json) were learned on essential-gene
panels where nadig HepG2 / replogle RPE1 / nadig Jurkat all have coverage and the
optimiser zeroed orion. On the official panel those three essential sources supply
0/300 delta (reports/pds_topline_official_panel_coverage.md) -- only the three
delta-suppliers orion HCT116, orion HEK293T, replogle K562-GWPS-bulk speak.

LOO-CV over those three: hold one out, weighted-vote-delta from the other two,
PDS proxy vs the held-out source's own measured delta on the official targets it
covers. Same proxy + optimiser as pds_topline_weights.py.

Output: reports/pds_topline_weights_official.json
CLI: uv run --no-sync python scripts/pds_topline_weights_official.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from build_vcc_submission_v9_3src_gwps import build_3source_deltas  # noqa: E402
from pds_topline_weights import _pds_from_P, build_folds, cv_objective, optimise, vote_delta_fast  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print(f"official panel: {len(genes)} genes, {len(perts)} targets")
    print("building 3 delta-supplier sources on the official axis (HCT116, HEK293T, K562-GWPS)...")
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos)
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} official targets covered")

    src_names = list(sources.keys())  # ["HCT116", "HEK293T", "K562"]
    folds = build_folds("official", sources, gene_pos, len(genes))
    equal_w = np.ones(len(src_names))
    cv_equal = cv_objective(equal_w, src_names, folds)
    best_w, cv_best = optimise(src_names, folds)
    print(f"  cv_pds equal={cv_equal:.4f}  learned={cv_best:.4f}", flush=True)

    used_learned = cv_best >= cv_equal
    use_w = best_w if used_learned else equal_w / equal_w.sum()
    widx = {s: i for i, s in enumerate(src_names)}
    per_fold = {}
    for f in folds:
        w_eq = np.array([equal_w[widx[s]] for s in f["other_names"]])
        w_ln = np.array([best_w[widx[s]] for s in f["other_names"]])
        per_fold[f["held"]] = {
            "equal": _pds_from_P(vote_delta_fast(f, w_eq), f["An"], f["excl"]),
            "learned": _pds_from_P(vote_delta_fast(f, w_ln), f["An"], f["excl"]),
        }
    out = {
        "panel": "official_300",
        "sources": src_names,
        "weights": {s: float(v) for s, v in zip(src_names, use_w)},
        "learned_weights": {s: float(v) for s, v in zip(src_names, best_w)},
        "equal_weights": {s: 1.0 / len(src_names) for s in src_names},
        "cv_pds_learned": cv_best,
        "cv_pds_equal": cv_equal,
        "used_learned": bool(used_learned),
        "per_fold": per_fold,
        "note": "pseudobulk-log2FC-space PDS proxy over the 3 official-panel delta-suppliers; "
                "essential sources (RPE1/Jurkat/HepG2) excluded -- 0/300 coverage, structure-only.",
    }
    path = REPO_ROOT / "reports" / "pds_topline_weights_official.json"
    path.write_text(json.dumps(out, indent=2))
    print(f"\nwritten {path}")
    print(f"weights: { {s: round(float(v), 4) for s, v in zip(src_names, use_w)} }  used_learned={used_learned}")


if __name__ == "__main__":
    main()
