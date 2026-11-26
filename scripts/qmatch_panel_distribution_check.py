"""Pre-submission check (2026-09-03, user request): does the harness's real
|lfc| distribution (Jurkat/RPE1 essential-gene panels, from de.parquet) look
like the ACTUAL official 300-target panel (transcription factors / chromatin
factors)? quantile_match() currently maps predicted |D| onto the harness's
real distribution -- if the panels' |lfc| shapes differ substantially, that
mapping target is wrong for the real A/B/C submission.

Compares:
  1. harness real |lfc| (Jurkat + RPE1 de.parquet, pooled)
  2. Orion's OWN raw delta (HCT116 + HEK293T pooled) restricted to the
     official 300-target panel -- a real experimental proxy for "what does
     a real knockdown effect look like for these specific genes" (we have
     no real measurement for contexts A/B/C themselves).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from source_delta import load_source_delta  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"


def summarize(name: str, vals: np.ndarray) -> None:
    vals = vals[vals > 0]
    q = np.percentile(vals, [50, 90, 99])
    print(f"{name}: n={vals.size}  median={q[0]:.4f}  p90={q[1]:.4f}  p99={q[2]:.4f}  mean={vals.mean():.4f}")


def main() -> None:
    # 1. harness real |lfc|, pooled Jurkat+RPE1
    harness_vals = []
    for line in ["Jurkat", "RPE1"]:
        de_path = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet"
        de = pd.read_parquet(de_path)
        harness_vals.append(de["log2_fold_change"].abs().to_numpy())
    harness_pooled = np.concatenate(harness_vals)
    summarize("harness (Jurkat+RPE1 de.parquet, pooled)", harness_pooled)
    summarize("harness (Jurkat only)", harness_vals[0])
    summarize("harness (RPE1 only)", harness_vals[1])

    # 2. Orion HCT116+HEK293T delta, restricted to the official 300-target panel
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    genes = axis.ensembl_ids

    orion_vals = []
    for cell_line in ["HCT116", "HEK293T"]:
        delta = load_source_delta("orion", cell_line, "none")  # keyed by Ensembl ID, over the canonical axis
        covered = 0
        for t in perts:
            ens = sym2ens.get(t)
            if ens is None:
                continue
            arr = delta.get(ens)
            if arr is None:
                continue
            covered += 1
            orion_vals.append(np.abs(arr))
        print(f"orion {cell_line}: {covered}/{len(perts)} official targets covered")
    orion_pooled = np.concatenate(orion_vals) if orion_vals else np.array([])
    summarize("orion HCT116+HEK293T, official 300-panel targets' own delta rows (all genes)", orion_pooled)

    # also restrict orion's own comparison to just the gated/CPM>5-ish population
    # isn't available here without control cells; report the unrestricted version,
    # note the caveat.
    print("\nNOTE: orion_pooled includes ALL genes in each covered target's delta row "
          "(not gated to ctrl_cpm>5), so its tail may be inflated vs a gated comparison. "
          "Still a directionally useful real-vs-real panel comparison.")


if __name__ == "__main__":
    main()
