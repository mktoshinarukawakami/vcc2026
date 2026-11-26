"""TF regulon sign-match (2026-08-27): does DoRothEA's curated TF->target
regulon predict direction better than orion's transferred delta (33-57%,
see reports/transfer_hit_rate.md)? Real DoRothEA data via OmniPath REST API
(saezlab/dorothea, 643 TFs, confidence levels A-D; A-C used here, D excluded
as the least reliable tier).

For each real Jurkat/RPE-1 perturbation whose target IS a DoRothEA TF:
predicted sign = -1 if the TF activates the gene (knockdown should lower it),
+1 if the TF represses it (knockdown should raise it). Restricted to genes
that are ALSO real-significant in that perturbation's own measured DE
(apples-to-apples with transfer_hit_rate.py's direction_match@k).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "tf_regulon_signmatch.md"
DOROTHEA_PATH = REPO_ROOT / "data" / "external" / "dorothea" / "dorothea_omnipath.tsv"
CONFIDENCE_KEEP = {"A", "B", "C"}


def load_regulons(sym2ens: dict) -> dict[str, dict[str, int]]:
    df = pd.read_csv(DOROTHEA_PATH, sep="\t")
    df = df[df["dorothea_level"].isin(CONFIDENCE_KEEP)]
    regulons: dict[str, dict[str, int]] = {}
    for r in df.itertuples(index=False):
        tf = r.source_genesymbol
        tgt_ens = sym2ens.get(r.target_genesymbol)
        if tgt_ens is None:
            continue
        if r.consensus_stimulation and not r.consensus_inhibition:
            sign = -1  # KD of an activating TF -> target goes DOWN
        elif r.consensus_inhibition and not r.consensus_stimulation:
            sign = 1  # KD of a repressing TF -> target goes UP
        else:
            continue  # ambiguous/both -- skip rather than guess
        regulons.setdefault(tf, {})[tgt_ens] = sign
    return regulons


def main() -> None:
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}
    print("loading DoRothEA regulons (confidence A-C)...")
    regulons = load_regulons(sym2ens)
    print(f"{len(regulons)} TFs with a usable (confidence A-C, unambiguous-sign) regulon")

    lines = ["# TF regulon (DoRothEA) sign-match vs orion transfer\n"]
    lines.append(f"{len(regulons)} TFs, confidence levels A-C (D excluded as least reliable). "
                 "Restricted to real-significant genes (apples-to-apples with transfer_hit_rate.py).\n")

    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        print(f"=== {label} ===")
        de = pd.read_parquet(de_path)
        targets = de["target"].unique().tolist()
        n_tf_targets = 0
        n_regulon_genes_tested = 0
        n_correct = 0
        n_covered_targets = 0
        per_target_rows = []
        for t in targets:
            sym = ens2sym.get(t, t)
            regulon = regulons.get(sym)
            if not regulon:
                continue
            n_tf_targets += 1
            sub = de[de["target"] == t]
            sig = sub[sub["p_adj"] < 0.05]
            if sig.empty:
                continue
            matched = 0
            correct = 0
            for r in sig.itertuples(index=False):
                pred_sign = regulon.get(r.feature)
                if pred_sign is None:
                    continue
                matched += 1
                real_sign = 1 if r.log2_fold_change > 0 else -1
                if pred_sign == real_sign:
                    correct += 1
            if matched > 0:
                n_covered_targets += 1
                n_regulon_genes_tested += matched
                n_correct += correct
                per_target_rows.append({"target": sym, "n_matched": matched, "n_correct": correct,
                                        "fraction_correct": correct / matched})
        overall = n_correct / n_regulon_genes_tested if n_regulon_genes_tested else float("nan")
        lines.append(f"## {label}\n")
        lines.append(f"- {n_tf_targets}/{len(targets)} targets are DoRothEA TFs")
        lines.append(f"- {n_covered_targets}/{n_tf_targets} of those had >=1 regulon gene among their "
                     "real-significant hits")
        lines.append(f"- **overall sign-match: {n_correct}/{n_regulon_genes_tested} = {overall:.4f}** "
                     f"(compare to orion transfer's 0.33-0.57)\n")
        if per_target_rows:
            pt = pd.DataFrame(per_target_rows).sort_values("n_matched", ascending=False)
            lines.append(pt.to_string(index=False))
            lines.append("")
            pt.to_csv(REPO_ROOT / "reports" / f"tf_regulon_signmatch_{label}.csv", index=False)
        print(f"{label}: overall sign-match = {overall:.4f} ({n_correct}/{n_regulon_genes_tested})")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
