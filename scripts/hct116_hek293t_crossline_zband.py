"""Measurement A (2026-08-28), per explicit user instruction: does orion's
HCT116 delta predict HEK293T's delta SIGN, stratified by HCT116's own |z|
confidence, on the OFFICIAL 300-target panel (TF/chromatin factors) vs
nadig's essential-gene target list -- a ground-truth-free proxy (both orion
lines are real measurements, no DE/real-significance needed) for whether the
earlier |z|>3 -> 77% reliability finding (measured against real Jurkat/RPE-1
DE, itself built from nadig-Jurkat/replogle-RPE-1 ESSENTIAL-gene panels)
generalizes to the actual competition panel's different functional category.

For each target present in BOTH orion HCT116 and HEK293T (pass/fail
kd_quality), for every gene except the target itself: bin by |z_HCT116|,
compare sign(delta_HCT116) vs sign(delta_HEK293T). Pseudobulk only, no DE.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from source_delta import load_source_delta_z  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "hct116_hek293t_crossline_zband.md"
Z_BINS = [(0, 1), (1, 2), (2, 3), (3, np.inf)]
Z_LABELS = ["<1", "1-2", "2-3", ">3"]
CUM_THRESHOLDS = [3, 5, 7, 10]


def measure(targets: list[str], delta_h1: dict, z_h1: dict, delta_h2: dict,
            gene_pos: dict[str, int], n_genes: int) -> tuple[pd.DataFrame, int, int]:
    covered = [t for t in targets if t in delta_h1 and t in delta_h2]
    rows = []
    for t in covered:
        d1, zg = delta_h1[t], z_h1[t]
        d2 = delta_h2[t]
        gi = gene_pos.get(t)
        mask = np.ones(n_genes, dtype=bool)
        if gi is not None:
            mask[gi] = False
        for g_idx in np.flatnonzero(mask):
            v1, v2 = d1[g_idx], d2[g_idx]
            if v1 == 0.0 or v2 == 0.0:
                continue
            rows.append((abs(zg[g_idx]), np.sign(v1) == np.sign(v2)))
    df = pd.DataFrame(rows, columns=["abs_z", "agree"])
    return df, len(covered), len(targets) - len(covered)


def band_table(df: pd.DataFrame) -> list[dict]:
    out = []
    for (lo, hi), label in zip(Z_BINS, Z_LABELS):
        sel = df[(df["abs_z"] >= lo) & (df["abs_z"] < hi)]
        if len(sel) == 0:
            out.append({"band": label, "n_pairs": 0, "agreement": float("nan")})
            continue
        out.append({"band": label, "n_pairs": len(sel), "agreement": float(sel["agree"].mean())})
    return out


def cumulative_table(df: pd.DataFrame) -> list[dict]:
    out = []
    for thr in CUM_THRESHOLDS:
        sel = df[df["abs_z"] >= thr]
        if len(sel) == 0:
            out.append({"threshold": f">{thr}", "n_pairs": 0, "agreement": float("nan")})
            continue
        out.append({"threshold": f">{thr}", "n_pairs": len(sel), "agreement": float(sel["agree"].mean())})
    return out


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    n_genes = len(axis.ensembl_ids)
    sym2ens = load_symbol_to_ensembl_reference()

    print("loading orion HCT116/HEK293T delta+z...")
    delta_hct, z_hct = load_source_delta_z("orion", "HCT116", "none")
    delta_hek, z_hek = load_source_delta_z("orion", "HEK293T", "none")

    # panel 1: official 300 targets (symbols -> ensembl)
    perts_sym = pd.read_csv(REPO_ROOT / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    official_targets = [sym2ens[p] for p in perts_sym if p in sym2ens]
    print(f"official 300-panel: {len(official_targets)}/{len(perts_sym)} resolved to Ensembl")

    # panel 2: nadig's full target list (essential genes)
    nadig_pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "nadig" / "pseudobulk.parquet",
                                columns=["target_gene"])
    nadig_targets = sorted(set(nadig_pb["target_gene"]) - {"non-targeting"})
    print(f"nadig essential panel: {len(nadig_targets)} targets")

    lines = ["# Orion HCT116 -> HEK293T cross-line sign agreement, by |z_HCT116| band\n"]
    lines.append("Pseudobulk-only (no DE). Compares the official 300-target panel "
                 "(TF/chromatin factors) against nadig's essential-gene target list, "
                 "using the SAME cross-line-consistency proxy for both (no real ground "
                 "truth needed -- both orion cell lines are independent real measurements).\n")

    for panel_label, targets in [("Official 300-panel", official_targets),
                                  ("Nadig essential-gene panel", nadig_targets)]:
        print(f"=== {panel_label} ===")
        df, n_cov, n_missing = measure(targets, delta_hct, z_hct, delta_hek, gene_pos, n_genes)
        print(f"  {n_cov}/{len(targets)} targets covered in both HCT116 and HEK293T "
             f"({n_missing} missing from one or both)")
        table = band_table(df)
        for row in table:
            print(f"  {row['band']}: n={row['n_pairs']}, agreement={row['agreement']}")

        lines.append(f"## {panel_label} ({n_cov}/{len(targets)} targets covered, "
                     f"{n_missing} missing)\n")
        lines.append("| |z_HCT116| band | n_pairs | agreement |")
        lines.append("|---|---|---|")
        for row in table:
            agree = row["agreement"]
            agree_str = f"{agree:.4f}" if not np.isnan(agree) else "n/a"
            lines.append(f"| {row['band']} | {row['n_pairs']} | {agree_str} |")
        lines.append("")

        cum_table = cumulative_table(df)
        print("  cumulative high-z thresholds:")
        for row in cum_table:
            print(f"    {row['threshold']}: n={row['n_pairs']}, agreement={row['agreement']}")
        lines.append("### Cumulative high-|z| thresholds (>=threshold, not disjoint bins)\n")
        lines.append("| |z_HCT116| threshold | n_pairs | agreement |")
        lines.append("|---|---|---|")
        for row in cum_table:
            agree = row["agreement"]
            agree_str = f"{agree:.4f}" if not np.isnan(agree) else "n/a"
            lines.append(f"| {row['threshold']} | {row['n_pairs']} | {agree_str} |")
        lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
