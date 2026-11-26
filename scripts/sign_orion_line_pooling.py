"""Verification 2 (2026-08-28): does averaging orion's HCT116 and HEK293T
delta (current production behavior in transfer_hit_rate.compute_signals_ensembl
/ build_vcc_submission_v5's compute_signals -- both pool over ALL matching
target_gene rows regardless of cell_line) cancel out genes where the two
lines respond in opposite directions, randomizing sign for exactly those
genes? Compared against Jurkat/RPE-1 real-significant ground truth, same
methodology as verification 1 (raw delta sign, pre shrink/kappa/render).

Conditions:
  pooled       current production behavior: mean(HCT116, HEK293T) per gene
  concordant   restricted to genes where sign(HCT116)==sign(HEK293T); this is
               a strict SUBSET check (not a different combiner) -- shows
               whether the genes pooling keeps are the reliable ones
  HCT116_only  single line
  HEK293T_only single line

p53 status differs between the two orion lines (HCT116 p53 WT, HEK293T p53
attenuated, per CLAUDE.md's cell_lines registry) and between the two
recipients (RPE-1 p53 WT, Jurkat p53-non-functional) -- also broken out by
recipient in case single-line transfer tracks p53 status rather than being
uniformly better/worse.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from source_delta import load_source_delta, pooled_delta  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "sign_orion_line_pooling.md"


def build_pairs(de_path: Path) -> pd.DataFrame:
    de = pd.read_parquet(de_path)
    sig = de[de["p_adj"] < 0.05][["target", "feature", "log2_fold_change"]].copy()
    sig = sig[sig["target"] != sig["feature"]]
    sig["real_sign"] = np.sign(sig["log2_fold_change"])
    return sig[sig["real_sign"] != 0].reset_index(drop=True)


def score(pairs: pd.DataFrame, delta: dict[str, np.ndarray], gene_pos: dict[str, int],
          restrict_concordant_with: dict[str, np.ndarray] | None = None) -> tuple[float, int, int]:
    """Returns (accuracy, n_scored, n_dropped_by_concordance_filter)."""
    real_sign = pairs["real_sign"].to_numpy()
    targets = pairs["target"].to_numpy()
    genes = pairs["feature"].to_numpy()
    correct, n, n_dropped = 0, 0, 0
    for t, g, rs in zip(targets, genes, real_sign):
        arr = delta.get(t)
        if arr is None:
            continue
        gi = gene_pos.get(g)
        if gi is None:
            continue
        v = arr[gi]
        if v == 0.0:
            continue
        if restrict_concordant_with is not None:
            arr2 = restrict_concordant_with.get(t)
            if arr2 is None:
                continue
            v2 = arr2[gi]
            if v2 == 0.0 or np.sign(v2) != np.sign(v):
                n_dropped += 1
                continue
        n += 1
        if np.sign(v) == rs:
            correct += 1
    return (correct / n if n else float("nan")), n, n_dropped


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    hct116 = load_source_delta("orion", "HCT116", "none")
    hek293t = load_source_delta("orion", "HEK293T", "none")
    pooled = pooled_delta([hct116, hek293t])

    lines = ["# Orion HCT116/HEK293T pooling: does averaging cancel opposite-direction genes?\n"]
    lines.append("Confirmed by code inspection: current production "
                  "(`transfer_hit_rate.compute_signals_ensembl`, reused by "
                  "`build_vcc_submission_v4/v5`) filters orion pseudobulk only on "
                  "`target_gene` + `kd_quality in {pass,fail}` -- NOT on `cell_line` -- so every "
                  "target's delta is the mean of whichever of HCT116/HEK293T rows exist. This IS "
                  "averaged today.\n")
    lines.append(f"HCT116 target coverage: {len(hct116)}. HEK293T target coverage: {len(hek293t)}. "
                 f"Pooled (either/both): {len(pooled)}.\n")

    de_paths = {
        "Jurkat": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
        "RPE1": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
    }
    all_pairs = {}
    for label, path in de_paths.items():
        all_pairs[label] = build_pairs(path)

    combined_pairs = pd.concat(all_pairs.values(), ignore_index=True)

    for label, pairs in list(all_pairs.items()) + [("Combined", combined_pairs)]:
        lines.append(f"## {label} (n_sig_pairs={len(pairs)})\n")
        lines.append("| condition | n_pairs scored | n_pairs dropped (discordant) | sign accuracy |")
        lines.append("|---|---|---|---|")

        acc_p, n_p, _ = score(pairs, pooled, gene_pos)
        lines.append(f"| pooled (current production) | {n_p} | - | {acc_p:.4f} |")

        acc_c, n_c, n_drop = score(pairs, hct116, gene_pos, restrict_concordant_with=hek293t)
        lines.append(f"| concordant only (HCT116==HEK293T sign, pred=shared sign) | {n_c} | {n_drop} | {acc_c:.4f} |")

        acc_h, n_h, _ = score(pairs, hct116, gene_pos)
        lines.append(f"| HCT116 alone | {n_h} | - | {acc_h:.4f} |")

        acc_e, n_e, _ = score(pairs, hek293t, gene_pos)
        lines.append(f"| HEK293T alone | {n_e} | - | {acc_e:.4f} |")
        lines.append("")

        print(f"{label}: pooled={acc_p:.4f}(n={n_p})  concordant={acc_c:.4f}(n={n_c},dropped={n_drop})  "
              f"HCT116={acc_h:.4f}(n={n_h})  HEK293T={acc_e:.4f}(n={n_e})")

    lines.append("## Interpretation\n")
    lines.append("If `concordant only` accuracy is clearly above `pooled` and both single-line "
                 "accuracies, that confirms the discordant genes are being pooled into noise today "
                 "(a fixable renderer change: gate on HCT116/HEK293T agreement rather than always "
                 "averaging). If concordant ≈ pooled ≈ single-line, discordance is not the binding "
                 "issue and the `sign_multisource_agreement.md` z-confidence gate matters more.\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
