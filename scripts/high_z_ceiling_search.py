"""80%-ceiling search (2026-08-28), per explicit user instruction, run in
parallel with the harness isolation experiments (pseudobulk-only, fast):
does ANY measurable slice of the transfer signal reach 80% sign accuracy?
Measurement 2 already showed orion HCT116<->HEK293T cross-line agreement
plateaus at ~0.66 and DECLINES past |z|>7 (reports/hct116_hek293t_crossline_zband.md,
reused here as "(2)", not rerun). This adds:

  (1) orion POOLED delta vs REAL Jurkat/RPE-1 ground truth, at cumulative
      |z| thresholds >3/5/7/10 (extends sign_multisource_agreement.md's
      binned breakdown with the exact same cumulative thresholds used in
      measurement 2, for direct comparability).
  (3) multi-source consensus accuracy (all 9 sources, majority vote, from
      scripts/sign_multisource_agreement.py) broken down by orion's OWN
      |z| band -- does corroborating orion's high-z calls with other
      sources push accuracy past where orion alone plateaus?

If nothing reaches 80%, tiered kappa is abandoned per user's own stated
decision rule.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from sign_multisource_agreement import CONSENSUS_SOURCES, annotate_signs, build_pairs  # noqa: E402
from source_delta import build_all_sources  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "high_z_ceiling_search.md"
CUM_THRESHOLDS = [3, 5, 7, 10]


def orion_pooled_vs_real(de_path: Path, axis, gene_pos) -> pd.DataFrame:
    de = pd.read_parquet(de_path)
    sig = de[de["p_adj"] < 0.05][["target", "feature", "log2_fold_change"]]
    sig = sig[sig["target"] != sig["feature"]]
    targets = sig["target"].unique().tolist()
    delta, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)
    rows = []
    for t, g, lfc in sig.itertuples(index=False):
        arr, zarr = delta.get(t), z.get(t)
        if arr is None:
            continue
        gi = gene_pos.get(g)
        if gi is None:
            continue
        v = arr[gi]
        if v == 0.0:
            continue
        rows.append((abs(zarr[gi]), np.sign(v) == np.sign(lfc)))
    return pd.DataFrame(rows, columns=["abs_z", "correct"])


def cum_table(df: pd.DataFrame, col="correct") -> list[dict]:
    out = []
    for thr in CUM_THRESHOLDS:
        sel = df[df["abs_z"] >= thr]
        out.append({"threshold": f">{thr}", "n": len(sel),
                     "accuracy": float(sel[col].mean()) if len(sel) else float("nan")})
    return out


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    lines = ["# 80%-ceiling search: orion pooled vs real, and multi-source consensus, by |z| band\n"]

    print("=== (1) orion pooled vs real Jurkat/RPE-1 ===")
    all_dfs = []
    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        df = orion_pooled_vs_real(de_path, axis, gene_pos)
        all_dfs.append(df)
        table = cum_table(df)
        print(f"  {label}:")
        for row in table:
            print(f"    {row['threshold']}: n={row['n']}, acc={row['accuracy']}")
        lines.append(f"## (1) Orion pooled vs real {label}\n")
        lines.append("| |z| threshold | n_pairs | accuracy |")
        lines.append("|---|---|---|")
        for row in table:
            lines.append(f"| {row['threshold']} | {row['n']} | {row['accuracy']:.4f} |")
        lines.append("")

    combined = pd.concat(all_dfs, ignore_index=True)
    table = cum_table(combined)
    lines.append("## (1) Orion pooled vs real, COMBINED Jurkat+RPE1\n")
    lines.append("| |z| threshold | n_pairs | accuracy |")
    lines.append("|---|---|---|")
    for row in table:
        lines.append(f"| {row['threshold']} | {row['n']} | {row['accuracy']:.4f} |")
    lines.append("")

    lines.append("## (2) Orion HCT116<->HEK293T cross-line (reused, not rerun)\n")
    lines.append("See reports/hct116_hek293t_crossline_zband.md -- plateaus ~0.658-0.660 at "
                 ">3/>5, DECLINES to 0.638/0.617 at >7/>10 (both official-300-panel and "
                 "nadig-essential-panel).\n")

    print("=== (3) multi-source consensus, by orion |z| band ===")
    sources = build_all_sources()
    axis_pos = gene_pos
    ms_dfs = []
    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        pairs = build_pairs(de_path)
        df = annotate_signs(pairs, sources, axis_pos)
        # attach orion's own z for stratification
        targets = pairs["target"].unique().tolist()
        _, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)
        abs_z_col = np.full(len(df), np.nan)
        for i, (t, g) in enumerate(zip(df["target"].to_numpy(), df["feature"].to_numpy())):
            zarr = z.get(t)
            if zarr is None:
                continue
            gi = axis_pos.get(g)
            if gi is None:
                continue
            abs_z_col[i] = abs(zarr[gi])
        df["abs_z"] = abs_z_col
        ms_dfs.append(df)

    ms_combined = pd.concat(ms_dfs, ignore_index=True)
    sign_cols = [f"sign_{s}" for s in CONSENSUS_SOURCES]
    vals = ms_combined[sign_cols].to_numpy()
    n_pos = np.nansum(vals == 1.0, axis=1)
    n_neg = np.nansum(vals == -1.0, axis=1)
    vote = n_pos - n_neg
    pred = np.sign(vote)
    real_sign = ms_combined["real_sign"].to_numpy()
    correct = (pred == real_sign)
    ms_combined["ms_correct"] = correct
    ms_combined["ms_has_pred"] = pred != 0

    valid = ms_combined[ms_combined["ms_has_pred"] & ms_combined["abs_z"].notna()]
    table = cum_table(valid, col="ms_correct")
    print("  multi-source consensus by orion |z| (combined Jurkat+RPE1):")
    for row in table:
        print(f"    {row['threshold']}: n={row['n']}, acc={row['accuracy']}")
    lines.append("## (3) Multi-source consensus accuracy, by orion's own |z| band (combined)\n")
    lines.append("| |z| threshold | n_pairs | accuracy |")
    lines.append("|---|---|---|")
    for row in table:
        lines.append(f"| {row['threshold']} | {row['n']} | {row['accuracy']:.4f} |")
    lines.append("")

    max_acc = max([r["accuracy"] for r in cum_table(combined)] +
                  [r["accuracy"] for r in table] + [0.658, 0.660])
    lines.append(f"**Best accuracy found across all three measurements: {max_acc:.4f}** "
                 f"({'REACHES' if max_acc >= 0.80 else 'does NOT reach'} the 80% ceiling.)\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
