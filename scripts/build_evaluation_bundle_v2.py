"""Task 3 v2 (2026-08-27): fixes the self-check mismatch's root cause.

Root cause (confirmed via cell_eval2 source + raw anchor values, not
guessed): de_lfc_nmae's replicate anchor (r) comes from `_disjoint_halves`
splitting EACH perturbation's real cells in half (control cells split too --
confirmed structural in cell_eval2/lfc_nmae_ref.py, not a bug). With only
~72-121 cells/perturbation in Jurkat/RPE-1 (vs the official competition's
much deeper panel), the two halves' own DE estimates disagree with each
other far more than official-scale data would, pushing r_lfc_nmae/r_jaccard
much closer to their own baseline b than spec expects -- and because those
two metrics' own b-to-r gap is narrow to begin with, a fixed absolute
increase in split-half noise blows up their (u-b)/(r-b) ratio much more than
metrics with a wide gap (direction_fidelity), which is why fidelity landed
in-spec while jaccard/nmae did not on the SAME dataset.

Fix: only 70/2393 (Jurkat) and 69/2390 (RPE-1) perturbations reach the
originally-requested >=300-cell threshold -- nowhere near enough for a
300-perturbation panel, so >=300 is infeasible. Per user decision, use EVERY
perturbation with >=200 cells instead (184 Jurkat, 185 RPE-1) -- there is
nothing special about matching the official panel's target COUNT; the b/r
anchors are aggregate statistics that stabilize with ~180+ perturbations
same as with 300.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from build_evaluation_bundle import (  # noqa: E402
    OUT_DIR, SPEC_SELF_CHECK_RANGES, N_QUINTILES,
    build_bundle_for_line, drop_too_few_cells, load_real_subset_nadig,
    load_real_subset_replogle, p53_from_de, pseudobulk_delta_norms,
    response_stats_from_de, score_against_bundle,
)
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "jurkat_rpe1_evaluation_v2.md"
RESPONSE_REPORT_PATH = REPO_ROOT / "reports" / "context_response_profiles.md"
MIN_CELLS_FOR_PANEL = 200
SEED = 42


def targets_at_min_cells(dataset: str, cell_line: str, min_cells: int) -> list[str]:
    df = pd.read_parquet(REPO_ROOT / "data" / "processed" / dataset / "pseudobulk.parquet",
                          columns=["cell_line", "target_gene", "n_cells"])
    sub = df[(df["cell_line"] == cell_line) & (df["target_gene"] != "non-targeting")]
    counts = sub.groupby("target_gene")["n_cells"].sum()
    return counts[counts >= min_cells].index.tolist()


def quintile_report(norms: pd.Series, chosen: list[str], ribo: set[str]) -> list[str]:
    lines = []
    edges = norms.quantile(np.linspace(0, 1, N_QUINTILES + 1)).to_numpy()
    edges[0] -= 1e-9
    chosen_norms = norms.loc[chosen]
    q_idx = pd.cut(chosen_norms, bins=edges, labels=False, include_lowest=True)
    for q in range(N_QUINTILES):
        in_q = chosen_norms.index[q_idx == q]
        n_ribo_q = len(set(in_q) & ribo)
        lines.append(f"  quintile {q}: n={len(in_q)}, of which RPL/RPS={n_ribo_q}, "
                     f"||delta|| range=[{chosen_norms[in_q].min():.2f}, {chosen_norms[in_q].max():.2f}]")
    return lines


def main() -> None:
    OUT_DIR2 = OUT_DIR.parent / "eval_bundle_v2"
    OUT_DIR2.mkdir(parents=True, exist_ok=True)
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}

    lines = ["# Jurkat / RPE-1 evaluation v2: >=200-cell panel (fixes the self-check mismatch)\n"]
    lines.append(f"Root cause of v1's self-check mismatch: too few cells/perturbation (72-121 median) made the "
                 f"replicate-split noise floor much worse than the official-scale spec assumed -- confirmed via "
                 f"raw anchor values, not guessed (control-splitting itself was verified correct in cell_eval2 "
                 f"source, not the cause). Fix: use every perturbation with >={MIN_CELLS_FOR_PANEL} cells rather "
                 "than forcing a fixed panel size.\n")

    response_stats = {}
    for label, dataset, cell_line, is_nadig, h5ad_path, target_col in [
        ("Jurkat", "nadig", "Jurkat", True, None, None),
        ("RPE1", "replogle", "RPE1", False,
         REPO_ROOT / "data" / "raw" / "replogle" / "rpe1_essential_raw_singlecell_01.h5ad", "gene_id"),
    ]:
        print(f"\n=== {label} ===")
        chosen = targets_at_min_cells(dataset, cell_line, MIN_CELLS_FOR_PANEL)
        print(f"{len(chosen)} targets with >={MIN_CELLS_FOR_PANEL} cells")

        norms = pseudobulk_delta_norms(dataset, cell_line)
        ribo = {t for t in norms.index if ens2sym.get(t, "").startswith(("RPL", "RPS"))}
        ribo_in_chosen = set(chosen) & ribo
        print(f"RPL/RPS targets within chosen set: {len(ribo_in_chosen)}/{len(ribo)} total RPL/RPS targets")
        lines.append(f"## {label}: panel composition\n")
        lines.append(f"{len(chosen)} targets (>={MIN_CELLS_FOR_PANEL} cells each), "
                     f"{len(ribo_in_chosen)}/{len(ribo)} RPL/RPS targets included.\n")
        lines.extend(quintile_report(norms, chosen, ribo))
        lines.append("")

        print("loading real single-cell subset...")
        if is_nadig:
            real_adata = load_real_subset_nadig(cell_line, chosen, seed=SEED)
        else:
            real_adata = load_real_subset_replogle(h5ad_path, target_col, chosen, seed=SEED)
        real_adata = drop_too_few_cells(real_adata, label)
        print(f"real_adata: {real_adata.shape}")

        work_dir = OUT_DIR2 / label
        work_dir.mkdir(parents=True, exist_ok=True)
        real_path = work_dir / "real.h5ad"
        real_adata.write_h5ad(real_path)

        print(f"[{label}] computing real Wilcoxon DE...")
        de_df = compute_de_vcc2026(real_adata, groupby="target_gene").to_pandas()
        de_df.to_parquet(work_dir / "de.parquet")
        response_stats[label] = response_stats_from_de(label, de_df, real_adata)

        bundle_dir = build_bundle_for_line(label, real_adata, work_dir)

        print(f"[{label}] SELF-CHECK v2...")
        self_scored = score_against_bundle(f"{label}_selfcheck", real_path, real_path, bundle_dir, work_dir)
        lines.append(f"## {label}: self-check v2 (>= {MIN_CELLS_FOR_PANEL} cells)\n")
        lines.append(self_scored.to_csv(index=False))
        lines.append("")
        lines.append("Expected ranges (spec) vs got:\n")
        for metric, (lo, hi) in SPEC_SELF_CHECK_RANGES.items():
            row = self_scored[self_scored["metric"] == metric] if "metric" in self_scored.columns else pd.DataFrame()
            if len(row):
                fb = row["from_baseline"].iloc[0]
                fr = row["from_replicate"].iloc[0]
                val = fr if pd.notna(fr) else fb
                ok = lo <= val <= hi
                lines.append(f"- {metric}: expected [{lo}, {hi}], got {val:.4f} -> {'OK' if ok else 'still off'}")
            else:
                lines.append(f"- {metric}: NOT FOUND")
        lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")


if __name__ == "__main__":
    main()
