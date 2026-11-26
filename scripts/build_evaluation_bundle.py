"""Task 3 (2026-08-27): direct real-bundle evaluation on Jurkat (=Context A)
and RPE-1 (=Context B) -- replaces the paused H1 calibration now that A/B's
cell lines are identified (reports/context_identification.md).

Uses cell_eval2's ACTUAL competition scoring machinery (`baseline` for the
b-anchor, `prep-real-bundle` for the b+r anchor bundle, `score --real-bundle`
for the real from_baseline/from_replicate avg_score) instead of the
`--scale low-random_high-1_v10` local proxy previously flagged as NOT
matching the real leaderboard's arithmetic (see
reports/nmae_diagnosis.md-adjacent memory notes).

Sample: 300 perturbations per cell line (matches the official VCC2026 panel
size), stratified into 5 quintiles by pseudobulk-ratio ||delta|| (60/quintile
target), NOT simple random -- per user instruction, since expr_mse is
dominated by large-effect perturbations while sig_jaccard averages per-
perturbation (so weak-responder representation matters too). Every RPL*/RPS*
perturbation in each quintile is force-included before random fill, to
guarantee p53-module coverage survives stratification.

Transcription source for both evaluations is orion ONLY (self_log2fc/delta
via build_vcc_submission_v4.compute_signals) -- replogle RPE-1 and nadig
Jurkat are never used as a delta source when evaluating on that same line,
per explicit instruction (excludes the evaluated line from its own
transcription source; orion never touches Jurkat/RPE-1 data by construction
anyway, see compute_signals).
"""

from __future__ import annotations

import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402
from vcc2026.harmonize.genes import CanonicalAxis, build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
from vcc2026.io.h5ad_utils import resolve_column  # noqa: E402
from vcc2026.io.adapters import replogle  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle"
REPORT_PATH = REPO_ROOT / "reports" / "jurkat_rpe1_evaluation.md"
RESPONSE_REPORT_PATH = REPO_ROOT / "reports" / "context_response_profiles.md"

P53_TARGETS = ["CDKN1A", "MDM2", "GADD45A", "SESN1", "SESN2", "ZMAT3", "BTG2",
               "PHLDA3", "TP53I3", "RRM2B", "AEN", "TNFRSF10B"]
MIN_CELLS_PER_TARGET = 3  # scanpy wilcoxon hard-crashes on a 1-cell group
N_TOTAL = 300
N_QUINTILES = 5
N_PER_QUINTILE = N_TOTAL // N_QUINTILES
MAX_CELLS_PER_TARGET = 400
MAX_NTC_CELLS = 3000
SEED = 42
KAPPA_GRID = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0]

# Given by the user as the expected range when the reference is scored against
# itself through a correctly-built real bundle -- if our self-check lands far
# outside these, the bundle construction is wrong and nothing downstream is
# trustworthy.
SPEC_SELF_CHECK_RANGES = {
    "de_wilcoxon_sig_jaccard": (2.48, 2.85),
    "de_wilcoxon_lfc_nmae": (1.58, 1.75),
    "de_wilcoxon_direction_fidelity_yield_raw": (1.51, 1.72),
    "pds_cosine": (1.03, 1.17),
    "expr_mse_unbiased_capped_norm": (1.000, 1.000),
}


def pseudobulk_delta_norms(dataset: str, cell_line: str) -> pd.Series:
    """||delta|| per target from the pseudobulk-ratio proxy (fast, no real DE
    needed) -- used ONLY to rank/stratify which 300 perturbations to pull for
    the expensive real-DE evaluation bundle, not as the evaluation itself."""
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / dataset / "pseudobulk.parquet")
    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    perts = sub[sub["target_gene"] != "non-targeting"]
    out = {}
    for r in perts.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        gate = mask & (ntc_cpm >= 5.0)
        if gate.sum() < 10:
            continue
        lfc = np.log2((cpm[gate] + 1e-9) / (ntc_cpm[gate] + 1e-9))
        out[r.target_gene] = float(np.sqrt((lfc**2).sum()))
    return pd.Series(out)


def stratified_sample(delta_norms: pd.Series, ribo_targets: set[str], seed: int) -> list[str]:
    rng = np.random.default_rng(seed)
    quantile_edges = delta_norms.quantile(np.linspace(0, 1, N_QUINTILES + 1)).to_numpy()
    quantile_edges[0] -= 1e-9
    quantile_idx = pd.cut(delta_norms, bins=quantile_edges, labels=False, include_lowest=True)

    chosen: list[str] = []
    for q in range(N_QUINTILES):
        pool = delta_norms.index[quantile_idx == q].tolist()
        forced = [t for t in pool if t in ribo_targets]
        remaining_pool = [t for t in pool if t not in ribo_targets]
        n_fill = max(N_PER_QUINTILE - len(forced), 0)
        n_fill = min(n_fill, len(remaining_pool))
        filled = rng.choice(remaining_pool, size=n_fill, replace=False).tolist() if n_fill else []
        picked = forced + filled
        print(f"  quintile {q}: pool={len(pool)}, forced_ribo={len(forced)}, filled={len(filled)}, total={len(picked)}")
        chosen.extend(picked)
    return chosen


def load_real_subset_nadig(cell_line: str, targets: list[str], seed: int) -> ad.AnnData:
    """Targeted version of nadig.build_cell_level_adata_subsample restricted to
    `targets` (Ensembl IDs) + control -- avoids paying for all 2393 targets'
    worth of h5py fancy-indexed reads when only 300 are needed."""
    from vcc2026.io.adapters.nadig import DEFAULT_H5AD_PATHS, CONTROL_LABEL
    axis = resolve_active_axis()
    symbol_ref = load_symbol_to_ensembl_reference()
    path = DEFAULT_H5AD_PATHS[cell_line]
    target_set = set(targets)

    with h5py.File(path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        var_symbol = resolve_column(h5["var"], "gene_name").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        cmap = build_column_map(axis, var_gene_id)
        obs_target_symbol = resolve_column(h5["obs"], "gene").tolist()

        obs_target = []
        for sym in obs_target_symbol:
            if sym == CONTROL_LABEL:
                obs_target.append(sym)
            else:
                obs_target.append(var_symbol_to_ensembl.get(sym) or symbol_ref.get(sym) or sym)

        rng = np.random.default_rng(seed)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            if t == CONTROL_LABEL or t in target_set:
                by_target[t].append(i)

        selected: list[np.ndarray] = []
        for target, idx_list in by_target.items():
            cap = MAX_NTC_CELLS if target == CONTROL_LABEL else MAX_CELLS_PER_TARGET
            idx_arr = np.asarray(idx_list)
            if len(idx_arr) > cap:
                idx_arr = rng.choice(idx_arr, size=cap, replace=False)
            selected.append(idx_arr)
        selected_idx = np.sort(np.concatenate(selected))
        print(f"  selected {len(selected_idx)} cells for {len(target_set)} targets + control")

        detected_idx = np.flatnonzero(cmap.detected_mask)
        x = h5["X"]
        dense = np.asarray(x[selected_idx, :], dtype=np.float64)

    mapped = np.zeros((len(selected_idx), len(axis.ensembl_ids)), dtype=np.float64)
    valid_src = cmap.col_to_axis >= 0
    mapped[:, cmap.col_to_axis[valid_src]] = dense[:, valid_src]

    obs = pd.DataFrame({"target_gene": [obs_target[i] for i in selected_idx]})
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    return ad.AnnData(X=mapped[:, detected_idx].astype(np.int64), obs=obs, var=pd.DataFrame(index=genes_detected))


def load_real_subset_replogle(h5ad_path: Path, target_col: str, targets: list[str], seed: int) -> ad.AnnData:
    from vcc2026.io.adapters.replogle import CONTROL_LABEL
    axis = resolve_active_axis()
    target_set = set(targets)

    with h5py.File(h5ad_path, "r") as h5:
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        cmap = build_column_map(axis, var_gene_id)
        obs_target = resolve_column(h5["obs"], target_col).tolist()

        rng = np.random.default_rng(seed)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            if t == CONTROL_LABEL or t in target_set:
                by_target[t].append(i)

        selected: list[np.ndarray] = []
        for target, idx_list in by_target.items():
            cap = MAX_NTC_CELLS if target == CONTROL_LABEL else MAX_CELLS_PER_TARGET
            idx_arr = np.asarray(idx_list)
            if len(idx_arr) > cap:
                idx_arr = rng.choice(idx_arr, size=cap, replace=False)
            selected.append(idx_arr)
        selected_idx = np.sort(np.concatenate(selected))
        print(f"  selected {len(selected_idx)} cells for {len(target_set)} targets + control")

        detected_idx = np.flatnonzero(cmap.detected_mask)
        x = h5["X"]
        dense = np.asarray(x[selected_idx, :], dtype=np.float64)

    mapped = np.zeros((len(selected_idx), len(axis.ensembl_ids)), dtype=np.float64)
    valid_src = cmap.col_to_axis >= 0
    mapped[:, cmap.col_to_axis[valid_src]] = dense[:, valid_src]

    obs = pd.DataFrame({"target_gene": [obs_target[i] for i in selected_idx]})
    genes_detected = [axis.ensembl_ids[i] for i in detected_idx]
    return ad.AnnData(X=mapped[:, detected_idx].astype(np.int64), obs=obs, var=pd.DataFrame(index=genes_detected))


def drop_too_few_cells(adata: ad.AnnData, label: str) -> ad.AnnData:
    obs = adata.obs["target_gene"]
    counts = obs[obs != "non-targeting"].value_counts()
    too_few = counts[counts < MIN_CELLS_PER_TARGET]
    if len(too_few):
        print(f"[{label}] dropping {len(too_few)} target(s) with <{MIN_CELLS_PER_TARGET} cells: "
              f"{too_few.index.tolist()}")
        keep = set(counts[counts >= MIN_CELLS_PER_TARGET].index) | {"non-targeting"}
        adata = adata[adata.obs["target_gene"].isin(keep)].copy()
    return adata


def response_stats_from_de(label: str, de_df: pd.DataFrame, real_adata: ad.AnnData) -> dict:
    n_real = de_df[de_df["p_adj"] < 0.05].groupby("target").size()
    all_targets = de_df["target"].unique()
    n_real = n_real.reindex(all_targets, fill_value=0)
    amplitude = de_df.groupby("target")["log2_fold_change"].apply(lambda v: float(np.sqrt((v.to_numpy() ** 2).sum())))
    gene_abs_lfc_median = de_df.groupby("feature")["abs_log2_fold_change"].median().sort_values(ascending=False)

    obs = real_adata.obs["target_gene"]
    n_cells_per_target = obs[obs != "non-targeting"].value_counts()
    umi = np.asarray(real_adata.X.sum(axis=1)).ravel()

    return {
        "label": label,
        "n_targets": len(all_targets),
        "median_cells_per_target": float(n_cells_per_target.median()),
        "median_umi_per_cell": float(np.median(umi)),
        "n_real_quantiles": n_real.quantile([0, 0.25, 0.5, 0.75, 0.95, 1.0]).to_dict(),
        "amplitude_quantiles": amplitude.quantile([0, 0.25, 0.5, 0.75, 0.95, 1.0]).to_dict(),
        "top_responsive_genes": gene_abs_lfc_median.head(15),
    }


def p53_from_de(de_df: pd.DataFrame, sym2ens: dict, ens2sym: dict, ribo_targets_in_panel: set[str]) -> dict:
    p53_ens = {g: sym2ens[g] for g in P53_TARGETS if g in sym2ens}
    sub = de_df[(de_df["target"].isin(ribo_targets_in_panel)) & (de_df["feature"].isin(p53_ens.values()))]
    if sub.empty:
        return {}
    med = sub.groupby("feature")["log2_fold_change"].median()
    return {ens2sym.get(e, e): float(v) for e, v in med.items()}


def p53_from_pseudobulk_proxy(dataset: str, cell_line: str, sym2ens: dict, ens2sym: dict) -> tuple[dict, int]:
    """orion HEK293T fallback: no reusable single-cell subsample path, use the
    already-computed pseudobulk-ratio (no significance test, directional only)."""
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / dataset / "pseudobulk.parquet")
    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    p53_ens = {g: sym2ens[g] for g in P53_TARGETS if g in sym2ens}
    axis = resolve_active_axis()
    pos = {e: i for i, e in enumerate(axis.ensembl_ids)}

    ribo_rows = sub[sub["target_gene"] != "non-targeting"]
    ribo_rows = ribo_rows[ribo_rows["target_gene"].map(lambda t: ens2sym.get(t, "").startswith(("RPL", "RPS")))]
    vals = defaultdict(list)
    for r in ribo_rows.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        for g, ens in p53_ens.items():
            p = pos.get(ens)
            if p is not None and mask[p] and ntc_cpm[p] > 0 and cpm[p] > 0:
                vals[g].append(float(np.log2((cpm[p] + 1e-9) / (ntc_cpm[p] + 1e-9))))
    return {g: float(np.median(v)) for g, v in vals.items() if v}, len(ribo_rows)


def run_cli(args: list[str]) -> None:
    # CELLEVAL2_CMD overrides the scorer binary -- e.g. an isolated venv with
    # `pdex` (fast CPU DE backend, needs numpy>=2.4 so it can't live in the main
    # locked env). Scanpy vs pdex DE numbers differ, so a run must be internally
    # consistent (all configs scored with the same backend).
    cmd = os.environ.get("CELLEVAL2_CMD", "uv run cell-eval2").split()
    print("+ " + " ".join([*cmd, *(str(a) for a in args)]))
    subprocess.run([*cmd, *(str(a) for a in args)], check=True, cwd=REPO_ROOT)


def build_bundle_for_line(label: str, real_adata: ad.AnnData, work_dir: Path) -> Path:
    work_dir.mkdir(parents=True, exist_ok=True)
    real_path = work_dir / "real.h5ad"
    real_adata.write_h5ad(real_path)

    baseline_dir = work_dir / "baseline"
    baseline_pred_path = work_dir / "baseline_pred.h5ad"
    run_cli(["baseline", "-ar", str(real_path), "-o", str(baseline_dir),
             "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
             "--input-type", "counts", "--seed", "0", "--save-pred", str(baseline_pred_path)])

    # prep-real-bundle's --baseline wants the baseline PREDICTION h5ad (the "0 end"
    # scored as a prediction), not the `baseline` command's output directory.
    bundle_dir = work_dir / "bundle"
    run_cli(["prep-real-bundle", "--real", str(real_path), "--baseline", str(baseline_pred_path),
             "-o", str(bundle_dir), "--anchor-splits", "5", "--anchor-base-seed", "0",
             "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
             "--input-type", "counts", "--force"])
    return bundle_dir


def score_against_bundle(label: str, pred_path: Path, real_path: Path, bundle_dir: Path, work_dir: Path) -> pd.DataFrame:
    run_dir = work_dir / f"run_{label}"
    run_cli(["run", "-ap", str(pred_path), "-ar", str(real_path), "-o", str(run_dir),
             "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
             "--input-type", "counts"])
    scored_path = work_dir / f"scored_{label}.csv"
    run_cli(["score", "--user-agg", str(run_dir / "agg_results.csv"),
              "--real-bundle", str(bundle_dir), "-o", str(scored_path)])
    return pd.read_csv(scored_path)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}

    lines = ["# Jurkat (Context A) / RPE-1 (Context B) direct evaluation via real cell-eval2 bundles\n"]
    lines.append(f"300-perturbation stratified sample (5 quintiles x {N_PER_QUINTILE} by pseudobulk-ratio ||delta||, "
                 "RPL*/RPS* force-included within their natural quintile), matching the official 300-target panel size. "
                 "The DE table computed here is reused directly for reports/context_response_profiles.md's "
                 "responsiveness/amplitude/n_real stats -- one DE pass per line, not two.\n")

    response_stats = {}
    p53_by_line: dict[str, dict] = {}
    ribo_coverage: dict[str, int] = {}

    for label, dataset, cell_line, is_nadig, h5ad_path, target_col in [
        ("Jurkat", "nadig", "Jurkat", True, None, None),
        ("RPE1", "replogle", "RPE1", False,
         REPO_ROOT / "data" / "raw" / "replogle" / "rpe1_essential_raw_singlecell_01.h5ad", "gene_id"),
    ]:
        print(f"\n=== {label} ===")
        print("computing pseudobulk-ratio ||delta|| for stratification...")
        norms = pseudobulk_delta_norms(dataset, cell_line)
        ribo = {t for t in norms.index if ens2sym.get(t, "").startswith("RPL") or ens2sym.get(t, "").startswith("RPS")}
        print(f"{len(norms)} candidate targets, {len(ribo)} RPL/RPS")
        chosen = stratified_sample(norms, ribo, seed=SEED)
        print(f"chosen {len(chosen)} targets total")

        print("loading real single-cell subset for chosen targets...")
        if is_nadig:
            real_adata = load_real_subset_nadig(cell_line, chosen, seed=SEED)
        else:
            real_adata = load_real_subset_replogle(h5ad_path, target_col, chosen, seed=SEED)
        real_adata = drop_too_few_cells(real_adata, label)
        print(f"real_adata: {real_adata.shape}")

        work_dir = OUT_DIR / label
        work_dir.mkdir(parents=True, exist_ok=True)
        real_path = work_dir / "real.h5ad"
        real_adata.write_h5ad(real_path)

        print(f"[{label}] computing real Wilcoxon DE (single pass, reused for both Task 1 and Task 3)...")
        de = compute_de_vcc2026(real_adata, groupby="target_gene")
        de_df = de.to_pandas()
        de_df.to_parquet(work_dir / "de_300.parquet")

        response_stats[label] = response_stats_from_de(label, de_df, real_adata)
        ribo_in_panel = ribo & set(de_df["target"].unique())
        ribo_coverage[label] = len(ribo_in_panel)
        p53_by_line[label] = p53_from_de(de_df, sym2ens, ens2sym, ribo_in_panel)

        bundle_dir = build_bundle_for_line(label, real_adata, work_dir)

        print(f"[{label}] SELF-CHECK: scoring the reference against its own bundle...")
        self_scored = score_against_bundle(f"{label}_selfcheck", real_path, real_path, bundle_dir, work_dir)
        lines.append(f"## {label}: self-check (reference scored against its own bundle)\n")
        lines.append(self_scored.to_csv(index=False))
        lines.append("")
        lines.append("Expected ranges (per user-supplied spec):\n")
        all_ok = True
        for metric, (lo, hi) in SPEC_SELF_CHECK_RANGES.items():
            row = self_scored[self_scored.get("metric", pd.Series(dtype=str)) == metric] if "metric" in self_scored.columns else pd.DataFrame()
            lines.append(f"- {metric}: expected [{lo}, {hi}]" + (f", got row: {row.to_dict('records')}" if len(row) else ", NOT FOUND in scored output"))
            if not len(row):
                all_ok = False
        if not all_ok:
            lines.append("\n⚠️ Some expected metrics were not found in the scored output under the assumed column "
                         "layout -- inspect the raw CSV above directly before trusting anything downstream.\n")

    print("\n=== K562 (replogle): RPL*/RPS*-only real DE for p53 module comparison ===")
    k562_norms_targets = pd.read_parquet(REPO_ROOT / "data" / "processed" / "replogle" / "pseudobulk.parquet",
                                          columns=["cell_line", "target_gene"])
    k562_all = set(k562_norms_targets[(k562_norms_targets["cell_line"] == "K562") &
                                       (k562_norms_targets["target_gene"] != "non-targeting")]["target_gene"])
    k562_ribo = {t for t in k562_all if ens2sym.get(t, "").startswith(("RPL", "RPS"))}
    print(f"K562 RPL/RPS targets: {len(k562_ribo)}")
    k562_adata = load_real_subset_replogle(replogle.DEFAULT_H5AD, "condition", list(k562_ribo), seed=SEED)
    k562_adata = drop_too_few_cells(k562_adata, "K562")
    k562_de = compute_de_vcc2026(k562_adata, groupby="target_gene").to_pandas()
    ribo_coverage["K562"] = len(k562_ribo & set(k562_de["target"].unique()))
    p53_by_line["K562"] = p53_from_de(k562_de, sym2ens, ens2sym, k562_ribo & set(k562_de["target"].unique()))

    print("\n=== HEK293T (orion): RPL*/RPS*-only pseudobulk-ratio proxy for p53 module comparison ===")
    p53_hek, n_ribo_hek = p53_from_pseudobulk_proxy("orion", "HEK293T", sym2ens, ens2sym)
    p53_by_line["HEK293T(orion, proxy)"] = p53_hek
    ribo_coverage["HEK293T(orion, proxy)"] = n_ribo_hek

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH} (self-check only so far -- inspect before proceeding to the kappa sweep)")

    # --- reports/context_response_profiles.md (Task 1, merged: reuses the 300-target DE above) ---
    resp_lines = ["# Context response profiles (merged into Task 3's 300-perturbation real DE)\n"]
    resp_lines.append("Per user instruction: reuses the SAME 300-perturbation stratified real Wilcoxon DE built for "
                       "the Jurkat/RPE-1 evaluation bundles (one DE pass, not two). 300 stratified perturbations "
                       "is treated as sufficient for the SHAPE of responsiveness/amplitude/n_real distributions, "
                       "not as exhaustive coverage of the full ~2,393-perturbation panels.\n")
    resp_lines.append("## Depth/cell-count reality check\n")
    resp_lines.append("| line | n_targets | median cells/target | median UMI/cell |")
    resp_lines.append("|---|---|---|---|")
    for k, s in response_stats.items():
        resp_lines.append(f"| {k} | {s['n_targets']} | {s['median_cells_per_target']:.0f} | {s['median_umi_per_cell']:.0f} |")
    resp_lines.append("")

    resp_lines.append("## 1. Gene-wise responsiveness (median |lfc|, top 15 most-responsive genes)\n")
    for k, s in response_stats.items():
        resp_lines.append(f"**{k}**:")
        resp_lines.append(s["top_responsive_genes"].to_string())
        resp_lines.append("")

    resp_lines.append("## 2. Response amplitude ||delta|| per perturbation\n")
    resp_lines.append("| line | p0 | p25 | median | p75 | p95 | p100 |")
    resp_lines.append("|---|---|---|---|---|---|---|")
    for k, s in response_stats.items():
        q = s["amplitude_quantiles"]
        resp_lines.append(f"| {k} | {q[0.0]:.2f} | {q[0.25]:.2f} | {q[0.5]:.2f} | {q[0.75]:.2f} | {q[0.95]:.2f} | {q[1.0]:.2f} |")
    resp_lines.append("")

    resp_lines.append("## 3. n_real distribution (p_adj<0.05 gene count per perturbation)\n")
    resp_lines.append("| line | p0 | p25 | median | p75 | p95 | p100 |")
    resp_lines.append("|---|---|---|---|---|---|---|")
    for k, s in response_stats.items():
        q = s["n_real_quantiles"]
        resp_lines.append(f"| {k} | {q[0.0]:.0f} | {q[0.25]:.0f} | {q[0.5]:.0f} | {q[0.75]:.0f} | {q[0.95]:.0f} | {q[1.0]:.0f} |")
    resp_lines.append("")

    resp_lines.append("## 4. p53 target module response upon RPL*/RPS* knockdown (median log2fc)\n")
    resp_lines.append("Expectation: strong positive induction in RPE-1 (p53 WT) only; flat/absent in Jurkat, K562, HEK293T "
                       "(all p53-non-functional/mutant). HEK293T uses a pseudobulk-ratio proxy (no significance test, "
                       "directional only) since orion has no reusable single-cell subsample path.\n")
    resp_lines.append("| line | RPL/RPS perturbations used |")
    resp_lines.append("|---|---|")
    for k, n in ribo_coverage.items():
        resp_lines.append(f"| {k} | {n} |")
    resp_lines.append("")
    resp_lines.append("| gene | " + " | ".join(p53_by_line.keys()) + " |")
    resp_lines.append("|---|" + "---|" * len(p53_by_line))
    for g in P53_TARGETS:
        row = [f"{p53_by_line[k].get(g, float('nan')):.3f}" if g in p53_by_line[k] else "n/a" for k in p53_by_line]
        resp_lines.append(f"| {g} | " + " | ".join(row) + " |")
    resp_lines.append("")

    RESPONSE_REPORT_PATH.write_text("\n".join(resp_lines))
    print(f"written {RESPONSE_REPORT_PATH}")


if __name__ == "__main__":
    main()
