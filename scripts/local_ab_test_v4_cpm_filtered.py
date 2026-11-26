"""v3's magnitude-only filter (|log2fc|>=1) made things WORSE, not better --
because on ungenotyped pseudobulk-ratio noise, the genes with the BIGGEST
spurious log2fc are exactly the lowest-count ones (Poisson noise on a small
denominator swings hardest), so a magnitude filter selects FOR artifacts.

This is CLAUDE.md's own DE recipe step 2 applied here: only trust a gene's
log2fc if the CONTROL side's mean CPM is > 5 -- a low-count gene's ratio is
noise no matter how large it reads. Cheap to compute (just the NTC
pseudobulk row, already on disk) -- no re-streaming needed.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
from local_ab_test_kd_strategies import OUT_DIR, SEED, build_prediction, run_and_score

REPO_ROOT = Path(__file__).resolve().parents[1]
MIN_CONTROL_CPM = 5.0


def main() -> None:
    real_test = ad.read_h5ad(OUT_DIR / "real_test_subsample.h5ad")
    genes = list(real_test.var_names)
    print(f"real_test: {real_test.shape}")

    sym2ens = load_symbol_to_ensembl_reference()
    test_targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    targets_ensembl = {t: sym2ens[t] for t in test_targets if t in sym2ens}

    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens_local = load_symbol_to_ensembl_reference()

    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens_local.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    resolved_mask = panel_to_orion >= 0

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}

    filtered_signal: dict[str, np.ndarray] = {}
    n_kept_total, n_genes_total = 0, 0
    for sym, ens in targets_ensembl.items():
        rows = pb[(pb["target_gene"] == ens) & (pb["kd_quality"].isin(["pass", "fail"]))]
        if rows.empty:
            continue
        per_cellline_log2fc, per_cellline_ntc_cpm = [], []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            cpm_t = np.asarray(r.counts, dtype=np.float64) / max(r.total_umi, 1) * 1e6
            cpm_c = np.asarray(ntc.counts, dtype=np.float64) / max(ntc.total_umi, 1) * 1e6
            per_cellline_log2fc.append(np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9)))
            per_cellline_ntc_cpm.append(cpm_c)
        if not per_cellline_log2fc:
            continue
        avg_log2fc = np.mean(per_cellline_log2fc, axis=0)
        avg_ntc_cpm = np.mean(per_cellline_ntc_cpm, axis=0)

        out_vec = np.zeros(len(genes), dtype=np.float64)
        gate = avg_ntc_cpm[panel_to_orion[resolved_mask]] > MIN_CONTROL_CPM
        vals = avg_log2fc[panel_to_orion[resolved_mask]]
        out_vec[resolved_mask] = np.where(gate, vals, 0.0)
        n_kept_total += gate.sum()
        n_genes_total += len(vals)
        filtered_signal[sym] = out_vec

    print(f"CPM>{MIN_CONTROL_CPM} gate kept {n_kept_total}/{n_genes_total} (target x gene) entries")

    pred = build_prediction(real_test, "full_profile", seed=SEED, extra=filtered_signal)
    pred_path = OUT_DIR / "pred_full_profile_cpm_gated.h5ad"
    pred.write_h5ad(pred_path)
    real_path = OUT_DIR / "real_test_subsample.h5ad"

    scored = run_and_score(pred_path, real_path, OUT_DIR / "out_full_profile_cpm_gated", "full_profile_cpm_gated")
    pred_path.unlink()

    summary_path = REPO_ROOT / "reports" / "local_ab_test_kd_strategies.csv"
    existing = pd.read_csv(summary_path, index_col=0)
    existing.loc["full_profile_cpm_gated"] = scored
    existing.to_csv(summary_path)
    print("\n=== UPDATED SUMMARY ===")
    print(existing.to_string())


if __name__ == "__main__":
    main()
