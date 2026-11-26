"""R3 sanity checks. An adapter is not "done" until these pass (CLAUDE.md)."""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd

from vcc2026.de.recompute import compute_de_vcc2026


@dataclass
class KDCheckResult:
    n_targets_checked: int
    median_self_log2fc: float
    frac_significant_and_negative: float
    n_targets_skipped_too_few_cells: int
    per_target: pd.DataFrame  # target_gene, log2fc, padj

    @property
    def passed(self) -> bool:
        return self.median_self_log2fc < -0.5


def kd_check(adata: ad.AnnData, *, groupby: str, control: str, min_cells_per_target: int = 2) -> KDCheckResult:
    """CRISPRi target genes must show a strongly negative self log2FC (CLAUDE.md R3).

    Wilcoxon needs >=2 cells per group; a target with fewer is dropped before
    the DE call (reported, not silently ignored — R2) rather than crashing
    the whole check. A dataset with MANY such targets should be investigated
    (thin per-target coverage, e.g. orion's genome-wide screen — see
    `pooled_kd_check` for that case) rather than just filtered through.
    """
    counts = adata.obs[groupby].value_counts()
    thin_targets = set(counts[counts < min_cells_per_target].index) - {control}
    if thin_targets:
        adata = adata[~adata.obs[groupby].isin(thin_targets)].copy()

    de = compute_de_vcc2026(adata, groupby=groupby, control=control).to_pandas()
    self_rows = de[de["target"] == de["feature"]].copy()
    self_rows = self_rows.rename(columns={"target": "target_gene", "feature": "gene", "log2_fold_change": "log2fc", "p_adj": "padj"})
    frac_sig_neg = float(((self_rows["log2fc"] < 0) & (self_rows["padj"] < 0.05)).mean())
    return KDCheckResult(
        n_targets_checked=len(self_rows),
        median_self_log2fc=float(self_rows["log2fc"].median()),
        frac_significant_and_negative=frac_sig_neg,
        n_targets_skipped_too_few_cells=len(thin_targets),
        per_target=self_rows[["target_gene", "gene", "log2fc", "padj"]],
    )


@dataclass
class PseudobulkKDResult:
    n_targets_total: int
    n_pass: int
    n_fail: int
    n_gene_not_on_axis: int
    n_ntc_unavailable: int
    table: pd.DataFrame  # dataset_id, cell_line, context, target_gene, self_log2fc, kd_quality


def pseudobulk_kd_quality(
    pseudobulk: pd.DataFrame,
    axis_ensembl_ids: list[str],
    *,
    control: str = "non-targeting",
    log2fc_threshold: float = -0.5,
) -> PseudobulkKDResult:
    """Per-target KD quality label computed directly from already-reduced
    pseudobulk rows — no re-streaming of per-cell data (CLAUDE.md R5).

    Coarser than `kd_check`: one point estimate per target (pseudobulk group
    mean CPM vs the matching NTC group mean CPM), no significance test.
    Needed for datasets where per-cell data is already discarded post-
    ingestion (orion, after `scripts/orion_full_ingest.py`) and the standard
    per-target `kd_check` is no longer runnable without a full re-download.

    `kd_quality` labels (R2: never silently drop a row):
    - "control": the NTC row itself (no self-target to check)
    - "gene_not_on_axis": target_gene isn't in the canonical gene axis, so
      its own expression can't be read back out of `counts`
    - "ntc_unavailable": no matching (dataset_id, cell_line, context) NTC row
    - "pass" / "fail": self_log2fc below/above `log2fc_threshold`
    """
    axis_pos = {g: i for i, g in enumerate(axis_ensembl_ids)}
    ntc_lookup = {
        (r.dataset_id, r.cell_line, r.context): r
        for r in pseudobulk[pseudobulk["target_gene"] == control].itertuples(index=False)
    }

    rows = []
    n_gene_not_on_axis = 0
    n_ntc_unavailable = 0
    n_pass = 0
    n_fail = 0
    for r in pseudobulk.itertuples(index=False):
        base = dict(dataset_id=r.dataset_id, cell_line=r.cell_line, context=r.context, target_gene=r.target_gene)
        if r.target_gene == control:
            rows.append({**base, "self_log2fc": None, "kd_quality": "control"})
            continue
        gi = axis_pos.get(r.target_gene)
        if gi is None:
            n_gene_not_on_axis += 1
            rows.append({**base, "self_log2fc": None, "kd_quality": "gene_not_on_axis"})
            continue
        ntc_row = ntc_lookup.get((r.dataset_id, r.cell_line, r.context))
        if ntc_row is None:
            n_ntc_unavailable += 1
            rows.append({**base, "self_log2fc": None, "kd_quality": "ntc_unavailable"})
            continue
        cpm_target = r.counts[gi] / max(r.total_umi, 1) * 1e6
        cpm_ntc = ntc_row.counts[gi] / max(ntc_row.total_umi, 1) * 1e6
        log2fc = float(np.log2((cpm_target + 1e-9) / (cpm_ntc + 1e-9)))
        quality = "pass" if log2fc < log2fc_threshold else "fail"
        n_pass += quality == "pass"
        n_fail += quality == "fail"
        rows.append({**base, "self_log2fc": log2fc, "kd_quality": quality})

    return PseudobulkKDResult(
        n_targets_total=len(rows),
        n_pass=n_pass,
        n_fail=n_fail,
        n_gene_not_on_axis=n_gene_not_on_axis,
        n_ntc_unavailable=n_ntc_unavailable,
        table=pd.DataFrame(rows),
    )


@dataclass
class PooledKDCheckResult:
    n_perturbed_cells: int
    n_distinct_targets: int
    median_log2fc: float
    wilcoxon_pvalue: float  # one-sided: is the log2fc distribution < 0?
    per_cell_log2fc: np.ndarray

    @property
    def passed(self) -> bool:
        return self.median_log2fc < -0.5 and self.wilcoxon_pvalue < 0.05


def pooled_kd_check(adata: ad.AnnData, *, groupby: str, control: str) -> PooledKDCheckResult:
    """KD check variant for genome-wide screens with ~1 cell/target/batch (orion).

    A standard per-target Wilcoxon (`kd_check`) needs multiple cells per
    target and fails outright (scanpy raises) when most targets have n=1 in
    a single batch — expected once a target's cells are pooled across many
    batches, but not achievable from a couple of minimal-subset batches.

    Instead this pools ONE (cell, own-target-gene CPM) observation per
    perturbed cell across every target, and compares that pooled
    distribution against each gene's own NTC mean CPM — same "self
    knockdown must be strongly negative" claim as R3, just aggregated across
    targets instead of tested one target at a time.
    """
    from scipy import stats

    target_col = adata.obs[groupby].to_numpy()
    ntc_mask = target_col == control
    ntc_mean_cpm = _cpm(adata.X[ntc_mask]).mean(axis=0)
    gene_pos = {g: i for i, g in enumerate(adata.var_names)}

    pert_mask = ~ntc_mask
    pert_cpm = _cpm(adata.X[pert_mask])
    pert_targets = target_col[pert_mask]

    log2fc = []
    for i, target in enumerate(pert_targets):
        gi = gene_pos.get(target)
        if gi is None or ntc_mean_cpm[gi] <= 0:
            continue
        log2fc.append(np.log2((pert_cpm[i, gi] + 1e-9) / (ntc_mean_cpm[gi] + 1e-9)))
    log2fc = np.asarray(log2fc)

    stat_result = stats.wilcoxon(log2fc, alternative="less") if len(log2fc) else None
    return PooledKDCheckResult(
        n_perturbed_cells=len(log2fc),
        n_distinct_targets=len(set(pert_targets)),
        median_log2fc=float(np.median(log2fc)) if len(log2fc) else float("nan"),
        wilcoxon_pvalue=float(stat_result.pvalue) if stat_result is not None else float("nan"),
        per_cell_log2fc=log2fc,
    )


def _cpm(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    lib = x.sum(axis=1, keepdims=True)
    return np.divide(x, lib, out=np.zeros_like(x), where=lib > 0) * 1e6


@dataclass
class NTCSplitCheckResult:
    n_genes_tested: int
    n_significant: int
    frac_significant: float

    @property
    def passed(self) -> bool:
        return self.frac_significant < 0.01


def ntc_split_check(
    adata: ad.AnnData,
    *,
    groupby: str,
    control: str,
    seed: int,
) -> NTCSplitCheckResult:
    """Randomly split NTC cells in two; DE between the halves should find ~nothing.

    A high hit rate here means normalization or batch handling is broken
    (CLAUDE.md R3), independent of any real biology.
    """
    ntc_mask = (adata.obs[groupby] == control).to_numpy()
    ntc_idx = np.flatnonzero(ntc_mask)
    rng = np.random.default_rng(seed)
    shuffled = rng.permutation(ntc_idx)
    half = len(shuffled) // 2
    split_a, split_b = shuffled[:half], shuffled[half:]

    sub = adata[np.concatenate([split_a, split_b])].copy()
    split_label = np.array(["split_A"] * len(split_a) + ["split_B"] * len(split_b))
    sub.obs["_ntc_split"] = split_label

    de = compute_de_vcc2026(sub, groupby="_ntc_split", control="split_A").to_pandas()
    n_sig = int((de["p_adj"] < 0.05).sum())
    return NTCSplitCheckResult(
        n_genes_tested=len(de),
        n_significant=n_sig,
        frac_significant=n_sig / len(de) if len(de) else 0.0,
    )
