"""R3 sanity checks (CLAUDE.md) — an adapter isn't done until these pass.

Parametrized per dataset as adapters are added: vcc2025, orion, replogle, nadig.
jiang is deferred (docs/dataset_notes/jiang.md).
"""

from __future__ import annotations

from pathlib import Path

import pytest

import vcc2026.io.adapters.jiang as jiang_adapter
import vcc2026.io.adapters.nadig as nadig_adapter
import vcc2026.io.adapters.orion as orion_adapter
import vcc2026.io.adapters.replogle as replogle_adapter
import vcc2026.io.adapters.vcc2025 as vcc2025_adapter
from vcc2026.harmonize.genes import resolve_active_axis
from vcc2026.io.adapters.vcc2025 import CONTROL_LABEL, DEFAULT_H5AD, REAL_H5AD, build_cell_level_adata
from vcc2026.qc.checks import kd_check, ntc_split_check, pooled_kd_check, pseudobulk_kd_quality

REPO_ROOT = Path(__file__).resolve().parents[1]
GENE_NAMES_CSV = REPO_ROOT / "data" / "external" / "gene_names.csv"
ORION_GENE_METADATA = REPO_ROOT / "data" / "raw" / "orion" / "metadata" / "gene_metadata.parquet"

requires_vcc2025_data = pytest.mark.skipif(
    not (DEFAULT_H5AD.exists() and GENE_NAMES_CSV.exists() and ORION_GENE_METADATA.exists()),
    reason="Phase 1/2 minimal-subset files not present (data/ is gitignored per R5)",
)

requires_orion_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and all(p.exists() for p in orion_adapter.DEFAULT_BATCH_FILES)),
    reason="orion minimal-subset batch files not present (data/ is gitignored per R5)",
)

requires_replogle_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and replogle_adapter.DEFAULT_H5AD.exists()),
    reason="replogle minimal-subset file not present (data/ is gitignored per R5)",
)

requires_nadig_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and all(p.exists() for p in nadig_adapter.DEFAULT_H5AD_PATHS.values())),
    reason="nadig files not present (data/ is gitignored per R5)",
)

requires_jiang_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and (jiang_adapter.DEFAULT_MTX_DIR / "matrix.mtx").exists()),
    reason="jiang mtx conversion output not present (data/ is gitignored per R5)",
)

requires_vcc2025_real_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and REAL_H5AD.exists()),
    reason="real VCC2025 training h5ad not present (data/ is gitignored per R5)",
)


@requires_vcc2025_data
def test_vcc2025_kd_check():
    axis = resolve_active_axis()
    adata = build_cell_level_adata(DEFAULT_H5AD, axis)
    result = kd_check(adata, groupby="target_gene", control=CONTROL_LABEL)
    # Only TMSB4X's own gene is in this toy sample's 1000-gene var panel (the
    # other 5 targets' genes aren't measured at all — docs/dataset_notes/vcc2025.md).
    assert result.n_targets_checked >= 1
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_vcc2025_data
def test_vcc2025_ntc_split_check():
    axis = resolve_active_axis()
    adata = build_cell_level_adata(DEFAULT_H5AD, axis)
    result = ntc_split_check(adata, groupby="target_gene", control=CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


@requires_orion_data
@pytest.mark.parametrize("cell_line", ["HCT116", "HEK293T"])
def test_orion_pooled_kd_check(cell_line):
    # Standard per-target kd_check needs multiple cells/target; a single batch
    # gives ~1 cell/target for this genome-wide screen (reports/adapter_orion.md)
    # — pooled_kd_check is the appropriate R3 stand-in at this validation scope.
    axis = resolve_active_axis()
    adata = orion_adapter.build_cell_level_adata(axis=axis, cell_line=cell_line)
    result = pooled_kd_check(adata, groupby="target_gene", control=orion_adapter.CONTROL_LABEL)
    assert result.passed, f"median log2fc {result.median_log2fc}, p={result.wilcoxon_pvalue}"


@requires_orion_data
@pytest.mark.parametrize("cell_line", ["HCT116", "HEK293T"])
def test_orion_ntc_split_check(cell_line):
    axis = resolve_active_axis()
    adata = orion_adapter.build_cell_level_adata(axis=axis, cell_line=cell_line)
    result = ntc_split_check(adata, groupby="target_gene", control=orion_adapter.CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


@requires_replogle_data
def test_replogle_kd_check():
    # Small caps to keep this test's Wilcoxon-over-2058-groups call fast;
    # the fuller validation run (30/target, 2000 NTC) is in reports/adapter_replogle.md.
    axis = resolve_active_axis()
    adata = replogle_adapter.build_cell_level_adata_subsample(
        axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = kd_check(adata, groupby="target_gene", control=replogle_adapter.CONTROL_LABEL)
    assert result.n_targets_checked > 1000
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_replogle_data
def test_replogle_ntc_split_check():
    axis = resolve_active_axis()
    adata = replogle_adapter.build_cell_level_adata_subsample(
        axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = ntc_split_check(adata, groupby="target_gene", control=replogle_adapter.CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


requires_rpe1_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and replogle_adapter.RPE1_H5AD.exists()),
    reason="replogle rpe1_essential file not present (data/ is gitignored per R5)",
)


@requires_rpe1_data
def test_replogle_rpe1_kd_check():
    axis = resolve_active_axis()
    adata = replogle_adapter.build_cell_level_adata_subsample(
        replogle_adapter.RPE1_H5AD, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0, target_col="gene_id"
    )
    result = kd_check(adata, groupby="target_gene", control=replogle_adapter.CONTROL_LABEL)
    assert result.n_targets_checked > 1000
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_rpe1_data
def test_replogle_rpe1_ntc_split_check():
    axis = resolve_active_axis()
    adata = replogle_adapter.build_cell_level_adata_subsample(
        replogle_adapter.RPE1_H5AD, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0, target_col="gene_id"
    )
    result = ntc_split_check(adata, groupby="target_gene", control=replogle_adapter.CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


@requires_nadig_data
@pytest.mark.parametrize("cell_line", ["Jurkat", "HepG2"])
def test_nadig_kd_check(cell_line):
    axis = resolve_active_axis()
    adata = nadig_adapter.build_cell_level_adata_subsample(
        cell_line, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = kd_check(adata, groupby="target_gene", control=nadig_adapter.CONTROL_LABEL)
    assert result.n_targets_checked > 1000
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_nadig_data
@pytest.mark.parametrize("cell_line", ["Jurkat", "HepG2"])
def test_nadig_ntc_split_check(cell_line):
    axis = resolve_active_axis()
    adata = nadig_adapter.build_cell_level_adata_subsample(
        cell_line, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = ntc_split_check(adata, groupby="target_gene", control=nadig_adapter.CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


@requires_jiang_data
@pytest.mark.parametrize("cell_line", ["A549", "K562"])
def test_jiang_kd_check(cell_line):
    axis = resolve_active_axis()
    adata = jiang_adapter.build_cell_level_adata_subsample(
        cell_line, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = kd_check(adata, groupby="target_gene", control=jiang_adapter.CONTROL_LABEL)
    assert result.n_targets_checked > 30
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_jiang_data
@pytest.mark.parametrize("cell_line", ["A549", "K562"])
def test_jiang_ntc_split_check(cell_line):
    axis = resolve_active_axis()
    adata = jiang_adapter.build_cell_level_adata_subsample(
        cell_line, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = ntc_split_check(adata, groupby="target_gene", control=jiang_adapter.CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


@requires_vcc2025_real_data
def test_vcc2025_real_kd_check():
    axis = resolve_active_axis()
    adata = vcc2025_adapter.build_cell_level_adata_subsample(
        REAL_H5AD, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = kd_check(adata, groupby="target_gene", control=CONTROL_LABEL)
    assert result.n_targets_checked > 100
    assert result.passed, f"median self log2fc {result.median_self_log2fc} is not < -0.5"


@requires_vcc2025_real_data
def test_vcc2025_real_ntc_split_check():
    axis = resolve_active_axis()
    adata = vcc2025_adapter.build_cell_level_adata_subsample(
        REAL_H5AD, axis=axis, max_cells_per_target=15, max_ntc_cells=500, seed=0
    )
    result = ntc_split_check(adata, groupby="target_gene", control=CONTROL_LABEL, seed=0)
    assert result.passed, f"{result.frac_significant:.1%} of genes falsely significant on a random NTC split"


def test_pseudobulk_kd_quality_labels_synthetic_targets():
    """No real data needed: synthetic pseudobulk rows built directly from
    known counts vectors, covering all 5 kd_quality outcomes (2026-08-24,
    Phase 3.5/4 parallel item (a): orion per-target KD check from
    pseudobulk, without re-streaming per-cell data)."""
    import pandas as pd

    axis = ["ENSG_A", "ENSG_B", "ENSG_C"]  # ENSG_C deliberately absent from any row's own axis coverage

    def row(cell_line, context, target, counts, total_umi):
        return dict(
            dataset_id="orion",
            cell_line=cell_line,
            context=context,
            target_gene=target,
            n_cells=10,
            total_umi=total_umi,
            median_umi_per_cell=float(total_umi) / 10,
            counts=counts,
            detected_mask=[True, True, True],
        )

    pb = pd.DataFrame(
        [
            row("K562", "none", "non-targeting", [1000, 1000, 1000], 3000),
            row("K562", "none", "ENSG_A", [10, 1000, 1000], 2010),  # strong KD of its own gene -> pass
            row("K562", "none", "ENSG_B", [1000, 990, 1000], 2990),  # no real KD -> fail
            row("K562", "none", "NOT_ON_AXIS", [1000, 1000, 1000], 3000),  # -> gene_not_on_axis
            row("HCT116", "none", "ENSG_A", [10, 1000, 1000], 2010),  # no matching NTC row -> ntc_unavailable
        ]
    )

    result = pseudobulk_kd_quality(pb, axis)
    control_row = result.table[result.table["target_gene"] == "non-targeting"].iloc[0]
    assert control_row["kd_quality"] == "control"

    def label(target, cell_line):
        return result.table.loc[
            (result.table["target_gene"] == target) & (result.table["cell_line"] == cell_line), "kd_quality"
        ].iloc[0]

    assert label("ENSG_A", "K562") == "pass"
    assert label("ENSG_B", "K562") == "fail"
    assert label("NOT_ON_AXIS", "K562") == "gene_not_on_axis"
    assert label("ENSG_A", "HCT116") == "ntc_unavailable"
    assert result.n_pass == 1
    assert result.n_fail == 1
    assert result.n_gene_not_on_axis == 1
    assert result.n_ntc_unavailable == 1
