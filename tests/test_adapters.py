"""Adapter output schema tests (Phase 3 acceptance: "スキーマ検証を通過")."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pandera.errors
import pytest

import vcc2026.io.adapters.jiang as jiang_adapter
import vcc2026.io.adapters.nadig as nadig_adapter
import vcc2026.io.adapters.orion as orion_adapter
import vcc2026.io.adapters.replogle as replogle_adapter
import vcc2026.io.adapters.vcc2025 as vcc2025_adapter
from vcc2026.harmonize.genes import resolve_active_axis
from vcc2026.io.adapters.vcc2025 import DEFAULT_H5AD, REAL_H5AD, run_adapter
from vcc2026.qc.checks import pseudobulk_kd_quality
from vcc2026.schema import SCHEMAS

REPO_ROOT = Path(__file__).resolve().parents[1]


def _validate_tables(pseudobulk: pd.DataFrame, guide_level: pd.DataFrame, noise_model: pd.DataFrame) -> None:
    """Validates a raw AdapterOutput's three tables against SCHEMAS.

    `pseudobulk` gets `self_log2fc`/`kd_quality` merged in first — these are
    a post-hoc step over the reduced table (qc.checks.pseudobulk_kd_quality,
    2026-08-24), not something `run_adapter()` itself computes, so a bare
    AdapterOutput.pseudobulk needs this before it can pass the strict schema.
    """
    axis = resolve_active_axis()
    kd_result = pseudobulk_kd_quality(pseudobulk, axis.ensembl_ids)
    pseudobulk_with_kd = pseudobulk.merge(
        kd_result.table, on=["dataset_id", "cell_line", "context", "target_gene"], how="left", validate="one_to_one"
    )
    for name, df in [("pseudobulk", pseudobulk_with_kd), ("guide_level", guide_level), ("noise_model", noise_model)]:
        try:
            SCHEMAS[name].validate(df, lazy=True)
        except pandera.errors.SchemaErrors as exc:  # pragma: no cover - diagnostic path
            raise AssertionError(f"{name} failed schema validation:\n{exc.failure_cases}") from exc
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
    not (
        ORION_GENE_METADATA.exists()
        and (jiang_adapter.DEFAULT_MTX_DIR / "matrix.mtx").exists()
    ),
    reason="jiang mtx conversion output not present — run scripts/jiang_rds_to_mtx.R first (data/ is gitignored per R5)",
)

requires_vcc2025_real_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and REAL_H5AD.exists()),
    reason="real VCC2025 training h5ad not present (data/ is gitignored per R5)",
)


@requires_vcc2025_data
def test_vcc2025_adapter_output_passes_schema():
    out = run_adapter()
    assert out.n_cells_dropped_construct_shape == 0
    assert out.target_symbols_unresolved == []

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    # target_gene must be Ensembl (or the literal NTC label), never a raw symbol
    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    assert non_ntc_targets.str.startswith("ENSG").all()


@requires_orion_data
def test_orion_adapter_output_passes_schema():
    out = orion_adapter.run_adapter()
    assert out.n_cells_dropped_construct_shape == 0
    assert out.n_target_mismatch == 0
    assert out.cell_lines_unrecognized == []
    # Two known ambiguous-symbol paralogs (ELFN2, MKKS) are expected to stay
    # unresolved (see reports/adapter_orion.md) — anything beyond that is new.
    assert set(out.target_symbols_unresolved) <= {"ELFN2", "MKKS"}

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    # All but the two known-ambiguous symbols (ELFN2, MKKS) must resolve to Ensembl.
    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    non_ensembl = non_ntc_targets[~non_ntc_targets.str.startswith("ENSG")]
    assert set(non_ensembl) <= {"ELFN2", "MKKS"}


@requires_replogle_data
def test_replogle_adapter_output_passes_schema():
    out = replogle_adapter.run_adapter()
    assert out.n_cells_dropped_construct_shape == 0
    # ~1,395 mismatches are guide names using pre-renaming HGNC symbols
    # (e.g. KIAA0947 -> ICE1) vs condition_name's current symbol — see
    # reports/adapter_replogle.md. A regression here would be a much bigger jump.
    assert out.n_target_mismatch < 2000

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    assert non_ntc_targets.str.startswith("ENSG").all()


requires_rpe1_data = pytest.mark.skipif(
    not (ORION_GENE_METADATA.exists() and replogle_adapter.RPE1_H5AD.exists()),
    reason="replogle rpe1_essential file not present (data/ is gitignored per R5)",
)


@requires_rpe1_data
def test_replogle_rpe1_adapter_output_passes_schema():
    """Phase 3.5 B: rpe1_essential, from the raw figshare source (not the CZI
    mirror) — obs columns are gene_id/gene, not condition/condition_name
    (docs/dataset_notes/replogle.md)."""
    out = replogle_adapter.run_adapter(
        h5ad_path=replogle_adapter.RPE1_H5AD,
        cell_line="RPE1",
        target_col="gene_id",
        target_symbol_col="gene",
    )
    assert out.n_cells_dropped_construct_shape == 0
    # 458 cells have target_col literally "nan" in the raw source — 3 readthrough
    # symbols (RBM14-RBM4, PRSS50, NEDD8-MDP1) the authors' own pipeline
    # couldn't resolve to a single gene_id. Explicitly dropped, not silently
    # kept as a bogus "nan" pseudobulk row (R2) — see docs/dataset_notes/replogle.md.
    assert out.n_cells_dropped_missing_target == 458
    assert out.n_target_mismatch < 6000  # same HGNC-rename phenomenon as k562/nadig

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    assert non_ntc_targets.str.startswith("ENSG").all()
    assert set(out.pseudobulk["cell_line"]) == {"RPE1"}


@requires_nadig_data
def test_nadig_adapter_output_passes_schema():
    out = nadig_adapter.run_adapter()
    assert out.n_cells_dropped_construct_shape == 0
    # Same HGNC-rename phenomenon as replogle (shared library design) —
    # see reports/adapter_nadig.md. A regression would be a much bigger jump.
    assert out.n_target_mismatch < 10000
    # Histone-cluster and other renamed symbols not in orion's reference table.
    assert len(out.target_symbols_unresolved) < 50

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    non_ensembl = non_ntc_targets[~non_ntc_targets.str.startswith("ENSG")]
    assert set(non_ensembl) <= set(out.target_symbols_unresolved)
    assert set(out.pseudobulk["cell_line"]) == {"Jurkat", "HepG2"}


@requires_jiang_data
def test_jiang_adapter_output_passes_schema():
    out = jiang_adapter.run_adapter()
    assert out.n_cells_dropped_construct_shape == 0
    assert out.n_target_mismatch == 0
    assert out.target_symbols_unresolved == []
    assert out.cell_lines_unrecognized == []
    assert out.contexts_seen == ["TGFB1"]

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    assert non_ntc_targets.str.startswith("ENSG").all()
    assert set(out.pseudobulk["cell_line"]) == {"A549", "BxPC3", "HAP1", "HT29", "K562", "MCF7"}


@requires_nadig_data
def test_nadig_guide_symbol_mismatch_is_not_confounded_with_kd_efficiency():
    """Phase 3.5 #5 (2026-08-23): the 7,132 cell-level guide-name/target-symbol
    mismatches (HGNC renames, e.g. ATP5I -> ATP5ME — reports/adapter_nadig.md)
    collapse to only ~77 distinct guide_ids, and those guides' kd_efficiency
    is NOT worse than non-mismatched guides — confirming the mismatch is
    cosmetic, not a real mapping problem. Guards against that flipping."""
    import h5py

    from vcc2026.harmonize.guides import split_guide_pair

    out = nadig_adapter.run_adapter()

    def is_mismatch(guide_id: str, target_symbol: str) -> bool:
        if target_symbol == "non-targeting":
            return False
        parts = split_guide_pair(guide_id)
        t = target_symbol.strip().lower()
        return not all(p.lower().startswith(t) for p in parts)

    frames = []
    for cell_line, path in nadig_adapter.DEFAULT_H5AD_PATHS.items():
        with h5py.File(path, "r") as h5:
            from vcc2026.io.h5ad_utils import resolve_column

            obs_gene = resolve_column(h5["obs"], "gene").tolist()
            obs_guide = resolve_column(h5["obs"], "sgID_AB").tolist()
        frames.append(
            pd.DataFrame({"cell_line": cell_line, "guide_id": obs_guide, "gene_symbol": obs_gene}).drop_duplicates(
                subset=["cell_line", "guide_id"]
            )
        )
    guide_symbol_map = pd.concat(frames, ignore_index=True)
    guide_symbol_map["mismatch"] = guide_symbol_map.apply(
        lambda r: is_mismatch(r["guide_id"], r["gene_symbol"]), axis=1
    )

    merged = out.guide_level.merge(guide_symbol_map, on=["cell_line", "guide_id"], how="left")
    merged = merged.dropna(subset=["kd_efficiency"])
    mismatched = merged[merged["mismatch"]]
    matched = merged[~merged["mismatch"]]

    assert len(mismatched) > 20  # sanity: the phenomenon is still present to test against
    assert mismatched["kd_efficiency"].median() >= matched["kd_efficiency"].median() * 0.8
    assert (mismatched["kd_efficiency"] < 0).mean() <= 0.10


@requires_vcc2025_real_data
def test_vcc2025_real_adapter_output_passes_schema():
    """Phase 3.5 A: the real (registered) VCC2025 training set — 221,273 cells,
    150 targets — publicly readable from GCS with no auth, contrary to the
    earlier assumption in configs/datasets.yaml (docs/dataset_notes/vcc2025.md)."""
    out = vcc2025_adapter.run_adapter(h5ad_path=REAL_H5AD)
    assert out.n_cells_total == 221_273
    assert out.n_cells_dropped_construct_shape == 0
    assert out.target_symbols_unresolved == []

    _validate_tables(out.pseudobulk, out.guide_level, out.noise_model)

    non_ntc_targets = out.pseudobulk.loc[out.pseudobulk["target_gene"] != "non-targeting", "target_gene"]
    assert non_ntc_targets.str.startswith("ENSG").all()
