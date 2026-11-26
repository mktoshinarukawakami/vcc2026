"""Phase 2 tests for harmonize/{genes,cell_lines,guides}.py."""

from __future__ import annotations

from pathlib import Path

import pytest

from vcc2026.harmonize.cell_lines import load_registry, normalize_all
from vcc2026.harmonize.genes import map_to_canonical, resolve_active_axis
from vcc2026.harmonize.guides import check_construct_shape, split_guide_pair

REPO_ROOT = Path(__file__).resolve().parents[1]
GENE_NAMES_CSV = REPO_ROOT / "data" / "external" / "gene_names.csv"
ORION_GENE_METADATA = REPO_ROOT / "data" / "raw" / "orion" / "metadata" / "gene_metadata.parquet"

requires_gene_axis_data = pytest.mark.skipif(
    not (GENE_NAMES_CSV.exists() and ORION_GENE_METADATA.exists()),
    reason="Phase 1 minimal-subset files not present (data/ is gitignored per R5)",
)


# --- cell_lines ---


def test_cell_line_normalize_known_aliases():
    registry = load_registry()
    assert registry.normalize("hct-116") == "HCT116"
    assert registry.normalize("RPE-1") == "RPE1"
    assert registry.normalize("jurkat") == "Jurkat"


def test_cell_line_normalize_unrecognized_is_reported_not_guessed():
    registry = load_registry()
    assert registry.normalize("totally-unknown-line") is None
    normalized, unrecognized = normalize_all(["HCT116", "totally-unknown-line"], registry)
    assert normalized == ["HCT116", None]
    assert unrecognized == ["totally-unknown-line"]


# --- guides ---


def test_split_guide_pair():
    assert split_guide_pair("TET1_P1P2_A|TET1_P1P2_B") == ["TET1_P1P2_A", "TET1_P1P2_B"]


def test_construct_shape_consistent_dual_guides():
    report = check_construct_shape(
        guide_ids=["TET1_P1P2_A|TET1_P1P2_B", "non-targeting_001|non-targeting_002"],
        target_genes=["TET1", "non-targeting"],
    )
    assert report.n_expected_shape == 2
    assert report.n_unexpected_shape == 0
    assert report.n_target_mismatch == 0


def test_construct_shape_flags_unexpected_guide_count():
    report = check_construct_shape(
        guide_ids=["TET1_P1P2_A|TET1_P1P2_B", "ONLY_ONE_GUIDE"],
        target_genes=["TET1", "SRC"],
    )
    assert report.n_unexpected_shape == 1
    assert "ONLY_ONE_GUIDE" in report.unexpected_examples


def test_construct_shape_handles_hyphenated_gene_symbols():
    # HLA-DRA / KRTAP10-4 / H1-7 contain '-' in the symbol itself; a naive
    # delimiter split would misparse the prefix and report a false mismatch.
    report = check_construct_shape(
        guide_ids=["HLA-DRA_P1-1|HLA-DRA_P1-2", "KRTAP10-4_P1P2-1|KRTAP10-4_P1P2-2"],
        target_genes=["HLA-DRA", "KRTAP10-4"],
    )
    assert report.n_target_mismatch == 0


def test_construct_shape_flags_real_mismatch():
    report = check_construct_shape(
        guide_ids=["TET1_P1P2_A|TET1_P1P2_B"],
        target_genes=["SRC"],  # guide targets TET1 but authors' column says SRC
    )
    assert report.n_target_mismatch == 1


# --- genes ---


@requires_gene_axis_data
def test_resolve_active_axis_switches_to_vcc2026_when_gene_names_present():
    axis = resolve_active_axis()
    assert axis.name == "vcc2026_18533"
    assert len(axis.ensembl_ids) > 0
    assert len(axis.ensembl_ids) + len(axis.unresolved_symbols) == 18533


@requires_gene_axis_data
def test_map_to_canonical_reports_unmatched_without_silently_dropping():
    axis = resolve_active_axis()
    source_ids = axis.ensembl_ids[:100] + ["ENSG00000000000_NOT_REAL"]
    result = map_to_canonical(axis, source_ids)
    assert result.n_matched == 100
    assert result.n_unmatched_source == 1
    assert result.unmatched_source_ids == ["ENSG00000000000_NOT_REAL"]
    assert result.detected_mask.sum() == 100


@requires_gene_axis_data
def test_map_to_canonical_picks_higher_expressed_on_many_to_one():
    import numpy as np

    axis = resolve_active_axis()
    dup_id = axis.ensembl_ids[0]
    source_ids = [dup_id, dup_id]  # two source columns collapse onto the same canonical gene
    counts = np.array([[5.0, 50.0]])  # second column is far more expressed
    result = map_to_canonical(axis, source_ids, source_counts=counts)
    assert result.n_many_to_one == 1
    assert result.mapped_counts[axis.ensembl_ids.index(dup_id)] == 50.0
