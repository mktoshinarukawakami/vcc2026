"""Guide -> target-gene consistency checks and single-construct filtering.

Every dataset inspected in Phase 1 (vcc2025, orion, replogle, nadig) encodes
one cell's construct as a `|`-delimited pair of guide names sharing a target
prefix (e.g. `"TET1_P1P2_A|TET1_P1P2_B"`, `"ST14_P1P2-1|ST14_P1P2-2"`), and
each dataset already ships an authoritative target-gene column from the
authors (`target_gene` / `gene_target` / `gene` / `condition_name`). We do
not re-derive target identity from guide sequences — we cross-check it.

CLAUDE.md's "人間の判断が必要な箇所 #3" (multi-guide cells with an unclear
single-guide filter rule) has NOT been observed in any of the four datasets
inspected so far: every sampled cell splits into exactly two guide names.
`check_construct_shape` makes that assumption explicit and loud — if a
dataset with a different guide count ever gets fed through this, it fails
the report rather than silently filtering.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

NTC_PREFIXES = ("non-targeting", "non_targeting", "ntc", "non-targeting_")


def split_guide_pair(raw: str) -> list[str]:
    return [g for g in raw.split("|") if g]


@dataclass
class ConstructShapeReport:
    n_cells: int
    n_expected_shape: int  # cells whose guide_id splits into exactly `expected_n_guides` parts
    n_unexpected_shape: int
    unexpected_examples: list[str]  # up to 10 raw guide_id values that didn't match
    n_target_mismatch: int  # cells where the guide-pair prefix disagrees with the authors' target_gene
    target_mismatch_examples: list[tuple[str, str]]  # (guide_id, authors' target_gene)


def check_construct_shape(
    guide_ids: list[str],
    target_genes: list[str],
    expected_n_guides: int = 2,
) -> ConstructShapeReport:
    """R2-style loud validation: never silently assume a filter rule.

    Reports (a) cells whose guide_id doesn't split into `expected_n_guides`
    parts, and (b) cells where the guide pair's own target prefix disagrees
    with the dataset's authoritative target_gene column. Both must be
    inspected by a human before deciding a filter (CLAUDE.md trigger #3) if
    either count is non-trivial.
    """
    n_expected = 0
    unexpected: list[str] = []
    n_mismatch = 0
    mismatch_examples: list[tuple[str, str]] = []

    for guide_id, target in zip(guide_ids, target_genes):
        parts = split_guide_pair(guide_id)
        if len(parts) == expected_n_guides:
            n_expected += 1
        else:
            if len(unexpected) < 10:
                unexpected.append(guide_id)
            continue

        if target.strip().lower() in NTC_PREFIXES or target.strip().lower() == "non-targeting":
            continue  # NTC guides' prefixes are already 'non-targeting' by construction
        # Check each guide name STARTS WITH the authors' own target symbol, rather than
        # independently re-deriving a prefix: gene symbols can contain '-' themselves
        # (HLA-DRA, KRTAP10-4, H1-7), which breaks any naive delimiter-based parse.
        target_lower = target.strip().lower()
        if not all(p.lower().startswith(target_lower) for p in parts):
            n_mismatch += 1
            if len(mismatch_examples) < 10:
                mismatch_examples.append((guide_id, target))

    return ConstructShapeReport(
        n_cells=len(guide_ids),
        n_expected_shape=n_expected,
        n_unexpected_shape=len(guide_ids) - n_expected,
        unexpected_examples=unexpected,
        n_target_mismatch=n_mismatch,
        target_mismatch_examples=mismatch_examples,
    )


def guide_level_symbol_mismatch(
    guide_level: pd.DataFrame,
    ensembl_to_symbol: dict[str, str],
    control: str = "non-targeting",
) -> pd.DataFrame:
    """Re-derive the construct-shape symbol-mismatch flag from the already-
    reduced `guide_level` table (2026-08-24, Phase 4 parallel item (b)).

    `check_construct_shape` runs during ingestion against raw per-cell
    obs columns (guide_id + the dataset's own authoritative target symbol
    column), and only the counts + up to 10 examples survive into the
    adapter report — not a full per-guide mismatch identity list. Rather
    than re-stream a dataset just to recover that list (violates the
    spirit of "no re-streaming" that motivated `pseudobulk_kd_quality`),
    this re-runs the identical startswith-prefix check using guide_level's
    own `guide_id` and `target_gene` (Ensembl), translating target_gene
    back to a symbol via `ensembl_to_symbol` (the inverse of
    `harmonize.genes.load_symbol_to_ensembl_reference`).

    Caveat (documented, not hidden — R2): `ensembl_to_symbol` is built by
    inverting a symbol->Ensembl dict, so if two symbols in the reference
    table map to the same Ensembl ID (e.g. an old/new HGNC name both
    present as separate rows), only one survives the inversion — this can
    turn a real HGNC-rename mismatch into a false "match" or vice versa
    for that one gene. Treat this as a diagnostic aid, not a source of
    truth equivalent to the original per-cell check.

    Returns one row per non-control guide with a `symbol_mismatch` column:
    True/False if evaluable, None if `target_gene` has no symbol on file.
    """
    rows = []
    for r in guide_level.itertuples(index=False):
        if r.target_gene == control:
            continue
        symbol = ensembl_to_symbol.get(r.target_gene)
        parts = split_guide_pair(r.guide_id) or [r.guide_id]
        mismatch = None if symbol is None else not all(p.lower().startswith(symbol.lower()) for p in parts)
        rows.append(
            {
                "dataset_id": r.dataset_id,
                "cell_line": r.cell_line,
                "context": r.context,
                "guide_id": r.guide_id,
                "target_gene": r.target_gene,
                "symbol_mismatch": mismatch,
            }
        )
    return pd.DataFrame(rows)
