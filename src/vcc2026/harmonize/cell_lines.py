"""Cell line name normalization against configs/cell_lines.yaml."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]


@dataclass
class CellLineRegistry:
    canonical_names: list[str]
    alias_to_canonical: dict[str, str]  # lowercased alias -> canonical name
    metadata: dict[str, dict]  # canonical name -> full yaml record

    def normalize(self, raw_name: str) -> str | None:
        """Return the canonical name for `raw_name`, or None if unrecognized.

        Never guesses: an unrecognized name must be reported (R2), not coerced.
        """
        key = raw_name.strip().lower()
        return self.alias_to_canonical.get(key)


def load_registry(config_path: Path | None = None) -> CellLineRegistry:
    config_path = config_path or (REPO_ROOT / "configs" / "cell_lines.yaml")
    cfg = yaml.safe_load(config_path.read_text())["cell_lines"]

    alias_to_canonical: dict[str, str] = {}
    for canonical, record in cfg.items():
        alias_to_canonical[canonical.strip().lower()] = canonical
        for alias in record.get("aliases", []):
            alias_to_canonical[str(alias).strip().lower()] = canonical

    return CellLineRegistry(
        canonical_names=list(cfg.keys()),
        alias_to_canonical=alias_to_canonical,
        metadata=cfg,
    )


def normalize_all(raw_names: list[str], registry: CellLineRegistry | None = None) -> tuple[list[str | None], list[str]]:
    """Normalize a batch of raw cell-line labels.

    Returns (normalized_names_or_None, sorted_list_of_unrecognized_raw_values).
    Unrecognized values are never coerced to a guess — caller must decide
    (CLAUDE.md "人間の判断が必要な箇所" #2-adjacent: unresolved identity).
    """
    registry = registry or load_registry()
    normalized = [registry.normalize(name) for name in raw_names]
    unrecognized = sorted({raw for raw, norm in zip(raw_names, normalized) if norm is None})
    return normalized, unrecognized
