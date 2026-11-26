"""Phase 4: full de_tables/ generation for vcc2025 (all ~150 real targets),
across the full reachable (n_cells, depth) grid x 5 seeds. Chosen as the
first full-scope dataset because (a) it's small enough to be tractable in
one sitting, and (b) it's the same dataset the extrapolation test needs, so
reuses the same subsample-loading step.
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))

from build_de_tables import DE_TABLES_DIR, build_de_tables  # noqa: E402

from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
from vcc2026.io.adapters.vcc2025 import CONTROL_LABEL, REAL_H5AD, build_cell_level_adata_subsample  # noqa: E402


def main() -> None:
    axis = resolve_active_axis()
    print("loading vcc2025 real training subsample...")
    adata = build_cell_level_adata_subsample(REAL_H5AD, axis=axis, max_cells_per_target=450, max_ntc_cells=2000, seed=0)
    print(f"subsample: {adata.n_obs} cells x {adata.n_vars} genes")

    targets = sorted(t for t in adata.obs["target_gene"].unique() if t != CONTROL_LABEL)
    print(f"n_targets={len(targets)}")

    summary = build_de_tables(
        adata,
        dataset_id="vcc2025",
        cell_line="H1",
        context="none",
        target_col="target_gene",
        control=CONTROL_LABEL,
        targets=targets,
        out_dir=DE_TABLES_DIR,
    )
    out_csv = REPO_ROOT / "reports" / "vcc2025_de_tables_summary.csv"
    summary.to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
