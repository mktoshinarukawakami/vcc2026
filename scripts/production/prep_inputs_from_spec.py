"""Write the `vcc prep` inputs for a NormalizedSubmissionSpec and print the prep options derived from it.

  <out_dir>/prep_genes.csv    header `gene_name` + the spec's ordered gene axis
  <out_dir>/prep_targets.csv  header `target_gene` + the target list
  stdout (one line, shell-parsable): CONTEXTS=<ids comma-joined> CELLS=<cells per target> GENES=<n genes>

For the validation spec both files are byte-identical to the validation bundle's gene list / target list
(tested). Stops (exit 3) when contexts have different target lists or a context-target has a non-canonical cell
count: the official per-context prep input for those cases is defined by the official_final adapter (10/22), not
guessed here.

Usage: python scripts/production/prep_inputs_from_spec.py <spec.json> <out_dir> <canonical_output_cells>
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from vcc2026.production.spec import NormalizedSubmissionSpec  # noqa: E402


def main() -> int:
    spec = NormalizedSubmissionSpec.load(Path(sys.argv[1]))
    out = Path(sys.argv[2])
    canonical = int(sys.argv[3])
    lists = [c.targets for c in spec.contexts]
    if any(l != lists[0] for l in lists):
        print("STOP: contexts have different target lists; the official per-context prep input is defined by the "
              "official_final adapter (10/22)", file=sys.stderr)
        return 3
    cells = {n for c in spec.contexts for n in c.output_cells.values()}
    if cells != {canonical}:
        print(f"STOP: NONCANONICAL_OUTPUT_CELL_COUNT {sorted(cells)} (requires_model_review)", file=sys.stderr)
        return 3
    out.mkdir(parents=True, exist_ok=True)
    (out / "prep_genes.csv").write_text("gene_name\n" + "\n".join(spec.genes) + "\n")
    (out / "prep_targets.csv").write_text("target_gene\n" + "\n".join(lists[0]) + "\n")
    print(f"CONTEXTS={','.join(spec.context_ids)} CELLS={canonical} GENES={spec.gene_axis['n_genes']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
