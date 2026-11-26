"""mock_def_rehearsal: the mock final D/E/F spec for the full rehearsal, built from the validation inputs.

Mock context X reads the control file of its validation source context (configs/mock_def_rehearsal.yaml
source_context_mapping) in place, read-only. Targets (each context's validation list), output cells and the gene
axis are the frozen validation ones. The profile is the final one (keyed_v1 seeds, uniform_cis_cap_v1, m from
calibrate_b_claim); no legacy policy and no validation m is carried over. The spec is marked mock_only /
submit_allowed: false and records the source mapping as provenance (spec.extra).
"""
from __future__ import annotations

from pathlib import Path

import yaml

from .mock_final import FINAL_PROFILE, mock_final_spec
from .validation_abc import validation_abc_spec

CONFIG = Path(__file__).resolve().parents[4] / "configs" / "mock_def_rehearsal.yaml"


def mock_def_rehearsal_spec(root: Path, config_path: Path = CONFIG):
    root = Path(root)
    cfg = yaml.safe_load(Path(config_path).read_text())
    val = validation_abc_spec(root)
    mapping = dict(cfg["source_context_mapping"])
    contexts = []
    for mock_id, src in mapping.items():
        vc = val.context(src)
        contexts.append(dict(context_id=mock_id, control_file=vc.control_file, targets=list(vc.targets),
                             output_cells=dict(vc.output_cells)))
    spec = mock_final_spec(root, val.genes, contexts, profile=dict(FINAL_PROFILE))
    spec.source_input_hashes = dict(val.source_input_hashes, **spec.source_input_hashes)
    spec.extra = dict(mock_only=bool(cfg["mock_only"]), submit_allowed=bool(cfg["submit_allowed"]),
                      rehearsal=cfg["rehearsal"], source_context_mapping=mapping,
                      source_adapter=val.adapter, source_validation_spec_sha256=val.spec_sha256)
    return spec.seal()
