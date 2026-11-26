"""mock_final_adapter: builds a NormalizedSubmissionSpec from an explicit description, for tests of the final
phase (contexts with their own target lists and cell counts). Profile = the final-phase defaults:
keyed_v1 seeds, neighbor policy uniform_cis_cap_v1 (the only policy a final adapter accepts)."""
from __future__ import annotations

from pathlib import Path

from ..neighbor_policy import UNIFORM, check_profile
from ..spec import ContextSpec, NormalizedSubmissionSpec, list_sha256, sha256_file

ADAPTER = dict(name="mock_final_adapter", version="1")
FINAL_PROFILE = dict(seed_policy="keyed_v1", global_seed=111101, neighbor_policy=UNIFORM, m_initial={},
                     compat_baseline=None)


def mock_final_spec(root: Path, genes: list[str], contexts: list[dict], expected_output_path: str = "prediction.h5ad",
                    profile: dict | None = None, hash_controls: bool = True) -> NormalizedSubmissionSpec:
    """contexts: [{context_id, control_file (relative to root), targets, output_cells (int or {target: int})}].
    A profile with a neighbor policy other than uniform_cis_cap_v1 raises NeighborPolicyStop."""
    root = Path(root)
    profile = dict(profile or FINAL_PROFILE)
    check_profile(profile, ADAPTER["name"])
    cs, hashes = [], {}
    for c in contexts:
        oc = c["output_cells"]
        cells = {t: int(oc) for t in c["targets"]} if isinstance(oc, int) else {t: int(oc[t]) for t in c["targets"]}
        p = root / c["control_file"]
        h = sha256_file(p) if (hash_controls and p.exists()) else c.get("control_sha256", "missing")
        hashes[c["control_file"]] = h
        cs.append(ContextSpec(context_id=c["context_id"], control_file=c["control_file"], control_sha256=h,
                              targets=list(c["targets"]), output_cells=cells,
                              neighbor_measured_control=c.get("neighbor_measured_control")))
    spec = NormalizedSubmissionSpec(
        adapter=dict(ADAPTER), gene_axis=dict(genes=list(genes), n_genes=len(genes), sha256=list_sha256(list(genes))),
        contexts=cs, expected_output=dict(path=expected_output_path, row_order="contexts in spec order; targets in "
                                          "spec order; output_cells rows per target"),
        source_input_hashes=hashes, profile=profile)
    return spec.seal()
