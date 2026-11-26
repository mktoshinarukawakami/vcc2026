"""validation_abc_adapter: the validation-phase files (data/external/vcc_2026_controls: manifest.json,
pert_counts.csv, gene_names.csv, context_<id>.h5ad) -> NormalizedSubmissionSpec.

The run profile reproduces the frozen baseline toki315_20261013 (user decision 2026-10-14):
  seed policy legacy_toki315_v0 (global seed 111101), neighbor policy legacy_toki315_v0 = CPM-side 2-50 kb cap on
  context A only (B and C used the uncapped promoter D), 2-50 kb "measured" flags taken from context A's controls
  for every context, and the submitted amplitudes m = {A: 1.54, B: 1.595, C: 1.6607}. These choices live here, in
  the validation adapter, never in production code. `neighbor_policy="uniform_cis_cap_v1"` gives the same panel
  under the final neighbor policy (item 2a D-level diff); everything else in the profile stays as above.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from ..neighbor_policy import LEGACY, UNIFORM, check_profile
from ..spec import ContextSpec, NormalizedSubmissionSpec, list_sha256, sha256_file

ADAPTER = dict(name="validation_abc_adapter", version="1")
TOKI315_PROFILE = dict(seed_policy="legacy_toki315_v0", global_seed=111101,
                       neighbor_policy=LEGACY,
                       legacy_cpm_cap_contexts={"A": True, "B": False, "C": False},
                       m_initial={"A": 1.54, "B": 1.595, "C": 1.6607},
                       neighbor_measured_reference_context="A",
                       compat_baseline="toki315_20261013")


def validation_abc_spec(root: Path, controls_dir: str = "data/external/vcc_2026_controls",
                        expected_output_path: str = "prediction.h5ad", neighbor_policy: str = LEGACY
                        ) -> NormalizedSubmissionSpec:
    root = Path(root)
    cdir = root / controls_dir
    man = json.loads((cdir / "manifest.json").read_text())
    genes = pd.read_csv(cdir / "gene_names.csv")["gene_name"].astype(str).tolist()
    targets = pd.read_csv(cdir / "pert_counts.csv")["target_gene"].astype(str).tolist()
    cells = int(man["cells_per_pert"])
    hashes = {f"{controls_dir}/{n}": sha256_file(cdir / n) for n in ("manifest.json", "pert_counts.csv", "gene_names.csv")}
    ref_ctx = TOKI315_PROFILE["neighbor_measured_reference_context"]
    contexts = []
    for cid in man["contexts"]:
        rel = f"{controls_dir}/context_{cid}.h5ad"
        h = sha256_file(root / rel)
        hashes[rel] = h
        contexts.append(ContextSpec(context_id=cid, control_file=rel, control_sha256=h, targets=list(targets),
                                    output_cells={t: cells for t in targets},
                                    neighbor_measured_control=f"{controls_dir}/context_{ref_ctx}.h5ad"))
    spec = NormalizedSubmissionSpec(
        adapter=dict(ADAPTER, source=controls_dir, panel_id=man.get("panel_id"), partition=man.get("partition")),
        gene_axis=dict(genes=genes, n_genes=len(genes), sha256=list_sha256(genes)),
        contexts=contexts,
        expected_output=dict(path=expected_output_path,
                             row_order="contexts in spec order; within a context, targets in spec order; "
                                       "output_cells rows per target"),
        source_input_hashes=hashes,
        profile=validation_profile(neighbor_policy))
    return spec.seal()


def validation_profile(neighbor_policy: str = LEGACY) -> dict:
    prof = dict(TOKI315_PROFILE)
    if neighbor_policy == UNIFORM:
        prof["neighbor_policy"] = UNIFORM
        del prof["legacy_cpm_cap_contexts"]
    elif neighbor_policy != LEGACY:
        raise ValueError(f"unknown neighbor policy {neighbor_policy!r}")
    check_profile(prof, ADAPTER["name"])
    return prof
