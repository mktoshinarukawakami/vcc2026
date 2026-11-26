"""official_final_adapter: strict mapping of the final-phase release (2026-10-22)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from vcc2026.production.adapters.mock_final import FINAL_PROFILE  # noqa: E402
from vcc2026.production.adapters.official_final import ReleaseStop, official_final_spec  # noqa: E402
from vcc2026.production.m_policy import MPolicyStop  # noqa: E402
from vcc2026.production.spec import sha256_file  # noqa: E402

RELEASE_CFG = yaml.safe_load((ROOT / "configs" / "official_final_release.yaml").read_text())


def make_release(d: Path, ctxs=("D", "E", "F"), genes=("G1", "G2", "G3", "G4"), targets=("T1", "T2"), cells=3,
                 n_ctrl=4, n_ntc=2, manifest_extra=None):
    d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene_name": list(genes)}).to_csv(d / "genes.csv", index=False)
    pd.DataFrame({"target_gene": list(targets)}).to_csv(d / "perts.csv", index=False)
    per = {}
    for c in ctxs:
        X = sp.csr_matrix(np.arange(1, n_ctrl * len(genes) + 1, dtype=np.float32).reshape(n_ctrl, len(genes)))
        obs = pd.DataFrame({"target_gene": ["non-targeting"] * n_ctrl, "context": [c] * n_ctrl,
                            "ntc_id": [f"non-targeting-{i % n_ntc}" for i in range(n_ctrl)]},
                           index=[f"{c}_ctrl_{i}" for i in range(n_ctrl)])
        ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=list(genes))).write_h5ad(d / f"ctl_{c}.h5ad")
        per[c] = dict(n_perturbations=len(targets), control_cells=n_ctrl, n_ntc_ids=n_ntc,
                      ground_truth_cells=len(targets) * cells + n_ctrl)
    man = dict(season="2026", partition="test", panel_id="t", contexts=list(ctxs), pert_col="target_gene",
               context_col="context", control_label="non-targeting", n_genes=len(genes), n_constructs=len(targets),
               cells_per_pert=cells, per_context=per)
    man.update(manifest_extra or {})
    (d / "manifest.json").write_text(json.dumps(man))
    return d


def test_synthetic_release_maps_to_sealed_final_spec(tmp_path):
    rel = make_release(tmp_path / "rel")
    spec = official_final_spec(tmp_path, "rel", expect=dict(contexts=["D", "E", "F"], n_perturbations=2,
                                                             cells_per_pert=3, n_genes=4))
    assert spec.context_ids == ["D", "E", "F"]
    assert all(list(c.targets) == ["T1", "T2"] and set(c.output_cells.values()) == {3} for c in spec.contexts)
    assert spec.genes == ["G1", "G2", "G3", "G4"]
    assert spec.profile["seed_policy"] == FINAL_PROFILE["seed_policy"] and spec.profile["neighbor_policy"] == FINAL_PROFILE["neighbor_policy"]
    assert spec.adapter["name"] == "official_final_adapter" and spec.spec_sha256 == spec.compute_sha256()
    assert all(c.control_sha256 == sha256_file(rel / f"ctl_{c.context_id}.h5ad") for c in spec.contexts)
    assert all(c.neighbor_measured_control is None for c in spec.contexts)


@pytest.mark.parametrize("mutate, match", [
    (lambda d: (d / "manifest.json").write_text(json.dumps(dict(json.loads((d / "manifest.json").read_text()), new_key=1))), "manifest keys"),
    (lambda d: (d / "notes.txt").write_text("x"), "unknown file"),
    (lambda d: pd.DataFrame({"gene_name": ["G2", "G1", "G3", "G4"]}).to_csv(d / "genes.csv", index=False), "var order"),
    (lambda d: pd.DataFrame({"target_gene": ["T1", "T1"]}).to_csv(d / "perts.csv", index=False), "duplicate"),
    (lambda d: (d / "ctl_F.h5ad").unlink(), "context files"),
])
def test_release_problems_stop(tmp_path, mutate, match):
    rel = make_release(tmp_path / "rel")
    mutate(rel)
    with pytest.raises(ReleaseStop, match=match):
        official_final_spec(tmp_path, "rel")


def test_non_control_label_stops(tmp_path):
    rel = make_release(tmp_path / "rel")
    a = ad.read_h5ad(rel / "ctl_E.h5ad")
    a.obs["target_gene"] = a.obs["target_gene"].astype(str)
    a.obs.iloc[0, a.obs.columns.get_loc("target_gene")] = "T1"
    a.write_h5ad(rel / "ctl_E.h5ad")
    with pytest.raises(ReleaseStop, match="non-control"):
        official_final_spec(tmp_path, "rel")


def test_expectation_and_carryover_stops(tmp_path):
    rel = make_release(tmp_path / "rel")
    with pytest.raises(ReleaseStop, match="contexts"):
        official_final_spec(tmp_path, "rel", expect=dict(contexts=["A", "B", "C"]))
    with pytest.raises(ReleaseStop, match="validation control"):
        official_final_spec(tmp_path, "rel", expect=dict(forbid_control_sha256=[sha256_file(rel / "ctl_D.h5ad")]))
    with pytest.raises(MPolicyStop):
        official_final_spec(tmp_path, "rel", profile=dict(FINAL_PROFILE, m_initial={"D": 1.5}))


@pytest.mark.skipif(not (ROOT / RELEASE_CFG["release_dir"] / "manifest.json").exists(), reason="release not present")
def test_actual_release():
    spec = official_final_spec(ROOT, RELEASE_CFG["release_dir"], expect=RELEASE_CFG["expect"])
    exp = RELEASE_CFG["expect"]
    assert spec.context_ids == exp["contexts"]
    targets = list(spec.contexts[0].targets)
    assert len(targets) == exp["n_perturbations"] and all(list(c.targets) == targets for c in spec.contexts)
    assert all(set(c.output_cells.values()) == {exp["cells_per_pert"]} for c in spec.contexts)
    assert len(spec.genes) == exp["n_genes"]
    assert spec.adapter["partition"] == "test" and not spec.profile.get("m_initial")
