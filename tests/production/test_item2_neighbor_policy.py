"""Item 2a: neighbor policies (legacy_toki315_v0 validation-only, uniform_cis_cap_v1 final) and the cache policy.

The D-level diff itself (E1 / E2 on the frozen toki315 D) is scripts/production/item2_neighbor_cap_diff.py; its
report is checked here. Run: .venv/bin/python -m pytest tests/production -q -p no:cacheprovider
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))

from vcc2026.production.adapters import mock_final_spec, official_final_spec, validation_abc_spec  # noqa: E402
from vcc2026.production.adapters.mock_final import FINAL_PROFILE  # noqa: E402
from vcc2026.production.cache import KEY_FIELDS, UNRESOLVED, ArtifactStore, StaleCacheError, make_key  # noqa: E402
from vcc2026.production.neighbor_policy import (LEGACY, UNIFORM, NeighborPolicyStop, check_profile,  # noqa: E402
                                                cpm_cap_applies)
from vcc2026.production.preflight import run_preflight, stage_components  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec  # noqa: E402

CFG = yaml.safe_load((ROOT / "configs" / "production.yaml").read_text())
VAL = validation_abc_spec(ROOT)
VAL_U = validation_abc_spec(ROOT, neighbor_policy=UNIFORM)
LEGACY_MAP = {"A": True, "B": False, "C": False}


def mock(context_ids, profile=None):
    genes = VAL.genes[:50]
    cs = [dict(context_id=c, control_file=f"nonexistent/{c}.h5ad", control_sha256="0" * 64, targets=genes[:3],
               output_cells=400) for c in context_ids]
    return mock_final_spec(ROOT, genes, cs, profile=profile, hash_controls=False)


def as_adapter(spec, adapter_name, profile):
    """The same spec body under another adapter name / profile, resealed (bypasses the adapters' own guards)."""
    d = spec.body()
    d["adapter"] = dict(d["adapter"], name=adapter_name)
    d["profile"] = profile
    d["spec_sha256"] = ""
    return NormalizedSubmissionSpec.from_dict(d).seal()


# ---------------- policies ----------------
def test_uniform_caps_every_context_independent_of_label():
    for ids in (["D", "E", "F"], ["F", "D", "E"], ["A", "B", "C"], ["ctx_1", "x"]):
        s = mock(ids)
        assert s.profile["neighbor_policy"] == UNIFORM
        assert all(cpm_cap_applies(s, c) for c in ids)
    assert all(cpm_cap_applies(VAL_U, c) for c in VAL_U.context_ids)
    assert "legacy_cpm_cap_contexts" not in FINAL_PROFILE and "legacy_cpm_cap_contexts" not in VAL_U.profile


def test_legacy_is_validation_only_and_reproduces_toki315_switch():
    assert VAL.profile["neighbor_policy"] == LEGACY
    assert {c: cpm_cap_applies(VAL, c) for c in VAL.context_ids} == LEGACY_MAP
    with pytest.raises(NeighborPolicyStop):
        mock(["D", "E", "F"], profile=dict(FINAL_PROFILE, neighbor_policy=LEGACY, legacy_cpm_cap_contexts=LEGACY_MAP))
    with pytest.raises(NeighborPolicyStop):
        official_final_spec(ROOT, "release", profile=dict(FINAL_PROFILE, neighbor_policy=LEGACY,
                                                         legacy_cpm_cap_contexts=LEGACY_MAP))
    from vcc2026.production.adapters.official_final import ReleaseStop
    with pytest.raises(ReleaseStop):                  # uniform passes the guard; a missing release dir STOPs
        official_final_spec(ROOT, "no_such_release_dir")
    with pytest.raises(NeighborPolicyStop):           # uniform takes no per-context switch
        check_profile(dict(FINAL_PROFILE, legacy_cpm_cap_contexts=LEGACY_MAP), "mock_final_adapter")
    with pytest.raises(NeighborPolicyStop):           # unknown / undecided policy names
        check_profile(dict(FINAL_PROFILE, neighbor_policy="pending_item2"), "mock_final_adapter")


def test_final_spec_with_legacy_fails_preflight_and_runner(tmp_path):
    import run_pipeline as rp
    bad = as_adapter(VAL, "mock_final_adapter", dict(VAL.profile))     # legacy profile under a final adapter name
    r = run_preflight(ROOT, bad, CFG, tmp_path / "pf")
    assert r["verdict"] == "FAIL" and "NEIGHBOR_POLICY" in [p["code"] for p in r["problems"]]
    assert not r["heavy_build_ready"]
    sp = tmp_path / "bad.json"
    bad.save(sp)
    with pytest.raises(NeighborPolicyStop):
        rp.Runner(ROOT, sp, ROOT / "configs" / "production.yaml", "_t_item2_bad")
    assert not (ROOT / "data" / "interim" / "production_runs" / "_t_item2_bad").exists()


def test_validation_specs_differ_only_in_the_neighbor_policy():
    a, b = VAL.body(), VAL_U.body()
    pa, pb = a.pop("profile"), b.pop("profile")
    a.pop("spec_sha256", None), b.pop("spec_sha256", None)
    assert a == b
    assert {k for k in set(pa) | set(pb) if pa.get(k) != pb.get(k)} == {"neighbor_policy", "legacy_cpm_cap_contexts"}


# ---------------- cache policy (F) ----------------
def comps(**over):
    base = {k: f"v_{k}" for k in KEY_FIELDS}
    base.update(stage="nb50", context_id="A", neighbor_policy_version=LEGACY, upstream=[])
    base.update(over)
    return base


def write_artifact(store, comp, content=b"same bytes"):
    d = store.dir_for(comp["stage"], make_key(comp))
    d.mkdir(parents=True, exist_ok=True)
    (d / "D.npy").write_bytes(content)
    return store.write_meta(comp["stage"], comp, {"D": d / "D.npy"})


@pytest.mark.parametrize("field,new", [("neighbor_policy_version", UNIFORM), ("neighbor_table_sha256", "other_table"),
                                       ("git_sha", "other_commit"), ("spec_sha256", "other_spec")])
def test_cache_key_component_change_is_stale_never_reused(tmp_path, field, new):
    store = ArtifactStore(tmp_path)
    old = comps()
    d_old = write_artifact(store, old)
    meta_before = (d_old / "metadata.json").read_bytes()
    cur = comps(**{field: new})
    assert make_key(cur) != make_key(old)
    chk = store.check("nb50", cur)
    assert chk["status"] == "stale" and field in chk["other_artifacts"][0]["component_mismatch"]
    with pytest.raises(StaleCacheError):
        store.validate_for_use("nb50", cur, d_old)
    assert (d_old / "metadata.json").read_bytes() == meta_before          # never rewritten
    assert sorted(p.name for p in (store.base / "nb50").iterdir()) == [d_old.name]   # nothing new created


def test_old_abc_cache_not_reused_under_uniform_even_with_identical_content(tmp_path):
    store = ArtifactStore(tmp_path)
    old = {c: write_artifact(store, comps(context_id=c)) for c in "ABC"}
    for c in "ABC":
        cur = comps(context_id=c, neighbor_policy_version=UNIFORM)
        # identical bytes would be produced for A under uniform; the legacy artifact is still not reusable
        assert store.check("nb50", cur)["status"] == "stale"
        with pytest.raises(StaleCacheError):
            store.validate_for_use("nb50", cur, old[c])
    assert not any(hasattr(store, n) for n in ("adopt", "relabel", "rewrite_meta"))


def test_unresolved_component_cannot_be_written(tmp_path):
    store = ArtifactStore(tmp_path)
    with pytest.raises(StaleCacheError):
        write_artifact(store, comps(neighbor_table_sha256=f"{UNRESOLVED}:pairs-missing"))
    assert not (store.base / "nb50").exists() or not list((store.base / "nb50").glob("*/metadata.json"))


def test_stage_components_legacy_vs_uniform():
    for cl, cu in zip(VAL.contexts, VAL_U.contexts):
        for st in ("pairs", "dmat", "prom", "nb50", "render"):
            a = stage_components(VAL, cl, st, CFG, ROOT, "reg", ["u"], neighbor_table="tab")
            b = stage_components(VAL_U, cu, st, CFG, ROOT, "reg", ["u"], neighbor_table="tab")
            assert set(KEY_FIELDS) <= set(a)
            assert a["neighbor_policy_version"] == LEGACY and b["neighbor_policy_version"] == UNIFORM
            assert make_key(a) != make_key(b)
            assert a["git_sha"] == b["git_sha"] and a["git_sha"].split("+")[0]
            assert (a["neighbor_table_sha256"] == "tab") == (st in ("prom", "nb50", "render"))
        nb_a = stage_components(VAL, cl, "nb50", CFG, ROOT, "reg", [], neighbor_table="tab")
        nb_b = stage_components(VAL_U, cu, "nb50", CFG, ROOT, "reg", [], neighbor_table="tab")
        # the cap switch itself is part of the nb50 config hash: equal for A (capped before), different for B / C
        assert (nb_a["model_config_sha256"] == nb_b["model_config_sha256"]) == LEGACY_MAP[cl.context_id]


# ---------------- D-level diff report (scripts/production/item2_neighbor_cap_diff.py) ----------------
def test_item2a_neighbor_cap_diff_report():
    p = ROOT / "reports" / "item2_neighbor_cap_diff.json"
    assert p.exists(), "run scripts/production/item2_neighbor_cap_diff.py first"
    r = json.loads(p.read_text())
    assert r["verdict"] == "PASS", {k: v for k, v in r["checks"].items() if not v}
    assert r["specs"]["uniform_spec_sha256"] == VAL_U.spec_sha256 and r["specs"]["legacy_spec_sha256"] == VAL.spec_sha256
    for c, capped_before in LEGACY_MAP.items():
        assert (f"E1_{c}_bytewise_equal_frozen" in r["checks"]) == capped_before
        assert (f"E2_{c}_changes_only_gated" in r["checks"]) == (not capped_before)
