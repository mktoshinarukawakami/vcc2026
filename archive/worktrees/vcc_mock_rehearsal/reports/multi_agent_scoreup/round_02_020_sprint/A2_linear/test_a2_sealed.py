"""Adapter tests on A4's own synthetic world + freeze procedure (no real data). Needs A4_sealed (read-only)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
A4 = HERE.parent / "A4_sealed"
sys.path.insert(0, str(A4))
sys.path.insert(0, str(A4 / "tests"))
sys.path.insert(0, str(HERE))
import synth  # noqa: E402  (A4 test helper)
from a4sealed import data as A4D, evaluate as A4E  # noqa: E402
import a2_sealed as a2s  # noqa: E402

SMALL = {"ridge_stack": {"lam_shared": 1e-2, "lam_dev": 0.5, "lam_gene": 10.0, "kd_gate": -0.5},
         "rrr": {"r": 8, "k": 4, "lam": 1e-2}, "tensor": {"r": 8, "k": 4, "n_iter": 30},
         "mean": {"mean_mode": "avg_fit"}}


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    root = tmp_path_factory.mktemp("a4world")
    synth.write_world(root, compressed=True)
    rc, out = synth.freeze(root)
    assert rc == 0
    return root, out


@pytest.fixture()
def patched(world, tmp_path, monkeypatch):
    root, out = world
    monkeypatch.setattr(a2s, "MANIFEST", out)
    monkeypatch.setattr(a2s, "FROZEN_MANIFEST_SHA", None)
    monkeypatch.setattr(a2s, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(a2s, "WORK", tmp_path / "work")
    monkeypatch.setattr(a2s, "OUT", tmp_path)
    return root, out


def test_stored_copy_memmap_equals_original(patched):
    man = a2s.load_manifest()
    mm = a2s.load_contexts_mm(man)
    full = A4E.load_contexts(man)                       # compressed -> A4 full-load fallback (reference)
    for cid in full:
        assert isinstance(mm[cid].lfc, np.memmap)
        assert np.array_equal(np.asarray(mm[cid].lfc), full[cid].lfc, equal_nan=True)
        assert np.array_equal(np.asarray(mm[cid].dcpm), full[cid].dcpm, equal_nan=True)
        assert mm[cid].input_sha256 == full[cid].input_sha256


@pytest.mark.parametrize("family", ["mean", "ridge_stack", "rrr", "tensor"])
def test_candidate_through_sealed_decision(patched, family):
    man = a2s.load_manifest()
    ctx = a2s.load_contexts_mm(man)
    cand = a2s.A2Candidate(family, SMALL[family])
    res = A4E.sealed_decision(cand, man, ctx)
    g = res["gates_alpha1_info"]["gates"]
    assert g["nonfinite_zero"]["pass"] and g["axis_mask_exact"]["pass"] and g["leakage_zero"]["pass"]
    train = set(man["targets"]["train"])
    assert all(i["n_label_pairs_declared"] > 0 for i in cand.fits)
    fp = {}
    for i in cand.fits:                                  # same fit for val and test queries of a fold
        fp.setdefault(i["fold_id"], set()).add(i["model_fingerprint"])
    assert all(len(v) == 1 for v in fp.values())
    for f in man["folds"]:
        inp = A4D.build_fold_inputs(f, ctx, man, "test", man["genes"])
        p = cand.predict(inp)
        assert {t for _, t in p.label_pairs_used} <= train
        assert all(c in f["train_contexts"] for c, _ in p.label_pairs_used)


def test_inner_tasks_exclude_both_groups_and_use_val_only(patched):
    man = a2s.load_manifest()
    ctx = a2s.load_contexts_mm(man, validate=False)
    val, test = set(man["targets"]["val"]), set(man["targets"]["test"])
    tasks = a2s.inner_tasks(man)
    assert tasks
    for f, c in tasks:
        inp = a2s.inner_inputs(man, ctx, f, c)
        fold = [x for x in man["folds"] if x["fold_id"] == f][0]
        groups = {ctx[s].group for s in inp.sources}
        assert ctx[fold["held_out_context"]].group not in groups and ctx[c].group not in groups
        assert set(inp.query_targets) <= val and not set(inp.query_targets) & test
        assert inp.heldout.context_id == c and c != fold["held_out_context"]


def test_select_freeze_decide_pipeline(patched, monkeypatch, tmp_path):
    grid = {"mean": [{"mean_mode": ["zero", "avg"]}], "ridge_stack": [{"lam_dev": [None, 1.0], "kd_gate": [None, -0.5]}],
            "rrr": [{"r": 6, "k": [2, 4]}], "tensor": [{"r": 6, "k": 3, "n_iter": 10}]}
    gp = tmp_path / "grid.json"
    gp.write_text(json.dumps(grid))
    monkeypatch.setattr(a2s, "GRID", gp)
    man = a2s.load_manifest()
    for f, c in a2s.inner_tasks(man):
        a2s.cmd_select_task(f, c)
        a2s.cmd_select_task(f, c)                         # resume: no duplicate rows
        rows = [json.loads(x) for x in (a2s.WORK / "select" / f"{f}__{c}.jsonl").read_text().splitlines()]
        assert len(rows) == 1 + 9 and len({r["config_id"] for r in rows}) == 10
        assert all(r.get("label_leak_pairs", 0) == 0 for r in rows)
    sha = a2s.cmd_freeze()
    with pytest.raises(RuntimeError):
        a2s.cmd_freeze()                                  # never overwritten
    sel = a2s.load_frozen()
    assert set(sel["folds"]) == {f["fold_id"] for f in man["folds"]} and len(sha) == 64
    out = a2s.cmd_decide("best")
    g = out["result"]["gates_alpha1_info"]["gates"]
    assert g["leakage_zero"]["pass"] and g["axis_mask_exact"]["pass"]
    assert all(out["fit_identical_val_vs_test"].values())
