from dataclasses import replace
import copy
import json

import numpy as np
import pytest
import yaml

from implementation.common import Blocked, array_sha, binding, check_binding, sha_file, split_of
from implementation.evaluation import correlation, evaluate, gates
from implementation.guards import Meta, Proof, Status, audit
from implementation import metrics as M
from implementation.preflight import Record, identity, light_file, registry, preflight
from implementation.synthetic import SyntheticStore, evaluate_outer, fit, make_planted, select_outer


def proof(cid):
    ns = "dataset:"+cid
    return Proof(Status.PASS, Status.PASS, True, frozenset({"guide:"+cid}), True, ns,
                 frozenset({(ns, "barcode")}), True, ((ns, "control"),))


def test_complete_synthetic_proof_is_positive():
    r = audit(Meta("a", "A", proof("a")), [Meta("b", "B", proof("b"))])
    assert r["status"] == "PASS" and r["counts"] == {"context": 0, "guide": 0, "cell": 0, "unresolved_control_reuse": 0}


@pytest.mark.parametrize("changes", [{"guides_complete": False}, {"cells_complete": False},
                                     {"license": Status.UNKNOWN}, {"provenance": Status.UNKNOWN},
                                     {"cell_namespace": ""}, {"controls_complete": False}])
def test_missing_proof_never_zero_leak(changes):
    r = audit(Meta("a", "A", replace(proof("a"), **changes)), [Meta("b", "B", proof("b"))])
    assert r["status"] != "PASS" and not r["leakage_zero_verified"]
    if "guides_complete" in changes:
        assert r["counts"]["guide"] is None
    if "cells_complete" in changes:
        assert r["counts"]["cell"] is None


def test_all_input_guides_have_no_query_feature_exception():
    p = replace(proof("b"), guides=proof("a").guides)
    r = audit(Meta("a", "A", proof("a")), [Meta("b", "B", p)])
    assert r["status"] == "FAIL" and r["counts"]["guide"] == 1 and r["counts"]["cell"] == 0


def test_cell_namespace_and_actual_same_cells():
    # The same literal barcode in proven distinct dataset namespaces is distinct.
    assert audit(Meta("a", "A", proof("a")), [Meta("b", "B", proof("b"))])["status"] == "PASS"
    p = replace(proof("b"), cell_namespace=proof("a").cell_namespace, cells=proof("a").cells)
    r = audit(Meta("a", "A", proof("a")), [Meta("b", "B", p)])
    assert r["counts"]["cell"] == 1 and r["status"] == "FAIL"


def test_h1_repeated_control_pool_is_not_perturbation_leak_proof():
    p = replace(proof("a"), control_keys=proof("a").control_keys*3)
    r = audit(Meta("a", "A", p), [Meta("b", "B", proof("b"))])
    assert r["status"] == "FAIL" and r["counts"]["cell"] == 0
    assert r["proof_states"]["a"]["controls"] == "FAIL"


@pytest.mark.parametrize("keys", [(('', 'control'),), (('wrong-namespace', 'control'),), (('dataset:a', ''),), ('malformed',), ()])
def test_malformed_control_namespace_or_keys_fail(keys):
    p = replace(proof("a"), control_keys=keys)
    r = audit(Meta("a", "A", p), [Meta("b", "B", proof("b"))])
    assert r["status"] == "FAIL" and r["proof_states"]["a"]["controls"] == "FAIL"


def test_cross_context_unresolved_control_pool_is_assessed():
    p = replace(proof("b"), cell_namespace=proof("a").cell_namespace,
                cells=frozenset({(proof("a").cell_namespace, "other-cell")}), control_keys=proof("a").control_keys)
    r = audit(Meta("a", "A", proof("a")), [Meta("b", "B", p)])
    assert r["status"] == "FAIL" and r["counts"]["unresolved_control_reuse"] == 1 and r["counts"]["cell"] == 0


def test_normalized_cell_line_group_exclusion():
    r = audit(Meta("a", "K-562", proof("a")), [Meta("b", "K562", proof("b"))])
    assert r["status"] == "FAIL" and r["counts"]["context"] == 1


def npz_record(tmp_path):
    p = tmp_path/"synthetic.npz"
    genes = np.array(["a", "b", "c", "d"])
    np.savez_compressed(p, genes=genes, targets=np.array(["T0", "T1"]), detected=np.ones(4, bool),
                        n_cells=np.array([25, 50], np.int64), lfc=np.ones((2, 4), np.float32), dcpm=np.zeros((2, 4), np.float32))
    return Record("c", "synthetic", "C", (True, True), "PASS", "synthetic", p, sha_file(p), p.stat().st_size), genes


def test_typed_registry_and_header_only_light_reads(tmp_path):
    r, genes = npz_record(tmp_path)
    data = {"contexts": {"c": {"cell_line": "C", "dataset_id": "synthetic", "allowed_role": ["train", "eval"],
                              "qc": {"status": "PASS"}, "output": {"npz": str(r.path), "sha256": r.sha256, "bytes": r.size}}}}
    path = tmp_path/"reg.yaml"
    path.write_text(yaml.safe_dump(data))
    assert registry(path)[0].role == (True, True)
    rec, a = light_file(r, genes, full_hash=False)
    assert rec["decoded_members"] == ["targets", "genes", "detected", "n_cells"]
    assert rec["hash_status"] == "UNKNOWN" and rec["identity"] == identity(r.path)
    assert "lfc" not in a and "dcpm" not in a
    data["contexts"]["c"]["output"] = "ambiguous"
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(Blocked):
        registry(path)


def test_current_hash_axis_size_and_pin_mismatch(tmp_path):
    r, genes = npz_record(tmp_path)
    assert light_file(r, genes, full_hash=True)[0]["hash_status"] == "PASS_FRESH_REHASH"
    for bad in [replace(r, sha256="0"*64), replace(r, size=r.size+1)]:
        with pytest.raises(Blocked):
            light_file(bad, genes)
    with pytest.raises(Blocked):
        light_file(r, genes[::-1])
    with pytest.raises(Blocked):
        light_file(r, genes, {"PASS": False})


def test_root_hash_receipt_identity_reuse_and_tamper(tmp_path):
    r, genes = npz_record(tmp_path)
    ident = dict(identity(r.path), path=str(r.path))
    pin = {"identity_before": dict(ident), "identity_after": dict(ident),
           "actual_sha256": r.sha256, "expected_sha256": r.sha256, "PASS": True}
    x, _ = light_file(r, genes, pin, full_hash=False, identity_receipt_certified=True)
    assert x["hash_status"] == "PASS_ROOT_HASH_RECEIPT_IDENTITY_REUSED" and x["sha256"] == r.sha256
    bad = copy.deepcopy(pin); bad["identity_after"]["mtime_ns"] += 1
    with pytest.raises(Blocked):
        light_file(r, genes, bad, full_hash=False, identity_receipt_certified=True)


def test_unbound_legacy_or_wrong_schema_receipt_cannot_certify_reuse(tmp_path):
    r, genes = npz_record(tmp_path)
    ident = dict(identity(r.path), path=str(r.path))
    pin = {"identity_before": dict(ident), "identity_after": dict(ident),
           "actual_sha256": r.sha256, "expected_sha256": r.sha256, "PASS": True}
    x, _ = light_file(r, genes, pin, full_hash=False)
    assert x["hash_status"] == "UNKNOWN" and x["sha256"] is None


@pytest.mark.parametrize("schema", ["prepared-PB-current-hash-identity-v1", "schema-tampered"])
def test_root_receipt_schema_hash_bypass_is_blocked_or_uncertified(tmp_path, monkeypatch, schema):
    from implementation import preflight as pf
    r, genes = npz_record(tmp_path)
    reg = tmp_path/'reg.yaml'
    reg.write_text(yaml.safe_dump({'contexts':{'c':{'cell_line':'C','dataset_id':'synthetic','allowed_role':['train','eval'],
        'qc':{'status':'PASS'},'output':{'npz':str(r.path),'sha256':r.sha256,'bytes':r.size}}}}))
    gp = tmp_path/'genes.csv';gp.write_text('gene\n'+'\n'.join(genes)+'\n')
    ident = dict(identity(r.path),path=str(r.path))
    ip = tmp_path/'receipt.json';ip.write_text(json.dumps({'schema':schema,'status':'PASS','checks':[
        {'identity_before':ident,'identity_after':ident,'actual_sha256':r.sha256,'expected_sha256':r.sha256,'PASS':True}]}))
    if schema == 'prepared-PB-current-hash-identity-v1':
        with pytest.raises(Blocked,match='receipt changed'):
            pf.preflight(reg,gp,ip,tmp_path,tmp_path/'review',False)
    else:
        # Wrong schema cannot acquire certified=True, even if it carries identity fields.
        captured=[]
        def intercept(rec, axis, pin, full, certified):
            captured.append(certified);raise Blocked('intercept synthetic-only read')
        monkeypatch.setattr(pf,'light_file',intercept)
        ev = tmp_path/'metadata_audit.json';ev.write_text('{}')
        monkeypatch.setattr(pf,'PINNED_A3',{'metadata_audit.json':sha_file(ev)})
        review = tmp_path/'review';review.write_text('synthetic')
        monkeypatch.setattr(pf,'H1_REVIEW_SHA',sha_file(review))
        with pytest.raises(Blocked,match='intercept'):
            pf.preflight(reg,gp,ip,tmp_path,review,False)
        assert captured == [False]


def test_target_hash_global_exact():
    import hashlib
    u = int(hashlib.sha256(b"TP53").hexdigest()[:16], 16)/16**16
    expected = "test" if u < .2 else "val" if u < .4 else "train"
    assert split_of("TP53") == split_of(" TP53 ") == expected


def test_outer_context_truth_mutation_does_not_select_or_predict():
    a, b = make_planted(), make_planted()
    b.screens["K562"].responses[:] = np.nan
    ra, pa, sa = select_outer(a, "K562")
    rb, pb, sb = select_outer(b, "K562")
    assert ra["selected"] == rb["selected"] and ra["model_fingerprint"] == rb["model_fingerprint"]
    assert np.array_equal(pa, pb) and np.array_equal(sa, sb)
    assert not any(e["context"] == "K562" and e["purpose"] in {"labels", "query_feature", "inner_validation_truth"} for e in b.log)
    assert "outer_final_truth" not in {e["purpose"] for e in b.log}


def test_test_labels_mutation_does_not_fit_or_select_but_query_is_live():
    a, b = make_planted(), make_planted()
    rows = [b.pos[t] for t in b.splits["test"]]
    for c in b.screens:
        b.screens[c].responses[rows] *= -20
    ra, pa, _ = select_outer(a, "K562")
    rb, pb, _ = select_outer(b, "K562")
    assert ra["selected"] == rb["selected"] and ra["model_fingerprint"] == rb["model_fingerprint"]
    assert not np.allclose(pa, pb)


def test_training_view_rejects_outer_context_and_query_labels():
    s = make_planted()
    v = s.view(("HCT116", "HEK293T", "RPE1"), s.splits["train"])
    with pytest.raises(Blocked):
        v.rows("K562", s.splits["train"], "labels")
    with pytest.raises(Blocked):
        v.rows("HCT116", s.splits["test"], "labels")
    with pytest.raises(Blocked):
        v.rows("HCT116", s.splits["test"], "inner_validation_truth")
    with pytest.raises(Blocked):
        s.final_truth("K562", s.splits["test"], {})


def test_unknown_proof_stops_before_fit_and_real_store_blocked():
    s = make_planted()
    s.screens["K562"].meta = replace(s.screens["K562"].meta, proof=replace(s.screens["K562"].meta.proof, guides_complete=False))
    with pytest.raises(Blocked):
        select_outer(s, "K562")
    assert not s.log
    with pytest.raises(Blocked):
        SyntheticStore(s.screens, s.targets, s.genes, s.mask, "REAL_PB")


def test_direct_fit_unknown_proof_is_blocked_before_rows_are_read():
    s=make_planted()
    s.screens['HCT116'].meta=replace(s.screens['HCT116'].meta,
        proof=replace(s.screens['HCT116'].meta.proof,provenance=Status.UNKNOWN))
    sources=('HCT116','HEK293T','RPE1')
    v=s.view(sources,s.splits['train'])
    with pytest.raises(Blocked,match='direct fit'):
        fit(v,sources,('scalar',.001))
    assert not s.log


def test_planted_simple_recovery_final_truth_after_freeze_and_determinism():
    a, b = make_planted(), make_planted()
    ra, P, S = select_outer(a, "K562")
    rb, Q, _ = select_outer(b, "K562")
    assert ra == rb and np.array_equal(P, Q)
    truth = a.screens["K562"].responses[[a.pos[t] for t in a.splits["test"]]]
    assert np.max(np.abs(P-truth)) < 1e-3
    cand, safe = evaluate_outer(a, "K562", ra, P, S)
    assert cand["metrics"]["centered_cosine"] > .999
    assert cand["metrics"]["mse_proxy"] < 1e-6
    frozen = next(i for i, e in enumerate(a.log) if e["purpose"] == "recipe_frozen")
    truth_read = next(i for i, e in enumerate(a.log) if e["purpose"] == "outer_final_truth")
    assert truth_read > frozen
    assert "norm_correlation" in cand["metrics"] and "cell_count_confounding" in cand["metrics"]


def test_input_prediction_mask_and_code_grid_hash_enforcement():
    s = make_planted()
    r, P, S = select_outer(s, "K562")
    with pytest.raises(Blocked):
        evaluate_outer(s, "K562", r, P+1, S)
    bad = copy.deepcopy(binding()); bad["grid"][0][1] = 99
    with pytest.raises(Blocked):
        check_binding(bad)
    s.screens["HCT116"].responses[0, 0] += 1
    with pytest.raises(Blocked):
        evaluate_outer(s, "K562", r, P, S)


@pytest.mark.parametrize('mutation', ['license', 'guide_overlap', 'controls', 'cell_count'])
def test_metadata_proof_rechecked_after_freeze(mutation):
    s = make_planted()
    r, P, S = select_outer(s, "K562")
    p=s.screens['HCT116'].meta.proof
    if mutation == 'cell_count':
        s.screens['K562'].n_cells[0] += 1
    else:
        changes={'license':{'license':Status.UNKNOWN},'guide_overlap':{'guides':s.screens['K562'].meta.proof.guides},
                 'controls':{'control_keys':p.control_keys*3}}[mutation]
        s.screens['HCT116'].meta=replace(s.screens['HCT116'].meta,proof=replace(p,**changes))
    with pytest.raises(Blocked):
        evaluate_outer(s, "K562", r, P, S)
    assert not any(e['purpose']=='outer_final_truth' for e in s.log)


def metric_args():
    T = np.random.default_rng(1).normal(size=(12, 20))
    return T, [f"g{i}" for i in range(20)], [f"T{i}" for i in range(12)], np.ones(20, bool), np.arange(12)*25, np.ones(12, int)


def test_actual_prediction_mask_nan_unknown_leak_blocks_metrics():
    T, genes, ts, mask, nc, ns = metric_args()
    for P, pm, lk in [(T, ~mask, "PASS"), (np.full_like(T, np.nan), mask, "PASS"), (T, mask, "UNKNOWN")]:
        r = evaluate(P, T, genes, ts, pm, mask, nc, ns, lk)
        assert r["metrics"] is None and not all(r["integrity"].values())


def test_metrics_inherited_conventions_and_diagnostics():
    T, genes, ts, mask, nc, ns = metric_args()
    r = evaluate(2*T, T, genes, ts, mask, mask, nc, ns, "PASS")
    m = r["metrics"]
    assert m["mse_proxy"] < 1e-20 and m["mse_proxy_scale"] == pytest.approx(.5)
    assert m["mse_proxy_unit"] == pytest.approx(1) and m["mse_proxy_inner_fixed_scale"] == pytest.approx(1)
    assert m["centered_cosine"] == pytest.approx(1) and m["same_target_retrieval"] == pytest.approx(1)
    assert correlation(np.ones(10), np.ones(10), True)["status"] == "NA"
    assert M.pds_like(np.zeros_like(T), T, mask)["mean"] == pytest.approx(.5)
    # Own-gene spike influences other rows' column centering: inherited order retained.
    spike = T.copy(); spike[0, 0] = 100
    feat, panel = M.build_feature_masks(mask, genes, ["g0"] + ts[1:])
    assert np.allclose(M.centered_cosine(spike, T, feat), M.row_cosine(M.center(spike), M.center(T), feat))
    assert not panel[0]


def fold_fixture():
    safe = {"centered_cosine": 0., "strong_quartile_cosine": 0., "top100_sign": 0., "mse_proxy": 1.,
            "same_target_retrieval": .1, "pds_like": .5}
    cand = {"centered_cosine": .2, "strong_quartile_cosine": .25, "top100_sign": .1, "mse_proxy": .5,
            "same_target_retrieval": .2, "pds_like": .5}
    def result(m):
        return {"metrics": dict(m), "integrity": {"nonfinite_zero": True, "axis_mask_exact": True, "leakage_zero": True},
                "actual_mask": {"exact": True}, "targets_sha256": "targets", "axis_sha256": "genes"}
    return {f"F{i}": result(cand) for i in range(4)}, {f"F{i}": result(safe) for i in range(4)}


def test_per_gate_vs_joint_proposal_and_all_reference_integrity():
    c, s = fold_fixture()
    assert gates(c, s)["inherited_per_gate_decision"] == "PASS"
    for f, key in zip(c, ("centered_cosine", "strong_quartile_cosine", "top100_sign", "mse_proxy")):
        c[f]["metrics"][key] = s[f]["metrics"][key]
    r = gates(c, s)
    assert r["inherited_per_gate_decision"] == "PASS" and r["joint_folds"] == 0
    assert r["decision"] == "HOLD_PROTOCOL" and r["joint_policy_approval"] == "NOT_ADOPTED_PROPOSAL"
    c, s = fold_fixture(); s["F0"]["integrity"]["nonfinite_zero"] = False
    assert gates(c, s)["inherited_per_gate_decision"] == "FAIL"


def test_three_folds_require_all_three_and_exact_thresholds():
    c, s = fold_fixture(); del c["F3"]; del s["F3"]
    assert gates(c, s)["required_folds"] == 3
    c["F0"]["metrics"]["centered_cosine"] = .149999
    assert gates(c, s)["decision"] == "FAIL"
    with pytest.raises(ValueError):
        gates({"F0": c["F0"]}, {"F0": s["F0"]})
