"""freeze_split, data contract, leakage canaries, reference predictors and the end-to-end sealed decision,
all on synthetic data written under pytest's basetemp."""
import json
from dataclasses import replace

import numpy as np
import pytest

import synth
from a4sealed import evaluate as E
from a4sealed import gates as Gt
from a4sealed.common import split_of
from a4sealed.data import (ContextData, Prediction, audit_leakage, build_fold_inputs, load_context_npz,
                           npz_member_memmap, to_eval_space_pred, to_eval_space_truth)
from a4sealed.predictors import (MeanOfOtherContexts, SafeAnalogV0, ZeroPredictor, anti_share, combine_vote,
                                 donor_svd)


@pytest.fixture(scope="module")
def frozen(tmp_path_factory):
    root = tmp_path_factory.mktemp("world")
    world = synth.write_world(root)
    rc, out = synth.freeze(root)
    assert rc == 0
    man = E.load_manifest(out)
    ctx = E.load_contexts(man)
    return root, world, man, ctx, out


# ------------------------------------------------------------------------------------------- freeze_split
def test_manifest_fields_and_rules(frozen):
    root, world, man, ctx, out = frozen
    assert [f["fold_id"] for f in man["folds"]] == ["F1", "F2", "F3", "F4"]
    f1 = man["folds"][0]
    assert f1["held_out_context"] == "replogle_k562_gw"            # K562 priority: replogle GW over nadig
    assert "nadig_k562" not in f1["train_contexts"] and "nadig_k562" in f1["excluded_same_group"]
    for f in man["folds"]:
        assert f["held_out_context"] not in f["train_contexts"]
        assert set(f["eval_targets"]["test"]) <= set(man["targets"]["test"])
        assert set(f["eval_targets"]["val"]) <= set(man["targets"]["val"])
        assert len(f["eval_targets"]["test"]) >= 5
    tr, va, te = (set(man["targets"][k]) for k in ("train", "val", "test"))
    assert not (tr & va) and not (tr & te) and not (va & te)
    for k in ("train", "val", "test"):
        assert all(split_of(t) == k for t in man["targets"][k])
    det = np.ones(len(man["genes"]), bool)
    for f in man["folds"]:
        det &= ctx[f["held_out_context"]].detected
    assert man["gene_mask"]["indices"] == [int(i) for i in np.flatnonzero(det)]


def test_manifest_is_immutable_and_tamper_evident(frozen):
    root, world, man, ctx, out = frozen
    rc, _ = synth.freeze(root)
    assert rc == 2                                                  # refuses to overwrite
    bad = root / "tampered.json"
    d = json.loads(out.read_text()); d["targets"]["test"] = d["targets"]["test"][1:]
    bad.write_text(json.dumps(d, sort_keys=True, indent=1))
    (root / "tampered.json.sha256").write_text((root / "split_manifest.json.sha256").read_text())
    with pytest.raises(RuntimeError):
        E.load_manifest(bad)


def test_freeze_detects_sha_mismatch_and_ambiguity(tmp_path):
    r1 = tmp_path / "a"; synth.write_world(r1)
    p = r1 / "pb" / "orion_hct116.npz"
    b = bytearray(p.read_bytes()); b[-1] ^= 1; p.write_bytes(bytes(b))
    assert synth.freeze(r1)[0] == 2
    r2 = tmp_path / "b"
    synth.write_world(r2, contexts=synth.CONTEXTS + [("other_hct116", "x", "HCT116", "CRISPRi")])
    assert synth.freeze(r2)[0] == 3                                 # two HCT116 contexts -> human decision
    assert synth.freeze(r2, ["--fold-map", "F2=orion_hct116"])[0] == 0
    r3 = tmp_path / "c"
    synth.write_world(r3, registry_overrides={"orion_hct116": {"qc_status": "FAIL"},
                                              "orion_hek293t": {"qc_status": "FAIL"}})
    assert synth.freeze(r3)[0] == 3                                 # < 3 folds -> human decision


def test_memmap_and_compressed_fallback(tmp_path, frozen):
    root, world, man, ctx, out = frozen
    p = root / "pb" / "orion_hct116.npz"
    mm = npz_member_memmap(p, "lfc")
    z = np.load(p)
    assert isinstance(mm, np.memmap) and np.array_equal(np.asarray(mm), z["lfc"], equal_nan=True)
    rc = tmp_path / "cmp"; synth.write_world(rc, compressed=True)
    assert npz_member_memmap(rc / "pb" / "orion_hct116.npz", "lfc") is None
    cd = load_context_npz(rc / "pb" / "orion_hct116.npz", "x", "HCT116", "orion")
    assert cd.lfc.shape[1] == 400


def test_contract_rejects_nan_on_detected(tmp_path):
    w = synth.make_world()
    d = synth.make_context(w, "bad", 0.5)
    j = int(np.flatnonzero(d["detected"])[0]); d["lfc"][0, j] = np.nan
    np.savez(tmp_path / "bad.npz", **d)
    with pytest.raises(ValueError):
        load_context_npz(tmp_path / "bad.npz", "bad", "HCT116", "orion")


# --------------------------------------------------------------------------------------------- eval space
def test_eval_space_round_trip(frozen):
    root, world, man, ctx, out = frozen
    ho = ctx["orion_hct116"]
    ts = list(ho.targets[:5])
    T = to_eval_space_truth(ho, ts)
    ctrl = np.nan_to_num(ho.ctrl_cpm.astype(np.float64))
    cpm_t = np.clip(ctrl[None] + np.nan_to_num(ho.dcpm[[ho.row(t) for t in ts]].astype(np.float64)), 0, None)
    D = np.log2(np.where(ctrl > 0, cpm_t / np.where(ctrl > 0, ctrl, 1), 1.0))
    P = to_eval_space_pred(D, ctrl)
    m = ho.detected & (ctrl > 0)
    assert np.allclose(P[:, m], np.nan_to_num(T)[:, m], atol=2e-3)
    assert np.allclose(to_eval_space_pred(np.zeros_like(D), ctrl), 0.0)


# ------------------------------------------------------------------------------------------ leakage canaries
class LabelCheater:
    """Declares a TEST target of an input context as a training label -> must be counted."""
    name = "cheater"

    def predict(self, inputs):
        p = ZeroPredictor().predict(inputs)
        t = inputs.query_targets[0]
        cid = next(iter(inputs.sources))
        p.label_pairs_used = {(cid, t), ("orion_hct116", "whatever")}
        return p


class ContextSmuggler:
    """Smuggles the held-out context's perturbed rows into its inputs (as if fetched from the registry)."""
    name = "smuggler"

    def __init__(self, contexts, held_out):
        self.contexts, self.held_out = contexts, held_out

    def predict(self, inputs):
        inputs.sources[self.held_out] = self.contexts[self.held_out]
        ho = self.contexts[self.held_out]
        D = np.stack([np.nan_to_num(ho.lfc[ho.row(t)].astype(np.float64)) for t in inputs.query_targets])
        return Prediction(list(inputs.query_targets), inputs.genes, D)


def test_leakage_canary_label_and_context(frozen):
    root, world, man, ctx, out = frozen
    fold = man["folds"][1]
    inp = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    clean = SafeAnalogV0().predict(inp)
    assert audit_leakage(fold, inp, clean, ctx, man)["total"] == 0
    p = LabelCheater().predict(inp)
    lk = audit_leakage(fold, inp, p, ctx, man)
    assert lk["counts"]["target_label"] == 1 and lk["counts"]["cell"] == 1 and lk["total"] >= 2
    inp2 = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    p2 = ContextSmuggler(ctx, fold["held_out_context"]).predict(inp2)
    lk2 = audit_leakage(fold, inp2, p2, ctx, man)
    assert lk2["counts"]["context"] >= 1 and lk2["counts"]["content_duplicate"] >= 1


def test_leakage_canary_renamed_duplicate_and_extras(frozen):
    root, world, man, ctx, out = frozen
    fold = man["folds"][1]                                          # held-out orion_hct116
    ho = ctx[fold["held_out_context"]]
    dup = replace(ho, context_id="renamed_copy", cell_line="HCT-116 (re-processed)X")
    inp = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    inp.sources["renamed_copy"] = dup                               # different name + group, same cells
    lk = audit_leakage(fold, inp, ZeroPredictor().predict(inp), ctx, man)
    assert lk["counts"]["content_duplicate"] == 1
    inp3 = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    inp3.heldout.extras["lfc"] = ho.lfc                             # perturbed rows through the control door
    assert audit_leakage(fold, inp3, ZeroPredictor().predict(inp3), ctx, man)["counts"]["cell"] == 1
    lk4 = audit_leakage(fold, inp, ZeroPredictor().predict(inp), ctx, man,
                        registry_sha={"orion_hct116": "abc", "renamed_copy": "abc"})
    assert lk4["counts"]["file_duplicate"] == 1


def test_inputs_never_contain_held_out_group(frozen):
    root, world, man, ctx, out = frozen
    for fold in man["folds"]:
        inp = build_fold_inputs(fold, ctx, man, "test", man["genes"])
        g = ctx[fold["held_out_context"]].group
        assert all(cd.group != g for cd in inp.sources.values())
        assert set(inp.heldout.extras) <= {"ctrl_basis", "ctrl_var_cpm", "ctrl_n_cells", "ctrl_total_umi"}
        assert not hasattr(inp.heldout, "lfc") and not hasattr(inp.heldout, "dcpm")


# ------------------------------------------------------------------------------------------------ predictors
def test_safe_sources_and_weights(frozen):
    root, world, man, ctx, out = frozen
    by = {f["fold_id"]: f for f in man["folds"]}
    p1 = SafeAnalogV0().predict(build_fold_inputs(by["F1"], ctx, man, "test", man["genes"]))
    assert p1.info["safe_sources"] == {"HCT116": "orion_hct116", "HEK293T": "orion_hek293t"}
    p2 = SafeAnalogV0().predict(build_fold_inputs(by["F2"], ctx, man, "test", man["genes"]))
    assert p2.info["safe_sources"] == {"K562": "replogle_k562_gw", "HEK293T": "orion_hek293t"}
    assert p2.info["weights"] == {"K562": 3.0, "HEK293T": 1.0}
    p4 = SafeAnalogV0().predict(build_fold_inputs(by["F4"], ctx, man, "test", man["genes"]))
    assert set(p4.info["safe_sources"]) == {"K562", "HCT116", "HEK293T"}
    assert set(p4.info["fidelity"]["source_delta"].values()) == {"pc_shrunk_log2_eps1e-9"}
    for p in (p1, p2, p4):
        assert np.all(np.isfinite(p.lfc)) and np.abs(p.lfc).max() > 0


def test_reference_predictors_basic_scores(frozen):
    root, world, man, ctx, out = frozen
    fold = man["folds"][2]
    inp = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    z = Gt.evaluate_fold(ZeroPredictor().predict(inp), fold, inp, ctx, man, "test")
    assert z["metrics"]["mse_proxy"] == pytest.approx(1.0) and z["metrics"]["pds_like"] == pytest.approx(0.5)
    assert all(z["integrity"].values())
    mo = Gt.evaluate_fold(MeanOfOtherContexts().predict(inp), fold, inp, ctx, man, "test")
    assert mo["metrics"]["centered_cosine"] > 0.3 and mo["metrics"]["pds_like"] > 0.7   # synthetic signal is shared


def test_parity_with_production_functions():
    """Re-implementations equal renderer_pds_topline (read-only import); skipped if it cannot be imported."""
    import sys
    sys.path.insert(0, "/home/user/vcc_mock_rehearsal/scripts")
    rpt = pytest.importorskip("renderer_pds_topline")
    rng = np.random.default_rng(4)
    targets = [f"t{i}" for i in range(30)]
    G = 60
    def srcs():
        r = np.random.default_rng(5)
        return {s: {t: r.normal(size=G) for t in targets if r.random() < 0.8} for s in ("K562", "HCT116", "HEK293T")}
    a, b = donor_svd(srcs(), targets, 4), rpt.donor_svd(srcs(), targets, 4)
    for s in a:
        for t in a[s]:
            assert np.allclose(a[s][t], b[s][t])
    w = {"K562": 0.6, "HCT116": 0.2, "HEK293T": 0.2}
    S = srcs()
    D1, c1 = combine_vote(targets, S, G, w, 0.0)
    D2, c2 = rpt.combine_vote(targets, S, G, w)
    assert np.allclose(D1, D2) and np.array_equal(c1, c2)
    D1, _ = combine_vote(targets, S, G, w, 0.5)
    D2, _ = rpt.combine_vote_agreement_shrink(targets, S, G, w, 0.5)
    assert np.allclose(D1, D2)
    X = rng.normal(size=(30, G))
    assert np.allclose(anti_share(X, 0.75), rpt.anti_share(X, 0.75)[0])


# ---------------------------------------------------------------------------------------------- end to end
class Oracle:
    """TEST-ONLY: reads the synthetic latent truth (a leak by construction, invisible to the auditor) to prove
    that the gates CAN pass."""
    name = "oracle"

    def __init__(self, ctx, ho_id):
        self.ctx, self.ho = ctx, ho_id

    def predict(self, inputs):
        ho = self.ctx[inputs.heldout.context_id]
        D = np.stack([np.nan_to_num(ho.lfc[ho.row(t)].astype(np.float64)) for t in inputs.query_targets])
        return Prediction(list(inputs.query_targets), inputs.genes, D)


def test_end_to_end_decisions(frozen):
    root, world, man, ctx, out = frozen
    safe_self = E.sealed_decision(SafeAnalogV0(), man, ctx)
    assert safe_self["verdict"] == "FAIL"                           # Safe cannot beat itself
    orc = E.sealed_decision(Oracle(ctx, None), man, ctx)
    assert orc["alpha_selection"]["alpha"] is not None
    assert orc["gates_alpha1_info"]["gates"]["centered_cosine"]["pass"]
    assert orc["verdict"] == "PASS"
    cheat = E.sealed_decision(LabelCheater(), man, ctx)
    assert cheat["verdict"] == "FAIL"
    g = cheat.get("gates_at_selected_alpha", {})
    assert cheat["alpha_selection"]["alpha"] is None or not g["gates"]["leakage_zero"]["pass"]


class NaNPredictor:
    name = "nan"

    def predict(self, inputs):
        p = SafeAnalogV0().predict(inputs)
        p.lfc[0, 0] = np.nan
        return p


class WrongAxis:
    name = "axis"

    def predict(self, inputs):
        p = SafeAnalogV0().predict(inputs)
        return Prediction(p.targets[::-1], p.genes, p.lfc[::-1])


def test_integrity_failures_are_caught(frozen):
    root, world, man, ctx, out = frozen
    fold = man["folds"][0]
    inp = build_fold_inputs(fold, ctx, man, "test", man["genes"])
    r = Gt.evaluate_fold(NaNPredictor().predict(inp), fold, inp, ctx, man, "test")
    assert r["nonfinite"] == 1 and not r["integrity"]["nonfinite_zero"]
    r = Gt.evaluate_fold(WrongAxis().predict(inp), fold, inp, ctx, man, "test")
    assert not r["integrity"]["axis_mask_exact"] and r["metrics"] is None


def test_parity_pb_final_with_production():
    """pb_final_norms == neighbors.pb_final with an empty 2-50 kb table (read-only import; skip if unavailable)."""
    import sys
    sys.path.insert(0, "/home/user/vcc_mock_rehearsal/scripts")
    sys.path.insert(0, "/home/user/vcc_mock_rehearsal/src")
    pd = pytest.importorskip("pandas")
    nb = pytest.importorskip("vcc2026.production.neighbors")
    from a4sealed.predictors import pb_final_norms
    rng = np.random.default_rng(11)
    pb, cpm = rng.normal(size=(25, 70)), 2 * rng.normal(size=(25, 70))
    empty = pd.DataFrame({"target": pd.Series(dtype=str), "gene_idx": pd.Series(dtype=int),
                          "band": pd.Series(dtype=str), "gate": pd.Series(dtype=bool)})
    ref, n = nb.pb_final(pb, cpm, [f"t{i}" for i in range(25)], empty)
    assert n == 0 and np.allclose(pb_final_norms(pb, cpm), ref)
