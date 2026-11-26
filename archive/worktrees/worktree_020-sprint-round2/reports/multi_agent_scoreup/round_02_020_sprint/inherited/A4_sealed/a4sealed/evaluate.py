"""Sealed-evaluation runner (PROTOCOL.md section 8). Use only after split_manifest.json is frozen."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .common import ALPHAS, sha256_bytes, sha256_file
from .data import build_fold_inputs, load_context_npz
from .gates import blend, evaluate_fold, evaluate_gates, select_alpha
from .predictors import SafeAnalogV0
from .data import Prediction


def load_manifest(path) -> dict:
    """Verify split_manifest.json against its frozen .sha256 before use."""
    p = Path(path)
    data = p.read_bytes()
    want = Path(str(p) + ".sha256").read_text().split()[0]
    if sha256_bytes(data) != want:
        raise RuntimeError(f"{p}: SHA-256 does not match the frozen value -- manifest changed after freezing")
    return json.loads(data)


def load_contexts(manifest: dict) -> dict:
    out = {}
    for c in manifest["inputs"]["contexts"]:
        if sha256_file(c["npz"]) != c["npz_sha256"]:
            raise RuntimeError(f"{c['context_id']}: npz changed since the manifest was frozen")
        out[c["context_id"]] = load_context_npz(c["npz"], c["context_id"], c["cell_line"], c["dataset_id"],
                                                manifest["genes"], input_sha256=c["npz_sha256"])
    return out


def run_split(candidate, manifest: dict, contexts: dict, split: str, alphas=ALPHAS) -> dict:
    """Returns {'safe': {fold: res}, 'cand': {alpha: {fold: res}}, 'cand_own_amp': {fold: res}}.
    Candidate rows are evaluated as blends with the Safe-analog under the reference amplitude rule."""
    reg_sha = {c["context_id"]: c["npz_sha256"] for c in manifest["inputs"]["contexts"]}
    safe_res, cand_res, own_res = {}, {a: {} for a in alphas}, {}
    for fold in manifest["folds"]:
        f = fold["fold_id"]
        inputs = build_fold_inputs(fold, contexts, manifest, split, manifest["genes"])
        ps = SafeAnalogV0().predict(inputs)
        ref = np.linalg.norm(ps.lfc, axis=1)
        safe_res[f] = evaluate_fold(ps, fold, inputs, contexts, manifest, split, ref, reg_sha)
        ci = build_fold_inputs(fold, contexts, manifest, split, manifest["genes"])   # candidate's own copy
        pc = candidate.predict(ci)
        own_res[f] = evaluate_fold(pc, fold, inputs, contexts, manifest, split, None, reg_sha, audit_inputs=ci)
        for a in alphas:
            ok = np.shape(pc.lfc) == np.shape(ps.lfc) and np.all(np.isfinite(pc.lfc))
            pb = Prediction(pc.targets, pc.genes, blend(ps.lfc, pc.lfc, a) if ok else pc.lfc, pc.label_pairs_used)
            cand_res[a][f] = evaluate_fold(pb, fold, inputs, contexts, manifest, split, ref, reg_sha, audit_inputs=ci)
    return {"safe": safe_res, "cand": cand_res, "cand_own_amp": own_res}


def sealed_decision(candidate, manifest: dict, contexts: dict) -> dict:
    """alpha on VAL (pre-declared rule), then hard gates on TEST at that alpha (and, for information, alpha=1)."""
    val = run_split(candidate, manifest, contexts, "val")
    sel = select_alpha(val["cand"], val["safe"])
    test = run_split(candidate, manifest, contexts, "test")
    out = {"alpha_selection": sel, "gates_alpha1_info": evaluate_gates(test["cand"][1.0], test["safe"])}
    out["gates_at_selected_alpha"] = (evaluate_gates(test["cand"][sel["alpha"]], test["safe"])
                                      if sel["alpha"] is not None else {"verdict": "FAIL", "reason": "no alpha"})
    out["verdict"] = out["gates_at_selected_alpha"]["verdict"]
    return out
