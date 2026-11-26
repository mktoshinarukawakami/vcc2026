"""Fold evaluation, hard gates, alpha selection and the STATE-vs-linear rule (PROTOCOL.md sections 6-8)."""
from __future__ import annotations

import math

import numpy as np

from . import metrics as M
from .common import ALPHAS, genes_sha256, mask_sha256
from .data import Prediction, audit_leakage, to_eval_space_pred, to_eval_space_truth

# (metric, kind, threshold): abs_delta -> cand - safe >= thr ; rel_reduction -> (safe - cand) / safe >= thr
HARD_GATES = [
    ("centered_cosine", "abs_delta", 0.15),
    ("strong_quartile_cosine", "abs_delta", 0.20),
    ("top100_sign", "abs_delta", 0.05),
    ("mse_proxy", "rel_reduction", 0.20),
    ("same_target_retrieval", "abs_delta", -1e-12),   # "not worse" (float tolerance only)
    ("pds_like", "abs_delta", -0.01),                 # "not worse by more than 0.01"
]
INTEGRITY_GATES = ("nonfinite_zero", "axis_mask_exact", "leakage_zero")


def required_folds(n_folds: int) -> int:
    if n_folds < 3:
        raise ValueError(f"sealed evaluation needs >= 3 folds, got {n_folds}")
    return int(math.ceil(0.75 * n_folds))


def rescale_rows(D: np.ndarray, norms: np.ndarray) -> np.ndarray:
    """Row i -> D_i / ||D_i|| * norms_i (full-row L2 norm, as neighbors.pb_final); zero rows stay zero."""
    D = np.asarray(D, dtype=np.float64)
    n = np.linalg.norm(D, axis=1)
    out = np.zeros_like(D)
    ok = n > 1e-12
    out[ok] = D[ok] / n[ok, None] * np.asarray(norms, float)[ok, None]
    return out


def blend(D_safe: np.ndarray, D_new: np.ndarray, alpha: float) -> np.ndarray:
    """D = (1-alpha) D_safe + alpha D_new', D_new' = D_new rescaled per row to ||D_safe_i||; the result is
    renormalised per row to ||D_safe_i|| (pb_final overwrites PB row norms). alpha=0 -> D_safe exactly."""
    ns = np.linalg.norm(np.asarray(D_safe, float), axis=1)
    if alpha == 0.0:
        return np.asarray(D_safe, dtype=np.float64).copy()
    Dn = rescale_rows(D_new, ns)
    B = (1.0 - alpha) * np.asarray(D_safe, float) + alpha * Dn
    return rescale_rows(B, ns)


def evaluate_fold(pred: Prediction, fold: dict, inputs, contexts: dict, manifest: dict, split: str,
                  ref_norms: np.ndarray | None = None, registry_sha: dict | None = None, audit_inputs=None) -> dict:
    """Integrity checks on the RAW prediction, then metrics on the amplitude-ruled, rendered prediction.
    ref_norms (Safe-analog row norms) -> amp_mode 'ref' (gate mode); None -> the predictor's own norms."""
    genes = np.asarray(manifest["genes"]).astype(str)
    gene_mask = np.zeros(len(genes), dtype=bool)
    gene_mask[np.asarray(manifest["gene_mask"]["indices"], dtype=np.int64)] = True
    targets = list(fold["eval_targets"][split])
    nonfinite = M.nonfinite_count(pred.lfc)
    ax = M.axis_mask_exact(pred.genes, genes, pred.targets, targets, np.shape(pred.lfc),
                           mask_sha256(gene_mask), manifest["gene_mask"]["sha256"])
    ax["genes_sha_equal"] = genes_sha256(genes) == manifest.get("genes_sha256", genes_sha256(genes))
    ax["exact"] = ax["exact"] and ax["genes_sha_equal"]
    leak = audit_leakage(fold, audit_inputs if audit_inputs is not None else inputs, pred, contexts, manifest,
                         registry_sha)
    out = {"fold_id": fold["fold_id"], "split": split, "nonfinite": nonfinite, "axis_mask": ax, "leakage": leak,
           "integrity": {"nonfinite_zero": nonfinite == 0, "axis_mask_exact": bool(ax["exact"]),
                         "leakage_zero": leak["total"] == 0}}
    if not ax["exact"]:
        out["metrics"] = None
        return out
    D = np.nan_to_num(np.asarray(pred.lfc, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    if ref_norms is not None:
        D = rescale_rows(D, ref_norms)
    ho = contexts[fold["held_out_context"]]
    Pe = to_eval_space_pred(D, inputs.heldout.ctrl_cpm)
    Te = to_eval_space_truth(ho, targets)
    feat, panel = M.build_feature_masks(gene_mask, genes, targets)
    feat &= np.isfinite(Te)
    Te = np.nan_to_num(Te, nan=0.0)
    out["metrics"] = M.all_metrics(Pe, Te, feat, panel)
    return out


def _delta(kind: str, cand: float, safe: float) -> float:
    if kind == "abs_delta":
        return cand - safe
    if kind == "rel_reduction":
        return (safe - cand) / safe if safe > 0 else -np.inf
    raise ValueError(kind)


def evaluate_gates(cand: dict, safe: dict) -> dict:
    """cand / safe: {fold_id: evaluate_fold(...) result} on the SAME split and evaluation targets.
    A statistical gate passes if it holds in >= ceil(0.75 n_folds) folds; integrity gates in ALL folds."""
    folds = sorted(cand)
    if sorted(safe) != folds:
        raise ValueError("candidate and Safe-analog fold sets differ")
    req = required_folds(len(folds))
    rows, gate_pass = {}, {}
    for f in folds:
        if cand[f]["fold_id"] != f or [cand[f]["split"]] != [safe[f]["split"]]:
            raise ValueError(f"fold/split mismatch at {f}")
        cm, sm = cand[f]["metrics"], safe[f]["metrics"]
        r = {}
        for name, kind, thr in HARD_GATES:
            if cm is None or sm is None or not np.isfinite(cm[name]) or not np.isfinite(sm[name]):
                r[name] = {"delta": None, "pass": False}
                continue
            d = _delta(kind, cm[name], sm[name])
            r[name] = {"cand": cm[name], "safe": sm[name], "delta": d, "pass": bool(d >= thr)}
        for g in INTEGRITY_GATES:
            r[g] = {"pass": bool(cand[f]["integrity"][g])}
        r["all_statistical_pass"] = all(r[n]["pass"] for n, _, _ in HARD_GATES)
        rows[f] = r
    for name, _, thr in HARD_GATES:
        k = sum(rows[f][name]["pass"] for f in folds)
        gate_pass[name] = {"folds_passed": k, "required": req, "threshold": thr, "pass": k >= req}
    for g in INTEGRITY_GATES:
        k = sum(rows[f][g]["pass"] for f in folds)
        gate_pass[g] = {"folds_passed": k, "required": len(folds), "pass": k == len(folds)}
    joint = sum(rows[f]["all_statistical_pass"] for f in folds)
    verdict = all(v["pass"] for v in gate_pass.values())
    return {"per_fold": rows, "gates": gate_pass, "joint_folds_all_statistical": joint, "required_folds": req,
            "verdict": "PASS" if verdict else "FAIL"}


def select_alpha(val_cand_by_alpha: dict, val_safe: dict, alphas=ALPHAS) -> dict:
    """Pre-declared alpha rule (VAL split only, all folds, one alpha for all contexts):
      eligible(alpha): integrity in every fold; PDS-like delta >= -0.01 in >= ceil(0.75 n) folds;
                       median-over-folds delta of centered cosine >= 0 and of strong-quartile cosine >= 0;
                       median-over-folds MSE relative reduction > 0.
      objective: median-over-folds MSE relative reduction (max).
      tie (within 0.005 of the best objective): larger median d centered cosine, then larger median d strong
      quartile, then larger median d PDS-like, then the SMALLER alpha.
      No eligible alpha -> alpha = None (Safe retained; the PB route stops)."""
    table = []
    for a in alphas:
        res = val_cand_by_alpha[a]
        folds = sorted(res)
        req = required_folds(len(folds))
        integ = all(all(res[f]["integrity"].values()) for f in folds)
        ok_m = all(res[f]["metrics"] is not None and val_safe[f]["metrics"] is not None for f in folds)
        if not ok_m:
            table.append({"alpha": a, "eligible": False, "reason": "metrics missing"})
            continue
        d = {k: np.array([_delta(kind, res[f]["metrics"][k], val_safe[f]["metrics"][k]) for f in folds])
             for k, kind in (("mse_proxy", "rel_reduction"), ("centered_cosine", "abs_delta"),
                             ("strong_quartile_cosine", "abs_delta"), ("pds_like", "abs_delta"))}
        med = {k: float(np.median(v)) for k, v in d.items()}
        pds_ok = int((d["pds_like"] >= -0.01).sum()) >= req
        elig = (integ and pds_ok and med["centered_cosine"] >= 0 and med["strong_quartile_cosine"] >= 0
                and med["mse_proxy"] > 0)
        table.append({"alpha": a, "eligible": bool(elig), "integrity": integ, "pds_guard_ok": pds_ok,
                      "median_mse_rel_reduction": med["mse_proxy"],
                      "median_d_centered_cosine": med["centered_cosine"],
                      "median_d_strong_quartile": med["strong_quartile_cosine"],
                      "median_d_pds_like": med["pds_like"]})
    el = [r for r in table if r["eligible"]]
    if not el:
        return {"alpha": None, "table": table, "reason": "no eligible alpha"}
    best = max(r["median_mse_rel_reduction"] for r in el)
    near = [r for r in el if r["median_mse_rel_reduction"] >= best - 0.005]
    near.sort(key=lambda r: (-r["median_d_centered_cosine"], -r["median_d_strong_quartile"],
                             -r["median_d_pds_like"], r["alpha"]))
    return {"alpha": near[0]["alpha"], "table": table, "reason": "selected"}


def compare_state_vs_linear(state_test: dict, linear_test: dict, state_gates: dict, resources_fit: bool,
                            redteam_critical: int, linear_gates: dict | None = None) -> dict:
    """Brief rule: STATE only if all hard gates PASS AND median-over-folds MSE proxy >= 10 % better than linear
    AND median-over-folds centered cosine >= +0.05 over linear AND resources fit AND Red Team critical = 0."""
    folds = sorted(state_test)
    if sorted(linear_test) != folds:
        raise ValueError("fold sets differ")
    rel = np.median([(linear_test[f]["metrics"]["mse_proxy"] - state_test[f]["metrics"]["mse_proxy"])
                     / linear_test[f]["metrics"]["mse_proxy"] for f in folds])
    dcc = np.median([state_test[f]["metrics"]["centered_cosine"] - linear_test[f]["metrics"]["centered_cosine"]
                     for f in folds])
    cond = {"state_gates_pass": state_gates["verdict"] == "PASS", "mse_10pct_better": bool(rel >= 0.10),
            "centered_cosine_plus_0p05": bool(dcc >= 0.05), "resources_fit": bool(resources_fit),
            "redteam_critical_zero": redteam_critical == 0}
    choice = "STATE" if all(cond.values()) else "linear"
    chosen_gates = state_gates if choice == "STATE" else linear_gates
    route = "PROCEED" if (chosen_gates is not None and chosen_gates["verdict"] == "PASS") else "STOP"
    return {"median_mse_rel_improvement": float(rel), "median_d_centered_cosine": float(dcc), "conditions": cond,
            "choice": choice, "route": route}
