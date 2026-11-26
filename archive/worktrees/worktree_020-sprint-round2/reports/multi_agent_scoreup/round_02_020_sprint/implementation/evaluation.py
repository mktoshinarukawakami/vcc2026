"""Fixed inherited scale-optimal proxy; actual mask/integrity and diagnostics."""
from __future__ import annotations

import math

import numpy as np
from scipy.stats import rankdata

from . import metrics as M
from .common import array_sha

HARD_GATES = (("centered_cosine", "delta", 0.15), ("strong_quartile_cosine", "delta", 0.20),
              ("top100_sign", "delta", 0.05), ("mse_proxy", "relative", 0.20),
              ("same_target_retrieval", "delta", -1e-12), ("pds_like", "delta", -0.01))


def correlation(x, y, ranks=False):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return {"value": None, "status": "NA", "reason": "too few or constant values", "n": len(x)}
    if ranks:
        x, y = rankdata(x), rankdata(y)
    return {"value": float(np.corrcoef(x, y)[0, 1]), "status": "PASS", "n": len(x)}


def clean_json(value):
    if isinstance(value, dict):
        return {k: clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(v) for v in value]
    if isinstance(value, (np.integer, np.bool_)):
        return value.item()
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def evaluate(P, T, genes, targets, pred_mask, required_mask, n_cells, n_sources, leakage_status="UNKNOWN",
             fixed_scale=1.0):
    P, T = np.asarray(P, float), np.asarray(T, float)
    pm, gm = np.asarray(pred_mask), np.asarray(required_mask)
    shape_ok = P.shape == T.shape == (len(targets), len(genes))
    mask_ok = pm.dtype == gm.dtype == np.bool_ and pm.shape == gm.shape == (len(genes),) and np.array_equal(pm, gm)
    masks = {"actual_prediction_sha256": array_sha(pm), "required_sha256": array_sha(gm), "exact": mask_ok}
    nf_pred, nf_truth = M.nonfinite_count(P), M.nonfinite_count(T)
    integrity = {"nonfinite_zero": nf_pred == nf_truth == 0, "axis_mask_exact": shape_ok and mask_ok,
                 "leakage_zero": leakage_status == "PASS"}
    out = {"integrity": integrity, "actual_mask": masks, "nonfinite_prediction": nf_pred,
           "nonfinite_truth": nf_truth, "leakage_status": leakage_status, "metrics": None}
    if not all(integrity.values()) or len(targets) < 2 or not gm.any():
        out["status"] = "INVALID_OR_BLOCKED"
        return out
    nc, ns = np.asarray(n_cells), np.asarray(n_sources)
    if nc.shape != (len(targets),) or ns.shape != nc.shape or not np.all(np.isfinite(nc)) or np.any(nc < 0) or np.any(ns < 0):
        out["status"] = "INVALID_COUNTS"
        out["integrity"]["axis_mask_exact"] = False
        return out
    feat, panel = M.build_feature_masks(gm, genes, targets)
    if not panel.any():
        out["status"] = "NA_EMPTY_RETRIEVAL_PANEL"
        return out
    met = M.all_metrics(P, T, feat, panel)
    pn = np.linalg.norm(np.where(feat, P, 0), axis=1)
    tn = np.linalg.norm(np.where(feat, T, 0), axis=1)
    cc = M.centered_cosine(P, T, feat)
    error = np.square(np.where(feat, P-T, 0)).sum(axis=1)
    logn = np.log1p(nc)
    met["mse_proxy_inner_fixed_scale"] = M.mse_proxy(P * fixed_scale, T, feat, "unit")["mse"]
    met["norm_correlation"] = {"pearson": correlation(pn, tn), "spearman": correlation(pn, tn, True)}
    met["cell_count_confounding"] = {k: correlation(logn, v, True) for k, v in
                                     (("true_norm", tn), ("prediction_norm", pn), ("row_squared_error", error), ("centered_cosine", cc))}
    met["cell_count_strata"] = {f"{lo}:{hi}": {"n": int(((nc >= lo) & (nc < hi)).sum()),
                                "centered_cosine_median": float(np.median(cc[(nc >= lo) & (nc < hi)]))
                                if ((nc >= lo) & (nc < hi)).any() else None}
                               for lo, hi in ((0, 25), (25, 50), (50, 100), (100, 10**12))}
    met["coverage"] = {"measured_genes": int(gm.sum()), "axis_genes": len(genes),
                       "measured_fraction": float(gm.mean()), "zero_source_targets": int((ns == 0).sum()),
                       "source_count_min": int(ns.min()), "source_count_max": int(ns.max()),
                       "sign_valid_targets": int(np.isfinite(M.topk_sign_agreement(P, T, feat)).sum()),
                       "retrieval_panel_genes": int(panel.sum())}
    out.update(status="SYNTHETIC_PROXY_EVALUATED", metrics=clean_json(met), targets_sha256=array_sha(np.asarray(targets, str)),
               axis_sha256=array_sha(np.asarray(genes, str)))
    return out


def gates(candidate, safe):
    if set(candidate) != set(safe) or len(candidate) not in (3, 4):
        raise ValueError("same three/four folds required")
    req = math.ceil(0.75 * len(candidate))
    rows = {}
    for f in sorted(candidate):
        c, s = candidate[f], safe[f]
        integrity = all(c["integrity"].values()) and all(s["integrity"].values())
        if c.get("targets_sha256") != s.get("targets_sha256") or c.get("axis_sha256") != s.get("axis_sha256") or c["actual_mask"] != s["actual_mask"]:
            integrity = False
        row = {"both_integrity_pass": integrity}
        for name, mode, threshold in HARD_GATES:
            cv = (c["metrics"] or {}).get(name)
            sv = (s["metrics"] or {}).get(name)
            delta = None
            if isinstance(cv, (int, float)) and isinstance(sv, (int, float)) and np.isfinite(cv) and np.isfinite(sv):
                delta = cv-sv if mode == "delta" else (sv-cv)/sv if sv > 0 else None
            row[name] = {"delta": delta, "pass": delta is not None and delta >= threshold}
        row["joint_statistical_pass"] = all(row[k]["pass"] for k, _, _ in HARD_GATES)
        rows[f] = row
    counts = {k: sum(r[k]["pass"] for r in rows.values()) for k, _, _ in HARD_GATES}
    integ = all(r["both_integrity_pass"] for r in rows.values())
    inherited = integ and all(n >= req for n in counts.values())
    joint = sum(r["joint_statistical_pass"] for r in rows.values())
    return {"inherited_per_gate_decision": "PASS" if inherited else "FAIL", "required_folds": req,
            "counts_per_gate": counts, "joint_folds": joint, "joint_conservative_proposal": "PASS" if integ and joint >= req else "FAIL",
            "joint_policy_approval": "NOT_ADOPTED_PROPOSAL", "all_safe_and_candidate_integrity": integ,
            "decision": "HOLD_PROTOCOL" if inherited and joint < req else "PASS" if inherited else "FAIL",
            "per_fold": rows, "claim_scope": "synthetic fixed Safe ANALOG proxy only"}
