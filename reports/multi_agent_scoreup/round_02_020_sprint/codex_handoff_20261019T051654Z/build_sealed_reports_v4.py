#!/usr/bin/env python3
"""Stage sealed reports from completed persisted outputs; stdlib only, no evaluation.

The source tree is read-only. The requested output directory MUST NOT exist.
Every invocation writes an exclusive, uniquely named worklog beside this script.
No project module is imported, and no prediction, refit, source NPZ read or metric
computation is performed. Only stored-number differences are calculated.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
DEFAULT_SOURCE = Path("/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint")
EXPECTED_SPLIT = "22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60"
EXPECTED_SELECTION = "ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4"
EXPECTED_GRID = "63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576"
NOT_BEFORE = "2026-10-19T05:32:49+00:00"
CANDIDATES = ("best", "mean_of_other_contexts", "zero", "ridge_stack", "tensor", "rrr", "mean")
FOLDS = ("F1", "F2", "F3", "F4")
METRICS = ("centered_cosine", "strong_quartile_cosine", "top100_sign", "mse_proxy", "same_target_retrieval", "pds_like")
THRESHOLDS = dict(zip(METRICS, (0.15, 0.20, 0.05, 0.20, -1e-12, -0.01)))
INTEGRITY = ("nonfinite_zero", "axis_mask_exact", "leakage_zero")
ALPHAS = (0.25, 0.5, 0.75, 1.0)
READS: list[dict] = []
WRITES: list[str] = []


class ReportFailure(Exception):
    def __init__(self, code: str, **context):
        super().__init__(code)
        self.code, self.context = code, context


def require(condition, code, **context):
    if not condition:
        raise ReportFailure(code, **context)


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()


def read_bytes(path):
    require(path.is_file(), "MISSING_SOURCE_FILE", path=str(path))
    data = path.read_bytes()
    READS.append({"path": str(path), "bytes": len(data), "sha256": sha_bytes(data)})
    return data


def reject_constant(value):
    raise ReportFailure("NONFINITE_JSON_LITERAL", literal=value)


def load_json(path, expected=None):
    raw = read_bytes(path)
    if expected:
        require(sha_bytes(raw) == expected, "EXPECTED_HASH_MISMATCH", path=str(path), expected=expected, actual=sha_bytes(raw))
    try:
        obj = json.loads(raw, parse_constant=reject_constant)
    except json.JSONDecodeError as exc:
        raise ReportFailure("INVALID_JSON", path=str(path), line=exc.lineno, column=exc.colno) from exc
    require(isinstance(obj, dict), "JSON_ROOT_NOT_OBJECT", path=str(path))
    return obj


def check_sha(path, expected):
    actual = sha_bytes(read_bytes(path))
    require(actual == expected, "SOURCE_CODE_OR_DATA_HASH_MISMATCH", path=str(path), expected=expected, actual=actual)
    return actual


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def equal_number(actual, expected):
    return finite(actual) and finite(expected) and math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-12)


def check_gate(gate, location):
    """Portable structural/consistency checks on persisted gate records."""
    require(isinstance(gate, dict), "GATE_NOT_OBJECT", location=location)
    require(set(gate.get("per_fold", {})) == set(FOLDS), "GATE_FOLD_SET_MISMATCH", location=location)
    require(gate.get("required_folds") == 3, "GATE_REQUIRED_FOLDS_MISMATCH", location=location)
    require(set(gate.get("gates", {})) == set(METRICS + INTEGRITY), "GATE_NAME_SET_MISMATCH", location=location)
    for f in FOLDS:
        row = gate["per_fold"][f]
        for name in METRICS:
            cell = row.get(name, {})
            require(type(cell.get("pass")) is bool, "GATE_PASS_NOT_BOOLEAN", location=location, fold=f, metric=name)
            if cell.get("delta") is None:
                require(cell["pass"] is False and "cand" not in cell and "safe" not in cell,
                        "MISSING_METRIC_GATE_INCONSISTENT", location=location, fold=f, metric=name)
                continue
            require(all(finite(cell.get(k)) for k in ("cand", "safe", "delta")),
                    "NONFINITE_OR_MISSING_GATE_VALUE", location=location, fold=f, metric=name)
            expected_delta = ((cell["safe"] - cell["cand"]) / cell["safe"] if name == "mse_proxy" and cell["safe"] > 0
                              else cell["cand"] - cell["safe"] if name != "mse_proxy" else None)
            require(equal_number(cell["delta"], expected_delta), "GATE_DELTA_INCONSISTENT", location=location, fold=f, metric=name)
            require(cell["pass"] == (cell["delta"] >= THRESHOLDS[name]), "GATE_PASS_INCONSISTENT", location=location, fold=f, metric=name)
        for name in INTEGRITY:
            require(type(row.get(name, {}).get("pass")) is bool, "INTEGRITY_NOT_BOOLEAN", location=location, fold=f, metric=name)
        require(row.get("all_statistical_pass") == all(row[n]["pass"] for n in METRICS),
                "JOINT_FOLD_FLAG_INCONSISTENT", location=location, fold=f)
    for name in METRICS + INTEGRITY:
        summary = gate["gates"][name]
        required = 3 if name in METRICS else 4
        count = sum(gate["per_fold"][f][name]["pass"] for f in FOLDS)
        require(summary.get("required") == required and summary.get("folds_passed") == count
                and summary.get("pass") == (count >= required), "GATE_SUMMARY_INCONSISTENT", location=location, metric=name)
        if name in METRICS:
            require(equal_number(summary.get("threshold"), THRESHOLDS[name]), "GATE_THRESHOLD_MISMATCH", location=location, metric=name)
    joint = sum(gate["per_fold"][f]["all_statistical_pass"] for f in FOLDS)
    require(gate.get("joint_folds_all_statistical") == joint, "JOINT_FOLD_COUNT_INCONSISTENT", location=location)
    expected_verdict = "PASS" if all(gate["gates"][n]["pass"] for n in METRICS + INTEGRITY) else "FAIL"
    require(gate.get("verdict") == expected_verdict, "GATE_VERDICT_INCONSISTENT", location=location)


def validate_decision(name, data, selection, a4_hashes):
    require(data.get("candidate") == name, "CANDIDATE_NAME_MISMATCH", candidate=name)
    require(data.get("manifest_sha256") == EXPECTED_SPLIT, "DECISION_MANIFEST_HASH_MISMATCH", candidate=name)
    require(data.get("code_sha256") == selection["code_sha256"], "DECISION_A2_CODE_HASH_MISMATCH", candidate=name)
    require(data.get("a4_code_sha256") == a4_hashes, "DECISION_A4_CODE_HASH_MISMATCH", candidate=name)
    require(finite(data.get("runtime_s")) and data["runtime_s"] >= 0, "INVALID_RUNTIME", candidate=name)
    result = data.get("result", {})
    alpha_record = result.get("alpha_selection", {})
    alpha = alpha_record.get("alpha")
    require(alpha is None or alpha in ALPHAS, "INVALID_SELECTED_ALPHA", candidate=name)
    table = alpha_record.get("table", [])
    require(isinstance(table, list) and len(table) == 4 and {r.get("alpha") for r in table} == set(ALPHAS),
            "ALPHA_TABLE_SET_MISMATCH", candidate=name)
    for row in table:
        require(type(row.get("eligible")) is bool, "ALPHA_ELIGIBILITY_NOT_BOOLEAN", candidate=name, alpha=row.get("alpha"))
        for key, value in row.items():
            require(not isinstance(value, float) or math.isfinite(value), "NONFINITE_ALPHA_TABLE_VALUE", candidate=name, key=key)
    eligible = [row for row in table if row["eligible"]]
    require((alpha is None) == (not eligible), "ALPHA_NONE_ELIGIBILITY_INCONSISTENT", candidate=name)
    if alpha is not None:
        require(any(row["alpha"] == alpha for row in eligible), "SELECTED_ALPHA_NOT_ELIGIBLE", candidate=name)
        check_gate(result.get("gates_at_selected_alpha"), f"{name}/selected_alpha")
    else:
        g = result.get("gates_at_selected_alpha", {})
        require(g.get("verdict") == "FAIL" and g.get("reason") == "no alpha" and "per_fold" not in g,
                "NO_ALPHA_GATE_INCONSISTENT", candidate=name)
    check_gate(result.get("gates_alpha1_info"), f"{name}/alpha1_information_only")
    require(result.get("verdict") == result["gates_at_selected_alpha"]["verdict"], "DECISION_VERDICT_INCONSISTENT", candidate=name)
    if name not in ("zero", "mean_of_other_contexts"):
        require(data.get("fit_identical_val_vs_test") == dict.fromkeys(FOLDS, True),
                "FIT_CHANGED_VAL_VS_TEST", candidate=name)


def metric_cells(gate):
    return {f: {m: gate["per_fold"][f][m].get("cand") for m in METRICS} for f in FOLDS}


def differences(gate, pure_baselines):
    out = {}
    for f in FOLDS:
        out[f] = {}
        for m in METRICS:
            cell = gate["per_fold"][f][m]
            value = cell.get("cand")
            refs = {"safe_analog_v0": cell.get("safe"), "zero": pure_baselines["zero"][f][m],
                    "mean_of_other_contexts": pure_baselines["mean_of_other_contexts"][f][m]}
            out[f][m] = {"value": value, "status": "VERIFIED_STORED" if value is not None else "NOT_AVAILABLE",
                          "baselines": {n: {"value": v, "candidate_minus_baseline": value - v if value is not None and v is not None else None}
                                        for n, v in refs.items()}}
    return out


def integrity_summary(gate):
    return {f: {"nonfinite_zero": gate["per_fold"][f]["nonfinite_zero"]["pass"],
                "nonfinite_count": 0 if gate["per_fold"][f]["nonfinite_zero"]["pass"] else "UNKNOWN",
                "nonfinite_count_basis": "inferred from persisted nonfinite_zero boolean; raw count not retained",
                "axis_mask_exact": gate["per_fold"][f]["axis_mask_exact"]["pass"],
                "detected_leakage_zero": gate["per_fold"][f]["leakage_zero"]["pass"],
                "guide_leakage": "NOT_CHECKED",
                "raw_axis_and_leakage_details": "NOT_PERSISTED"} for f in FOLDS}


def number(value):
    return "NOT_AVAILABLE" if value is None else format(value, ".10g")


def gate_markdown(gate, title):
    lines = [f"### {title}", "", f"VERIFIED persisted verdict: **{gate['verdict']}**.", "",
             "| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |", "|---|---|---|---|---|---|---|"]
    for name in METRICS + INTEGRITY:
        cells = []
        for f in FOLDS:
            cell = gate["per_fold"][f][name]
            flag = "PASS" if cell["pass"] else "FAIL"
            cells.append(f"{number(cell.get('delta'))}; {flag}" if name in METRICS else flag)
        s = gate["gates"][name]
        threshold = f" ≥ {number(s['threshold'])}" if name in METRICS else " (all folds)"
        lines.append(f"| {name}{threshold} | " + " | ".join(cells) + f" | {s['folds_passed']} / {s['required']} | {'PASS' if s['pass'] else 'FAIL'} |")
    lines.extend(["", f"Joint statistical passes: {gate['joint_folds_all_statistical']}/4 (diagnostic). "
                  "Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.", ""])
    return lines


def metrics_markdown(values):
    lines = ["Differences are candidate − baseline; negative MSE is better. Values are stored metrics, "
             "and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.", "",
             "| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |",
             "|---|---|---|---|---|---|---|---|---|"]
    for f in FOLDS:
        for m in METRICS:
            cell = values[f][m]
            row = [f, m, number(cell["value"])]
            for name in ("safe_analog_v0", "zero", "mean_of_other_contexts"):
                b = cell["baselines"][name]
                row += [number(b["value"]), number(b["candidate_minus_baseline"])]
            lines.append("| " + " | ".join(row) + " |")
    return lines + [""]


def render_markdown(report):
    lines = ["# Track A A2 sealed results", "", "Track A結果は **guide定義未決のため暫定**。"
             "Track B stopped at data admissibility; these results do not resolve its STOP_RECORD or authorize a submission.", "",
             f"VERIFIED best candidate verdict: **{report['decisions']['best']['source']['result']['verdict']}**. "
             f"STATE: **NOT_EVALUATED**. Guide leakage: **NOT_CHECKED**.", "", report["route_statement"], "",
             "This report formats persisted A4 output only. No predictions, new metrics, model refits, "
             "or source NPZ reads were performed. All TEST metric values are VERIFIED as stored in the hashed source files; "
             "their external validity remains provisional.", "", "## Frozen identities and provenance", "",
             f"- Split SHA-256: `{EXPECTED_SPLIT}`", f"- Selection SHA-256: `{EXPECTED_SELECTION}`",
             f"- grid_v1a SHA-256: `{EXPECTED_GRID}`", f"- Gene axis SHA-256: `{report['manifest_summary']['genes_sha256']}`",
             f"- Gene mask SHA-256: `{report['manifest_summary']['gene_mask_sha256']}`; n={report['manifest_summary']['gene_mask_n']}",
             "- All frozen A2/A4 code hashes and all 12 inner-selection file hashes were rechecked. "
             "Source NPZ hashes below are frozen declarations and were not rehashed in this formatting step.", "",
             "VERIFIED documented grid history: split frozen 07:46:07 JST; grid_v1a mtime 07:57:40 JST; "
             "first documented inner metric smoke completed 08:21:53 JST on 2026-10-19. A3 recommended training-label "
             "KD gating for weak HEK293T R3. grid_v1a = grid_v1 × kd_gate {null, −0.5}, 332 configurations; "
             "features remain ungated. UNVERIFIED: absolute historical absence of any earlier real-data metric. "
             "See included static audit provenance.", "", "## Fold and nested-selection identities", "",
             "| Fold | Held-out context | VAL targets | TEST targets | Frozen family | Frozen configuration |",
             "|---|---|---|---|---|---|"]
    for fold in report["manifest_summary"]["folds"]:
        f = fold["fold_id"]; winner = report["selection"]["folds"][f]["winner"]
        lines.append(f"| {f} | {fold['held_out_context']} | {fold['n_eval']['val']} | {fold['n_eval']['test']} | {winner['family']} | {winner['config_id']} |")
    lines += ["", "Inner winners are selections within input contexts, not sealed TEST metric summaries. "
              "The candidate named best uses its frozen per-fold family/configuration. No production winner is admitted here.", "",
              "## Candidate overview", "", "| Candidate | Selected VAL alpha | Selected verdict | Alpha=1 informational verdict | Runtime seconds |",
              "|---|---|---|---|---|"]
    for name in CANDIDATES:
        d = report["decisions"][name]; s = d["source"]; r = s["result"]
        lines.append(f"| {name} | {number(r['alpha_selection']['alpha']) if r['alpha_selection']['alpha'] is not None else 'None — primary TEST NOT_APPLICABLE'} | {r['verdict']} | {r['gates_alpha1_info']['verdict']} | {number(s['runtime_s'])} |")
    for name in CANDIDATES:
        d = report["decisions"][name]; r = d["source"]["result"]
        lines += ["", f"## {name}", "", "VAL alpha table (stored predeclared selection rule):", "",
                  "| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for row in sorted(r["alpha_selection"]["table"], key=lambda x: x["alpha"]):
            vals = [number(row["alpha"]), str(row["eligible"])]
            vals += [number(row.get(k)) for k in ("median_mse_rel_reduction", "median_d_centered_cosine", "median_d_strong_quartile", "median_d_pds_like")]
            vals += [str(row.get("pds_guard_ok", "NOT_PERSISTED")), str(row.get("integrity", "NOT_PERSISTED")), str(row.get("reason", ""))]
            lines.append("| " + " | ".join(vals) + " |")
        lines += ["", f"Alpha selection reason: {r['alpha_selection'].get('reason', 'UNKNOWN')}. "
                  "One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.", ""]
        if r["alpha_selection"]["alpha"] is None:
            lines += ["### Primary TEST at selected alpha", "", "**NOT_APPLICABLE: no eligible VAL alpha.** "
                      "Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.", ""]
        else:
            lines += gate_markdown(r["gates_at_selected_alpha"], f"Primary TEST at selected alpha {r['alpha_selection']['alpha']}")
            lines += metrics_markdown(d["primary_test"]["metrics_and_differences"])
        lines += gate_markdown(r["gates_alpha1_info"], "Alpha=1 TEST — information only")
        lines += metrics_markdown(d["alpha1_information_only"]["metrics_and_differences"])
        lines += ["### Integrity detail", "", "Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. "
                  "A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. "
                  "Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.", "",
                  "| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |",
                  "|---|---|---|---|---|---|"]
        for mode in ("primary_test", "alpha1_information_only"):
            if d[mode]["status"] == "NOT_APPLICABLE":
                continue
            for f, integ in d[mode]["integrity"].items():
                lines.append(f"| {mode} | {f} | {integ['nonfinite_count']} | {integ['axis_mask_exact']} | {integ['detected_leakage_zero']} | NOT_CHECKED |")
        lines += ["", "Fit fingerprints identical VAL vs TEST: `" + json.dumps(d["source"].get("fit_identical_val_vs_test"), sort_keys=True) + "` (null for untrained references).", ""]
    lines += ["## Caveats and metric semantics", ""]
    lines += [f"- {text}" for text in report["caveats"]]
    lines += ["", "Centered cosine and sign center across targets per gene and take target medians. "
              "Strong quartile is ceil(N/4) largest true raw response norms. MSE is the ratio of summed squared errors "
              "to true energy with one nonnegative optimal amplitude per fold. Same-target retrieval is the mean "
              "centered cosine-distance midrank score; PDS-like is its uncentered version. Retrieval excludes all "
              "evaluation target genes. Candidate PB rows are rescaled to Safe-analog row norms before rendering. "
              "These are local proxies, not official leaderboard scores.", "", "## Full source identities", "",
              "| Source | SHA-256 |", "|---|---|"]
    lines += [f"| {p} | `{h}` |" for p, h in sorted(report["source_sha256"].items())]
    lines += ["", "## Frozen source NPZ declarations (not rehashed here)", "", "| Context | SHA-256 |", "|---|---|"]
    lines += [f"| {p} | `{h}` |" for p, h in sorted(report["frozen_npz_sha256"].items())]
    lines += ["", "## Reporting work", "", f"Generated UTC: {report['created_utc']}. "
              "Formatter-only actions: Safe changes=0; evaluations started=0; submissions=0; cache deletion=0. "
              "This report originates in local staging. Later installation into the requested Safe report directory and authorized disposable-cache removal are separate steps recorded in main-repo FINAL_VERIFICATION.json, CACHE_CLEANUP_RECORD.json and WORK_LOG.jsonl. The unique formatter worklog records its own writes, elapsed time and maximum RSS.", ""]
    return "\n".join(lines)


def build(source, output, findings_path):
    # Guard before reading any live log/output. No polling or waiting is built in.
    now = dt.datetime.now(dt.timezone.utc)
    require(now >= dt.datetime.fromisoformat(NOT_BEFORE), "BEFORE_ALLOWED_SOURCE_CHECK", not_before_utc=NOT_BEFORE, now_utc=now.isoformat())
    require(not output.exists(), "OUTPUT_DIRECTORY_ALREADY_EXISTS", path=str(output))
    require(output.parent.resolve() == HERE.resolve(), "OUTPUT_MUST_BE_LOCAL_STAGING_DIRECTORY", expected_parent=str(HERE), path=str(output))
    a2, a4 = source / "A2_linear", source / "A4_sealed"
    log_path = a2 / "work/logs/decide.log"
    log = read_bytes(log_path).decode("utf-8")
    require(any(line.endswith(" DECIDE DONE") for line in log.splitlines()), "DECIDE_NOT_DONE", path=str(log_path))
    require(all(any(f"end decide {c} rc=0" in line for line in log.splitlines()) for c in CANDIDATES),
            "DECIDE_RUNNER_NONZERO_OR_MISSING_END", path=str(log_path))
    manifest = load_json(a4 / "split_manifest.json", EXPECTED_SPLIT)
    selection = load_json(a2 / "selection_frozen.json", EXPECTED_SELECTION)
    for p, expected in ((a4 / "split_manifest.json.sha256", EXPECTED_SPLIT), (a2 / "selection_frozen.json.sha256", EXPECTED_SELECTION)):
        require(read_bytes(p).decode().split()[0] == expected, "FROZEN_SIDECAR_HASH_MISMATCH", path=str(p))
    require(selection.get("manifest_sha256") == EXPECTED_SPLIT, "SELECTION_MANIFEST_HASH_MISMATCH")
    require(selection.get("grid_sha256") == EXPECTED_GRID, "SELECTION_GRID_HASH_MISMATCH")
    check_sha(a2 / "grid_v1a.json", EXPECTED_GRID)
    findings = load_json(findings_path)
    expected_audit_hashes = findings.get("hashes_and_metadata", {})
    for rel, expected in (("A4_sealed/split_manifest.json", EXPECTED_SPLIT), ("A2_linear/selection_frozen.json", EXPECTED_SELECTION), ("A2_linear/grid_v1a.json", EXPECTED_GRID)):
        require(expected_audit_hashes.get(rel, {}).get("sha256") == expected, "AUDIT_EXPECTED_HASH_MISMATCH", source=rel)
    require({f["fold_id"] for f in manifest["folds"]} == set(FOLDS) and set(selection["folds"]) == set(FOLDS), "FROZEN_FOLD_SET_MISMATCH")
    require(len(manifest["genes"]) == 18533 and manifest["gene_mask"]["n"] == 6721, "FROZEN_AXIS_MASK_SIZE_MISMATCH")
    require(sha_bytes("\n".join(manifest["genes"]).encode()) == manifest["genes_sha256"], "FROZEN_GENE_AXIS_HASH_INCONSISTENT")
    indices = manifest["gene_mask"]["indices"]
    require(len(indices) == len(set(indices)) == 6721 and all(type(i) is int and 0 <= i < 18533 for i in indices), "FROZEN_MASK_INDICES_INVALID")
    mask = bytearray(18533)
    for i in indices:
        mask[i] = 1
    require(sha_bytes(mask) == manifest["gene_mask"]["sha256"], "FROZEN_MASK_HASH_INCONSISTENT")
    for name, expected in selection["code_sha256"].items():
        require(Path(name).name == name, "UNEXPECTED_SELECTION_CODE_PATH", path=name)
        check_sha(a2 / name, expected)
    for name, expected in selection["select_rows_sha256"].items():
        require(Path(name).name == name, "UNEXPECTED_SELECTION_ROWS_PATH", path=name)
        check_sha(a2 / "work/select" / (name + ".jsonl"), expected)
    for rel, expected in manifest["code_sha256"].items():
        require(not Path(rel).is_absolute() and ".." not in Path(rel).parts, "UNEXPECTED_MANIFEST_CODE_PATH", path=rel)
        check_sha(a4 / rel, expected)
    a4_hashes = {Path(k).name: v for k, v in manifest["code_sha256"].items() if k.startswith("a4sealed/") and k.endswith(".py")}
    require(set(a4_hashes) == {p.name for p in (a4 / "a4sealed").glob("*.py")}, "A4_MODULE_FILE_SET_CHANGED")
    raw = {name: load_json(a2 / "work/decide" / (name + ".json")) for name in CANDIDATES}
    for name, data in raw.items():
        validate_decision(name, data, selection, a4_hashes)
    # All candidates must compare against the same persisted Safe values.
    safe_values = {}
    for name, data in raw.items():
        for mode in ("gates_at_selected_alpha", "gates_alpha1_info"):
            gate = data["result"][mode]
            if "per_fold" not in gate:
                continue
            for f in FOLDS:
                for metric in METRICS:
                    value = gate["per_fold"][f][metric].get("safe")
                    if value is None:
                        continue
                    key = (f, metric)
                    require(key not in safe_values or equal_number(value, safe_values[key]), "SAFE_REFERENCE_VALUE_MISMATCH", candidate=name, mode=mode, fold=f, metric=metric)
                    safe_values[key] = value
    pure = {name: metric_cells(raw[name]["result"]["gates_alpha1_info"]) for name in ("zero", "mean_of_other_contexts")}
    decisions = {}
    for name, data in raw.items():
        result = data["result"]
        primary = {"status": "NOT_APPLICABLE", "reason": "no eligible VAL alpha; alpha1 is information only"}
        if result["alpha_selection"]["alpha"] is not None:
            g = result["gates_at_selected_alpha"]
            primary = {"status": "VERIFIED_STORED", "alpha": result["alpha_selection"]["alpha"],
                       "metrics_and_differences": differences(g, pure), "integrity": integrity_summary(g)}
        g1 = result["gates_alpha1_info"]
        decisions[name] = {"source": data, "primary_test": primary, "alpha1_information_only": {
            "status": "VERIFIED_STORED_INFORMATION_ONLY", "alpha": 1.0,
            "metrics_and_differences": differences(g1, pure), "integrity": integrity_summary(g1)}}
    caveats = ["The pre-existing decide runner uses --no-verify-sha: original NPZ SHA values were recorded at cache preparation, while decide checks ZIP member CRC/size and contract validation. No fresh original-PB SHA recomputation was performed by this Codex turn; current original-PB SHA equality remains UNVERIFIED.",
               "Historical inner-worker wrapper source identity is UNKNOWN: per-task rows retain model fingerprints but no code hashes; frozen source hashes establish current identity only. a2_sealed.py mtime follows some worker launches, but mtime alone does not prove a semantic change. Prior parallel-job authorization UNKNOWN.",
               "Track A is provisional pending the user's guide-separation definition; Track B stopped at data admissibility.",
               "Guide leakage NOT_CHECKED: source NPZ files lack guide identifiers; a zero detected count cannot establish guide disjointness.",
               "Cell/guide ledgers are absent from this PB evaluation; direct undeclared data access and label under-declaration are outside the automated audit.",
               "Shared libraries reduce effective fold independence; HEK293T KD is weak; gene-panel overlap with the VCC panel is zero in the four-way shared set.",
               "safe_analog_v0 has 13 documented production fidelity gaps; this local evaluation was not calibrated against the leaderboard.",
               "STATE NOT_EVALUATED; no STATE-versus-linear empirical winner, leaderboard projection, or probability of reaching 0.175 can be established from these files.",
               "No eligible alpha means primary TEST metrics NOT_APPLICABLE, even though alpha=1 informational metrics exist.",
               "Persisted outputs omit detailed raw integrity objects and own-amplitude diagnostics; missing information remains NOT_PERSISTED or UNKNOWN.",
               "Historical A2 worker logs show concurrent heavy selection jobs. This report tooling starts no heavy job and changes no Safe artifact."]
    verdict = raw["best"]["result"]["verdict"]
    route = ("**0.2 sprintのPB routeは停止** — bestの凍結gateがFAILのため、ユーザーの事前ルールを適用。"
             "STATEはNOT_EVALUATEDであり、STATEも実測FAILだったとは主張しない。gateの変更・緩和は行わない。"
             if verdict == "FAIL" else "bestは凍結gateをPASS。ただしguide定義未決の暫定結果であり、実行・提出への承認ではない。STATEはNOT_EVALUATED。")
    # Record the builder itself as a source after validation; no project imports.
    read_bytes(HERE / 'INPUT_HASH_VERIFICATION_SCOPE.md')
    read_bytes(HERE / 'CACHE_INFO_BEFORE_CLEANUP.json')
    read_bytes(HERE / 'SOURCE_TIMELINE_AUDIT.md')
    read_bytes(Path(__file__).resolve())
    report = {"schema": "vcc-track-a-sealed-report-v1", "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
              "status": "PROVISIONAL_GUIDE_DEFINITION_UNRESOLVED", "state_evaluation": "NOT_EVALUATED",
              "guide_leakage": "NOT_CHECKED", "route_statement": route, "caveats": caveats,
              "manifest_summary": {"created_utc": manifest["created_utc"], "genes_sha256": manifest["genes_sha256"],
                                   "gene_mask_n": manifest["gene_mask"]["n"], "gene_mask_sha256": manifest["gene_mask"]["sha256"],
                                   "folds": [{k: f[k] for k in ("fold_id", "held_out_context", "n_eval")} for f in manifest["folds"]]},
              "frozen_hashes": {"split_manifest": EXPECTED_SPLIT, "selection_frozen": EXPECTED_SELECTION, "grid_v1a": EXPECTED_GRID},
              "selection": selection, "static_audit_findings": findings, "decisions": decisions,
              "source_sha256": {x["path"]: x["sha256"] for x in READS},
              "frozen_npz_sha256": {c["context_id"]: c["npz_sha256"] for c in manifest["inputs"]["contexts"]},
              "npz_hash_reverification_this_step": "NOT_PERFORMED (metadata-only reporting)",
              "actions": {"safe_changes": 0, "new_evaluations": 0, "refits": 0, "submissions": 0, "cache_deletions": 0}}
    md = render_markdown(report)
    encoded = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    # Require a new directory and exclusive file creation: no existing artifact is overwritten.
    output.mkdir()
    WRITES.append(str(output))
    for filename, content in (("sealed_results.json", encoded), ("SEALED_RESULTS.md", md)):
        target = output / filename
        with target.open("x", encoding="utf-8") as handle:
            handle.write(content)
        WRITES.append(str(target))
    return {"candidate_count": len(decisions), "best_verdict": verdict, "output_dir": str(output),
            "outputs_sha256": {name: sha_bytes((output / name).read_bytes()) for name in ("sealed_results.json", "SEALED_RESULTS.md")}}


def main():
    started = time.monotonic()
    start_utc = dt.datetime.now(dt.timezone.utc).isoformat()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output-dir", type=Path, required=True, help="New staging directory directly beside this script; must not exist")
    parser.add_argument("--audit-findings", type=Path, default=HERE / "decide_audit_findings.json")
    args = parser.parse_args()
    record = {"command": [sys.executable, *sys.argv], "started_utc": start_utc, "stdlib_only": True}
    rc = 0
    try:
        record.update(status="PASS", result=build(args.source_root.resolve(), args.output_dir.resolve(), args.audit_findings.resolve()))
    except ReportFailure as exc:
        rc = 2
        record.update(status="FAIL", failure={"code": exc.code, "context": exc.context})
    except Exception as exc:
        rc = 3
        record.update(status="FAIL", failure={"code": "UNEXPECTED_EXCEPTION", "context": {"type": type(exc).__name__, "message": str(exc)}})
    record.update(finished_utc=dt.datetime.now(dt.timezone.utc).isoformat(), elapsed_s=time.monotonic() - started,
                  max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, source_reads=READS, writes=list(WRITES), exit_code=rc)
    log_path = HERE / f"build_sealed_reports_run_{time.time_ns()}_{os.getpid()}.json"
    record["worklog"] = str(log_path)
    record["writes"].append(str(log_path))
    try:
        with log_path.open("x", encoding="utf-8") as handle:
            json.dump(record, handle, indent=2, ensure_ascii=False, allow_nan=False)
            handle.write("\n")
    except Exception as exc:
        record["worklog_failure"] = {"type": type(exc).__name__, "message": str(exc)}
        record["status"] = "FAIL"
        record["exit_code"] = rc = 4
    print(json.dumps(record, ensure_ascii=False, allow_nan=False))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
