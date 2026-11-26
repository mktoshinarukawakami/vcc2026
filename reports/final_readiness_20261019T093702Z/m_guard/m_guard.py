#!/usr/bin/env python3
"""Standalone amplitude-readiness guard; validates/reports, never launches work.

This report prototype is NOT connected to the frozen production pipeline.
CONTINUE means only that this guard's artifact/finite-positive/cap checks pass;
it is never production acceptance, a rendered B/claim measurement, or execution
authorization. The caller supplies independently pinned expected input hashes.
Underlying controls/D arrays are never opened or rehashed here.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys

UNKNOWN = "UNKNOWN"
M_CAP = 1.7
MAX_JSON_BYTES = 1_048_576
POLICY = {
    "calibration_m": 1.0,
    "target_ratio": 0.95,
    "accepted_min": 0.94,
    "accepted_max": 0.96,
    "m_cap": M_CAP,
}
INPUT_HASH_FIELDS = ("spec_sha256", "control_sha256", "cpm_d_sha256", "pb_d_sha256")
EXTRA_ARTIFACT_HASH_FIELDS = ("target_list_sha256",)
EXPECTED_KEYS = set(INPUT_HASH_FIELDS) | {"context_id", "resolved_spec_sha256", "d_energy", "evidence_kind"}
EVIDENCE_KINDS = {"SYNTHETIC_FIXTURE", "UNVERIFIED_INPUT", "CALIBRATION_ARTIFACT_RECORDED_NOT_REMEASURED"}
SHA_RE = re.compile(r"^[0-9a-f]{64}$")
REQUIRED_REPORT_KEYS = {
    "context", "required_m", "b_over_claim_at_m_1", "b_over_claim_at_m_1_7",
    "expected_b_over_claim_at_required_m", "claim", "d_energy",
    "calibration_input_hashes", "cpm_d_sha256", "pb_d_sha256", "resolved_spec_sha256",
}


def json_safe(value):
    """Represent missing/nonfinite diagnostics explicitly; emit strict JSON."""
    if isinstance(value, float) and not math.isfinite(value):
        return "NaN" if math.isnan(value) else "Inf" if value > 0 else "-Inf"
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    return value


def report_json(report):
    return json.dumps(json_safe(report), sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def canonical_body_sha(body):
    """Same finite-body serialization as production spec.canonical_json.

    Nonfinite artifact bodies are invalid; unlike production's default JSON
    encoder, this function deliberately refuses JSON NaN/Infinity literals.
    """
    encoded = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def finite_positive(value):
    try:
        return is_number(value) and math.isfinite(value) and value > 0
    except OverflowError:
        return False


def valid_sha(value):
    return isinstance(value, str) and SHA_RE.fullmatch(value) is not None


def equal_float(left, right):
    # Used only for consistency of stored arithmetic, NEVER to soften m_cap.
    return finite_positive(left) and finite_positive(right) and math.isclose(left, right, rel_tol=1e-12, abs_tol=0.0)


def _projection(ratio0, calibration_m, m):
    if not all(finite_positive(x) for x in (ratio0, calibration_m, m)):
        return {"value": UNKNOWN, "label": "UNKNOWN", "basis": "invalid or unavailable calibration value"}
    try:
        result = ratio0 * (m / calibration_m) ** 2
    except OverflowError:
        return {"value": UNKNOWN, "label": "UNKNOWN", "basis": "projection overflow; no measured render"}
    if not math.isfinite(result):
        return {"value": UNKNOWN, "label": "UNKNOWN", "basis": "nonfinite projection; no measured render"}
    if m == calibration_m:
        return {"value": result, "label": "RECORDED_ARTIFACT_RATIO_NOT_REMEASURED", "basis": "B/claim at calibration_m"}
    return {"value": result, "label": "ESTIMATE", "basis": "m_squared_scaling_only; not a measured render"}


def validate_artifact(artifact, expected, *, artifact_path=UNKNOWN, artifact_file_sha256=UNKNOWN,
                      artifact_problem=None, expected_problem=None):
    """Return a complete deterministic report, including on malformed input.

    The artifact has the existing m_calibration/1 wrapper/body contract.
    expected pins context_id and the four run input SHA values independently.
    Optional resolved_spec_sha256 remains UNKNOWN until actually supplied.
    D energy is absent from the current calibration schema; missing energy is
    reported UNKNOWN, not invented or calculated by opening a D matrix.
    """
    errors = []

    def fail(code, field, detail):
        errors.append({"code": code, "field": field, "detail": detail})

    if not isinstance(expected, dict):
        fail("INVALID_EXPECTED_INPUT", "expected", expected_problem or "expected input must be an object")
        expected = {}
    if expected_problem:
        fail("EXPECTED_INPUT_READ_FAILED", "expected", expected_problem)
    for key in sorted(set(expected) - EXPECTED_KEYS):
        fail("UNKNOWN_EXPECTED_FIELD", key, "unknown field is not silently accepted")
    context = expected.get("context_id", UNKNOWN)
    if not isinstance(context, str) or not context.strip() or context == UNKNOWN:
        fail("MISSING_CONTEXT", "context_id", "nonempty independently expected context is required")
    kind = expected.get("evidence_kind", "UNVERIFIED_INPUT")
    if not isinstance(kind, str) or kind not in EVIDENCE_KINDS:
        fail("INVALID_EVIDENCE_KIND", "evidence_kind", "use an explicit supported evidence label")
        kind = "UNVERIFIED_INPUT"
    for key in INPUT_HASH_FIELDS:
        if not valid_sha(expected.get(key)):
            fail("MISSING_OR_INVALID_EXPECTED_HASH", key, "independently pinned lowercase SHA-256 required")
    resolved_sha = expected.get("resolved_spec_sha256", UNKNOWN)
    if resolved_sha not in (None, UNKNOWN) and not valid_sha(resolved_sha):
        fail("INVALID_RESOLVED_SPEC_HASH", "resolved_spec_sha256", "must be SHA-256 or explicit UNKNOWN")
    if resolved_sha is None:
        resolved_sha = UNKNOWN

    present = isinstance(artifact, dict)
    if not present:
        fail("MISSING_OR_UNREADABLE_ARTIFACT", "artifact", artifact_problem or "calibration artifact is missing or not an object")
        artifact = {}
    elif artifact_problem:
        fail("ARTIFACT_READ_FAILED", "artifact", artifact_problem)
    body = artifact.get("body", {})
    if not isinstance(body, dict):
        fail("INVALID_ARTIFACT_BODY", "body", "calibration body must be an object")
        body = {}
    m = body.get("derived_m", UNKNOWN)
    invalid_m = not finite_positive(m)
    if invalid_m:
        fail("INVALID_DERIVED_M", "derived_m", "m must be numeric, finite and strictly positive")
    sha = artifact.get("calibration_artifact_sha256", UNKNOWN)
    hash_matches = False
    if not valid_sha(sha):
        fail("MISSING_OR_INVALID_ARTIFACT_HASH", "calibration_artifact_sha256", "canonical body SHA-256 required")
    try:
        actual_sha = canonical_body_sha(body)
    except (TypeError, ValueError, OverflowError):
        actual_sha = UNKNOWN
        fail("NONCANONICAL_ARTIFACT_BODY", "body", "nonfinite/non-JSON body cannot be authenticated")
    if valid_sha(sha) and actual_sha != sha:
        fail("ARTIFACT_HASH_MISMATCH", "calibration_artifact_sha256", "recorded SHA does not authenticate this body")
    elif valid_sha(sha):
        hash_matches = True
    for key, wanted in (("schema", "m_calibration/1"), ("m_source", "calibrate_b_claim"), ("context_id", context)):
        if body.get(key) != wanted:
            fail("ARTIFACT_IDENTITY_MISMATCH", key, "artifact identity differs from required schema/source/context")
    for key in INPUT_HASH_FIELDS:
        value = body.get(key)
        if not valid_sha(value):
            fail("MISSING_OR_INVALID_ARTIFACT_INPUT_HASH", key, "calibration input hash missing/invalid")
        elif value != expected.get(key):
            fail("ARTIFACT_INPUT_HASH_MISMATCH", key, "recorded and independently expected inputs differ")
    for key in EXTRA_ARTIFACT_HASH_FIELDS:
        if not valid_sha(body.get(key)):
            fail("MISSING_ARTIFACT_PROVENANCE_HASH", key, "existing calibration provenance hash is required")
    row_hashes = body.get("d_rows_sha256", {})
    if not isinstance(row_hashes, dict):
        row_hashes = {}
    for side in ("cpm", "pb"):
        if not valid_sha(row_hashes.get(side)):
            fail("MISSING_ARTIFACT_PROVENANCE_HASH", "d_rows_sha256." + side, "D row-order hash required")
    seed = body.get("calibration_seed", {})
    if not isinstance(seed, dict):
        seed = {}
    if not valid_sha(seed.get("seed_rows_sha256")):
        fail("MISSING_ARTIFACT_PROVENANCE_HASH", "calibration_seed.seed_rows_sha256", "calibration seed-map hash required")
    params = body.get("params", {})
    if not isinstance(params, dict):
        params = {}
    for key, wanted in POLICY.items():
        if type(params.get(key)) not in (int, float) or params.get(key) != wanted:
            fail("ARTIFACT_POLICY_MISMATCH", "params." + key, "must equal pinned current policy; no fallback/clamp/relaxation")
    B, claim = body.get("B_at_calibration_m", UNKNOWN), body.get("claim_at_calibration_m", UNKNOWN)
    ratio0 = B / claim if finite_positive(B) and finite_positive(claim) else None
    if not finite_positive(B):
        fail("INVALID_CALIBRATION_B", "B_at_calibration_m", "finite positive recorded B required")
    if not finite_positive(claim):
        fail("INVALID_CALIBRATION_CLAIM", "claim_at_calibration_m", "finite positive recorded claim required")
    if ratio0 is not None and not finite_positive(ratio0):
        fail("INVALID_CALIBRATION_RATIO", "B/claim", "ratio overflow/underflow is invalid")
    recomputed = UNKNOWN
    if finite_positive(ratio0):
        try:
            recomputed = POLICY["calibration_m"] * math.sqrt(POLICY["target_ratio"] / ratio0)
        except (OverflowError, ValueError):
            recomputed = UNKNOWN
        if not finite_positive(recomputed):
            fail("INVALID_RECOMPUTED_M", "derived_m", "uncapped arithmetic cannot resolve finite positive m")
        elif finite_positive(m) and not equal_float(m, recomputed):
            fail("DERIVED_M_INCONSISTENT", "derived_m", "stored m differs from uncapped B/claim update")
        if not equal_float(body.get("ratio_at_calibration_m"), ratio0):
            fail("CALIBRATION_RATIO_INCONSISTENT", "ratio_at_calibration_m", "stored ratio differs from recorded B/claim")
        projected = _projection(ratio0, POLICY["calibration_m"], m)
        if finite_positive(m) and projected["value"] != UNKNOWN and not equal_float(body.get("expected_b_over_claim"), projected["value"]):
            fail("EXPECTED_RATIO_INCONSISTENT", "expected_b_over_claim", "stored expected ratio differs from m-squared projection")

    # Arithmetic consistency can tolerate machine-rounding differences, but
    # NEITHER stored nor uncapped recomputed requirements may cross m_cap.
    # Exact comparisons here are independent of equal_float/isclose above.
    valid = not errors
    cap_sources = {"stored_derived_m": m, "uncapped_recomputed_required_m": recomputed}
    over_cap = [key for key, value in cap_sources.items() if finite_positive(value) and value > M_CAP]
    finite_requirements = [value for value in cap_sources.values() if finite_positive(value)]
    cap_review_required_m = max(finite_requirements) if finite_requirements else UNKNOWN
    decision = "CONTINUE" if valid and not over_cap else "STOP_FOR_M_REVIEW" if valid and over_cap else "STOP_INVALID_M" if invalid_m and present else "STOP_INVALID_CALIBRATION"
    energy = expected.get("d_energy")
    if energy is None:
        energy = {"cpm": UNKNOWN, "pb": UNKNOWN, "label": "UNKNOWN_NOT_RECORDED_BY_CURRENT_CALIBRATION_SCHEMA"}
    else:
        energy = {"provided": energy, "label": "CALLER_RECORDED_NOT_REMEASURED"}
    report = {
        "schema": "standalone_m_guard_report/1",
        "decision": decision,
        "context": context,
        "required_m": m,
        "stored_m": m,
        "recomputed_required_m": recomputed,
        "cap_review_required_m": cap_review_required_m,
        "cap_decision_basis": {"requirement": "both stored and uncapped recomputed m must be <= 1.7; no cap tolerance",
                               "sources": cap_sources, "over_cap_sources": over_cap},
        "allowed_m": m if decision == "CONTINUE" else None,
        "m_cap": M_CAP,
        "clamp_applied": False,
        "fallback_applied": False,
        "b_over_claim_at_m_1": _projection(ratio0, POLICY["calibration_m"], 1.0),
        "b_over_claim_at_m_1_7": _projection(ratio0, POLICY["calibration_m"], M_CAP),
        "expected_b_over_claim_at_required_m": _projection(ratio0, POLICY["calibration_m"], m),
        "expected_b_over_claim_at_cap_review_required_m": _projection(ratio0, POLICY["calibration_m"], cap_review_required_m),
        "claim": {"value": claim, "label": "RECORDED_ARTIFACT_VALUE_NOT_REMEASURED" if finite_positive(claim) else "UNKNOWN_OR_INVALID"},
        "d_energy": energy,
        "calibration_input_hashes": {
            "expected": {key: expected.get(key, UNKNOWN) for key in INPUT_HASH_FIELDS},
            "recorded": {key: body.get(key, UNKNOWN) for key in INPUT_HASH_FIELDS + EXTRA_ARTIFACT_HASH_FIELDS},
            "d_rows_sha256": row_hashes or UNKNOWN,
            "seed_rows_sha256": seed.get("seed_rows_sha256", UNKNOWN),
        },
        "cpm_d_sha256": body.get("cpm_d_sha256", UNKNOWN),
        "pb_d_sha256": body.get("pb_d_sha256", UNKNOWN),
        "resolved_spec_sha256": resolved_sha,
        "resolved_spec_status": "UNKNOWN_NOT_CREATED_OR_NOT_PROVIDED" if resolved_sha == UNKNOWN else "CALLER_PINNED_NOT_REHASHED_HERE",
        "calibration_artifact": {"path": str(artifact_path), "present_and_object": present,
                                 "file_sha256": artifact_file_sha256,
                                 "recorded_body_sha256": sha, "computed_body_sha256": actual_sha,
                                 "body_sha_matches": hash_matches, "valid_for_guard": valid},
        "errors": errors,
        "evidence_kind": kind,
        "classification": "SYNTHETIC_TEST_NOT_PRODUCTION_PASS" if kind == "SYNTHETIC_FIXTURE" else "READINESS_GUARD_ONLY_NOT_PRODUCTION_PASS",
        "production_pass": False,
        "production_integration": "NOT_CONNECTED_TO_FROZEN_PIPELINE",
        "execution_authorized": False,
        "data_hash_scope": "Recorded hashes compared with independently supplied expected hashes; underlying control/D data not opened or rehashed.",
        "future_activation_blocker": "Current production derive_m raises before writing over-cap calibration artifacts. Capture/persist actual calibration observations before that STOP, integrate reviewed guard in an approved future worktree, and supply D-energy/resolved-spec provenance without changing Safe.",
    }
    assert REQUIRED_REPORT_KEYS <= report.keys()
    return json_safe(report)


def inspect_prederive_observations(observations, expected, *, observation_path=UNKNOWN,
                                   observation_file_sha256=UNKNOWN, observation_problem=None,
                                   expected_problem=None):
    """Report before legacy derive_m can raise, without granting continuation.

    observations carries the existing calibration body identity/params/B/claim
    and provenance fields, with derived_m/ratio/expected optional and ignored.
    We calculate the *uncapped* existing update and report m > 1.7 immediately.
    This helper does not persist/authenticate a calibration artifact or launch
    a render. A within-cap precheck still STOPs awaiting a persisted artifact;
    only validate_artifact can return guard-level CONTINUE after verification.
    """
    body = dict(observations) if isinstance(observations, dict) else {}
    B, claim = body.get("B_at_calibration_m"), body.get("claim_at_calibration_m")
    ratio = B / claim if finite_positive(B) and finite_positive(claim) else None
    m = float("nan")
    if finite_positive(ratio):
        try:
            m = POLICY["calibration_m"] * math.sqrt(POLICY["target_ratio"] / ratio)
        except (ValueError, OverflowError):
            pass
    body.update(derived_m=m, ratio_at_calibration_m=ratio,
                expected_b_over_claim=_projection(ratio, POLICY["calibration_m"], m)["value"])
    try:
        observation_body_sha = canonical_body_sha(body)
    except (TypeError, ValueError, OverflowError):
        observation_body_sha = UNKNOWN
    report = validate_artifact(
        {"body": body, "calibration_artifact_sha256": observation_body_sha}, expected,
        artifact_path="UNPERSISTED_PRE_DERIVE_OBSERVATIONS", artifact_problem=observation_problem,
        expected_problem=expected_problem,
    )
    observation_checks_valid = report["calibration_artifact"]["valid_for_guard"]
    report["prederive_observations"] = {
        "path": str(observation_path), "file_sha256": observation_file_sha256,
        "computed_body_sha256": observation_body_sha,
        "identity_and_arithmetic_checks_valid": observation_checks_valid,
        "basis": "caller-supplied observations, not a persisted calibration artifact",
    }
    report["calibration_artifact"].update(present_and_object=False, valid_for_guard=False,
                                          recorded_body_sha256=UNKNOWN,
                                          body_sha_matches="NOT_APPLICABLE_UNPERSISTED")
    report["allowed_m"] = None
    if report["decision"] == "CONTINUE":
        report["decision"] = "STOP_AWAITING_CALIBRATION_ARTIFACT"
        report["errors"].append({"code": "MISSING_PERSISTED_CALIBRATION_ARTIFACT", "field": "artifact",
                                 "detail": "within-cap observation precheck never authorizes continuation"})
    return json_safe(report)


def read_small_json(path):
    """Bounded read, including duplicate-key detection; never reads model arrays."""
    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError("duplicate JSON key: " + key)
            obj[key] = value
        return obj

    try:
        with Path(path).open("rb") as handle:
            raw = handle.read(MAX_JSON_BYTES + 1)
        if len(raw) > MAX_JSON_BYTES:
            return None, UNKNOWN, "JSON artifact exceeds bounded 1 MiB metadata limit"
        obj = json.loads(raw, object_pairs_hook=no_duplicates)
        return obj, hashlib.sha256(raw).hexdigest(), None
    except (OSError, ValueError, UnicodeError) as exc:
        return None, UNKNOWN, type(exc).__name__ + ": " + str(exc)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--artifact", type=Path)
    inputs.add_argument("--observations", type=Path, help="Pre-derive body observations; never grants continuation")
    parser.add_argument("--expected", required=True, type=Path, help="Independently pinned context/hash metadata JSON")
    parser.add_argument("--report", required=True, type=Path, help="New output JSON only; existing file is never overwritten")
    args = parser.parse_args(argv)
    expected, _, expected_problem = read_small_json(args.expected)
    metadata, file_sha, problem = read_small_json(args.artifact or args.observations)
    if args.artifact:
        report = validate_artifact(metadata, expected, artifact_path=args.artifact,
                                   artifact_file_sha256=file_sha, artifact_problem=problem,
                                   expected_problem=expected_problem)
    else:
        report = inspect_prederive_observations(metadata, expected, observation_path=args.observations,
                                               observation_file_sha256=file_sha, observation_problem=problem,
                                               expected_problem=expected_problem)
    try:
        with args.report.open("x", encoding="utf-8") as handle:
            handle.write(report_json(report))
    except OSError as exc:
        print(report_json({"decision": "STOP_REPORT_WRITE", "report_path": str(args.report),
                           "error_type": type(exc).__name__, "guard_report": report}), end="")
        return 3
    print(report_json(report), end="")
    return 0 if report["decision"] == "CONTINUE" else 2


if __name__ == "__main__":
    raise SystemExit(main())
