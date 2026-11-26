"""Meaningful synthetic boundary/provenance tests; no production acceptance."""
from __future__ import annotations

from contextlib import redirect_stdout
import copy
import io
import json
import math
from pathlib import Path
import tempfile
import unittest

import m_guard


def fixture(m):
    # Every fixture is synthetic. No source or calibration data is read.
    hashes = {name: str(i) * 64 for i, name in enumerate(m_guard.INPUT_HASH_FIELDS, 1)}
    ratio = 0.95 / (m * m) if isinstance(m, (int, float)) and math.isfinite(m) and m > 0 else 0.5
    body = {
        "schema": "m_calibration/1", "m_source": "calibrate_b_claim", "context_id": "SYNTHETIC_CONTEXT",
        **hashes, "target_list_sha256": "5" * 64,
        "d_rows_sha256": {"cpm": "6" * 64, "pb": "7" * 64},
        "calibration_seed": {"seed_rows_sha256": "8" * 64},
        "params": dict(m_guard.POLICY), "B_at_calibration_m": ratio,
        "claim_at_calibration_m": 1.0, "ratio_at_calibration_m": ratio,
        "derived_m": m, "expected_b_over_claim": ratio * m * m if math.isfinite(m) else float("nan"),
    }
    # Invalid-number fixtures have no canonical hash and must fail closed.
    try:
        sha = m_guard.canonical_body_sha(body)
    except ValueError:
        sha = "0" * 64
    return {"body": body, "calibration_artifact_sha256": sha}, {
        "context_id": "SYNTHETIC_CONTEXT", **hashes, "evidence_kind": "SYNTHETIC_FIXTURE",
    }


def reseal(artifact):
    artifact["calibration_artifact_sha256"] = m_guard.canonical_body_sha(artifact["body"])


class MGuardTests(unittest.TestCase):
    def inspect(self, m):
        artifact, expected = fixture(m)
        return m_guard.validate_artifact(artifact, expected)

    def test_169_continues_unchanged(self):
        r = self.inspect(1.69)
        self.assertEqual(r["decision"], "CONTINUE")
        self.assertEqual(r["required_m"], 1.69)
        self.assertEqual(r["allowed_m"], 1.69)

    def test_exact_170_continues(self):
        r = self.inspect(1.70)
        self.assertEqual(r["decision"], "CONTINUE")
        self.assertEqual(r["allowed_m"], 1.70)

    def test_first_representable_value_above_170_stops_without_epsilon(self):
        value = math.nextafter(1.7, math.inf)
        r = self.inspect(value)
        self.assertEqual(r["decision"], "STOP_FOR_M_REVIEW")
        self.assertEqual(r["required_m"], value)
        self.assertIsNone(r["allowed_m"])

    def test_stored_at_cap_cannot_hide_uncapped_recomputed_requirement(self):
        required = math.nextafter(1.7, math.inf)
        artifact, expected = fixture(required)
        artifact["body"]["derived_m"] = 1.7
        artifact["body"]["expected_b_over_claim"] = artifact["body"]["ratio_at_calibration_m"] * 1.7 ** 2
        reseal(artifact)
        r = m_guard.validate_artifact(artifact, expected)
        self.assertEqual(r["decision"], "STOP_FOR_M_REVIEW")
        self.assertEqual(r["stored_m"], 1.7)
        self.assertEqual(r["recomputed_required_m"], required)
        self.assertEqual(r["cap_review_required_m"], required)
        self.assertEqual(r["cap_decision_basis"]["over_cap_sources"], ["uncapped_recomputed_required_m"])
        self.assertIsNone(r["allowed_m"])
        self.assertFalse(r["clamp_applied"])
        self.assertFalse(r["fallback_applied"])
        self.assertEqual(r["expected_b_over_claim_at_cap_review_required_m"]["label"], "ESTIMATE")

    def test_large_over_cap_stops_without_clamp(self):
        r = self.inspect(2.1)
        self.assertEqual(r["decision"], "STOP_FOR_M_REVIEW")
        self.assertEqual(r["required_m"], 2.1)
        self.assertFalse(r["clamp_applied"])
        self.assertFalse(r["fallback_applied"])
        self.assertIsNone(r["allowed_m"])

    def test_nan_stops_and_is_json_safe(self):
        r = self.inspect(float("nan"))
        self.assertEqual(r["decision"], "STOP_INVALID_M")
        self.assertEqual(r["required_m"], "NaN")
        json.loads(m_guard.report_json(r), parse_constant=lambda x: self.fail("Nonstandard JSON literal " + x))

    def test_infinity_stops_and_is_json_safe(self):
        for value, text in ((float("inf"), "Inf"), (-float("inf"), "-Inf")):
            with self.subTest(value=text):
                r = self.inspect(value)
                self.assertEqual(r["decision"], "STOP_INVALID_M")
                self.assertEqual(r["required_m"], text)
                self.assertNotIn(": Infinity", m_guard.report_json(r))

    def test_zero_and_negative_stop(self):
        for value in (0.0, -0.1, -1.7):
            with self.subTest(m=value):
                self.assertEqual(self.inspect(value)["decision"], "STOP_INVALID_M")

    def test_missing_artifact_stops_with_complete_report(self):
        _, expected = fixture(1.69)
        r = m_guard.validate_artifact(None, expected)
        self.assertEqual(r["decision"], "STOP_INVALID_CALIBRATION")
        self.assertTrue(m_guard.REQUIRED_REPORT_KEYS <= r.keys())
        self.assertEqual(r["required_m"], "UNKNOWN")

    def test_missing_expected_hash_stops(self):
        artifact, expected = fixture(1.69)
        del expected["control_sha256"]
        r = m_guard.validate_artifact(artifact, expected)
        self.assertEqual(r["decision"], "STOP_INVALID_CALIBRATION")
        self.assertTrue(any(x["code"] == "MISSING_OR_INVALID_EXPECTED_HASH" for x in r["errors"]))

    def test_missing_artifact_hash_stops(self):
        artifact, expected = fixture(1.69)
        del artifact["calibration_artifact_sha256"]
        self.assertEqual(m_guard.validate_artifact(artifact, expected)["decision"], "STOP_INVALID_CALIBRATION")

    def test_tampered_body_and_resealed_wrong_run_both_stop(self):
        artifact, expected = fixture(1.69)
        artifact["body"]["context_id"] = "DIFFERENT_CONTEXT"
        r = m_guard.validate_artifact(artifact, expected)
        self.assertTrue(any(x["code"] == "ARTIFACT_HASH_MISMATCH" for x in r["errors"]))
        reseal(artifact)
        r = m_guard.validate_artifact(artifact, expected)
        self.assertTrue(any(x["code"] == "ARTIFACT_IDENTITY_MISMATCH" for x in r["errors"]))
        self.assertNotEqual(r["decision"], "CONTINUE")

    def test_resealed_D_hash_mismatch_stops(self):
        artifact, expected = fixture(1.69)
        artifact["body"]["pb_d_sha256"] = "f" * 64
        reseal(artifact)
        r = m_guard.validate_artifact(artifact, expected)
        self.assertTrue(any(x["code"] == "ARTIFACT_INPUT_HASH_MISMATCH" for x in r["errors"]))
        self.assertNotEqual(r["decision"], "CONTINUE")

    def test_inconsistent_derived_m_stops(self):
        artifact, expected = fixture(1.69)
        artifact["body"]["derived_m"] = 1.60
        reseal(artifact)
        r = m_guard.validate_artifact(artifact, expected)
        self.assertTrue(any(x["code"] == "DERIVED_M_INCONSISTENT" for x in r["errors"]))
        self.assertNotEqual(r["decision"], "CONTINUE")

    def test_policy_cap_cannot_be_relaxed(self):
        artifact, expected = fixture(1.8)
        artifact["body"]["params"]["m_cap"] = 2.0
        reseal(artifact)
        r = m_guard.validate_artifact(artifact, expected)
        self.assertEqual(r["decision"], "STOP_INVALID_CALIBRATION")
        self.assertTrue(any(x["field"] == "params.m_cap" for x in r["errors"]))

    def test_missing_provenance_hash_stops(self):
        artifact, expected = fixture(1.69)
        del artifact["body"]["d_rows_sha256"]["pb"]
        reseal(artifact)
        self.assertEqual(m_guard.validate_artifact(artifact, expected)["decision"], "STOP_INVALID_CALIBRATION")

    def test_complete_stop_report_unknown_resolved_spec_and_energy(self):
        r = self.inspect(1.8)
        self.assertTrue(m_guard.REQUIRED_REPORT_KEYS <= r.keys())
        self.assertEqual(r["resolved_spec_sha256"], "UNKNOWN")
        self.assertEqual(r["d_energy"]["cpm"], "UNKNOWN")
        self.assertEqual(r["b_over_claim_at_m_1_7"]["label"], "ESTIMATE")
        self.assertEqual(r["expected_b_over_claim_at_required_m"]["label"], "ESTIMATE")
        self.assertIn("not a measured render", r["b_over_claim_at_m_1_7"]["basis"])

    def test_known_resolved_sha_and_energy_are_preserved_without_claiming_rehash(self):
        artifact, expected = fixture(1.8)
        expected.update(resolved_spec_sha256="a" * 64, d_energy={"cpm": 3.0, "pb": 4.0})
        r = m_guard.validate_artifact(artifact, expected)
        self.assertEqual(r["resolved_spec_sha256"], "a" * 64)
        self.assertEqual(r["d_energy"]["provided"], {"cpm": 3.0, "pb": 4.0})
        self.assertEqual(r["resolved_spec_status"], "CALLER_PINNED_NOT_REHASHED_HERE")

    def test_synthetic_continuation_is_never_real_production_pass(self):
        r = self.inspect(1.69)
        self.assertEqual(r["classification"], "SYNTHETIC_TEST_NOT_PRODUCTION_PASS")
        self.assertFalse(r["production_pass"])
        self.assertFalse(r["execution_authorized"])
        self.assertEqual(r["production_integration"], "NOT_CONNECTED_TO_FROZEN_PIPELINE")

    def test_deterministic_and_input_not_mutated(self):
        artifact, expected = fixture(1.8)
        before = copy.deepcopy((artifact, expected))
        first = m_guard.validate_artifact(artifact, expected)
        second = m_guard.validate_artifact(artifact, expected)
        self.assertEqual(m_guard.report_json(first), m_guard.report_json(second))
        self.assertEqual((artifact, expected), before)

    def test_boolean_or_string_m_is_not_accepted_as_numeric(self):
        artifact, expected = fixture(1.69)
        for value in (True, "1.69", None):
            with self.subTest(value=value):
                artifact["body"]["derived_m"] = value
                reseal(artifact)
                self.assertEqual(m_guard.validate_artifact(artifact, expected)["decision"], "STOP_INVALID_M")

    def test_ratio_invalid_zero_claim_stops(self):
        artifact, expected = fixture(1.69)
        artifact["body"]["claim_at_calibration_m"] = 0.0
        reseal(artifact)
        self.assertNotEqual(m_guard.validate_artifact(artifact, expected)["decision"], "CONTINUE")

    def test_unknown_expected_field_stops(self):
        artifact, expected = fixture(1.69)
        expected["m_fallback"] = 1.7
        self.assertNotEqual(m_guard.validate_artifact(artifact, expected)["decision"], "CONTINUE")

    def test_malformed_evidence_label_stops_with_complete_report(self):
        artifact, expected = fixture(1.69)
        for value in (["SYNTHETIC_FIXTURE"], {"kind": "SYNTHETIC_FIXTURE"}, True, None):
            with self.subTest(evidence_kind=value):
                expected["evidence_kind"] = value
                r = m_guard.validate_artifact(artifact, expected)
                self.assertEqual(r["decision"], "STOP_INVALID_CALIBRATION")
                self.assertTrue(m_guard.REQUIRED_REPORT_KEYS <= r.keys())

    def test_prederive_over_cap_reports_required_m_before_artifact_exists(self):
        artifact, expected = fixture(1.8)
        observations = dict(artifact["body"])
        for key in ("derived_m", "ratio_at_calibration_m", "expected_b_over_claim"):
            del observations[key]
        r = m_guard.inspect_prederive_observations(observations, expected)
        self.assertEqual(r["decision"], "STOP_FOR_M_REVIEW")
        self.assertAlmostEqual(r["required_m"], 1.8)
        self.assertTrue(m_guard.REQUIRED_REPORT_KEYS <= r.keys())
        self.assertFalse(r["calibration_artifact"]["present_and_object"])
        self.assertIsNone(r["allowed_m"])
        self.assertNotIn("derived_m", observations)

    def test_within_cap_prederive_never_bypasses_missing_artifact(self):
        artifact, expected = fixture(1.69)
        r = m_guard.inspect_prederive_observations(artifact["body"], expected)
        self.assertEqual(r["decision"], "STOP_AWAITING_CALIBRATION_ARTIFACT")
        self.assertIsNone(r["allowed_m"])
        self.assertFalse(r["calibration_artifact"]["valid_for_guard"])

    def test_prederive_bad_claim_and_missing_hash_fail_closed(self):
        artifact, expected = fixture(1.8)
        artifact["body"]["claim_at_calibration_m"] = 0.0
        del expected["control_sha256"]
        r = m_guard.inspect_prederive_observations(artifact["body"], expected)
        self.assertNotEqual(r["decision"], "CONTINUE")
        self.assertTrue(m_guard.REQUIRED_REPORT_KEYS <= r.keys())
        json.loads(m_guard.report_json(r))

    def test_cli_missing_file_reports_stop_and_does_not_overwrite(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            root = Path(temporary)
            _, expected = fixture(1.69)
            expected_path = root / "expected.json"
            expected_path.write_text(json.dumps(expected))
            report = root / "stop.json"
            args = ["--artifact", str(root / "absent.json"), "--expected", str(expected_path), "--report", str(report)]
            with redirect_stdout(io.StringIO()):
                self.assertEqual(m_guard.main(args), 2)
            original = report.read_bytes()
            self.assertEqual(json.loads(original)["decision"], "STOP_INVALID_CALIBRATION")
            with redirect_stdout(io.StringIO()):
                self.assertEqual(m_guard.main(args), 3)
            self.assertEqual(report.read_bytes(), original)

    def test_duplicate_key_json_is_rejected(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            path = Path(temporary) / "ambiguous.json"
            path.write_text('{"derived_m":1.69,"derived_m":1.8}')
            obj, _, problem = m_guard.read_small_json(path)
            self.assertIsNone(obj)
            self.assertIn("duplicate JSON key", problem)


if __name__ == "__main__":
    unittest.main()
