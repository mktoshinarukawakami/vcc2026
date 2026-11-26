"""Small admission tests; never exec original driver, power, scopes or prep."""
import argparse
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import launch_support_prep as launch


class Tests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(); self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.support = self.root / "support.json"
        self.exception = self.root / "exception.yaml"; self.exception.write_text("SYNTHETIC_ONLY: true\n"); self.exception.chmod(0o444)
        self.old = self.root / "old_fail.json"; self.old.write_text('{"status":"FAIL"}\n')
        self.directive = self.root / "directive.txt"; self.directive.write_text("SYNTHETIC ONLY")
        self.old_sha = launch.sha(self.old); self.directive_sha = launch.sha(self.directive)
        self.exception_sha = launch.sha(self.exception)
        self.body = {"schema": "support_aware_output_audit/1", "status": "PASS", "candidate": "uniform-cap-only-v1",
            "eligible_for_prep": True, "candidate_status": "ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION",
            "original_preregistered_verdict": "FAIL", "post_hoc_rule_correction": True, "score_seen": False,
            "model_or_prediction_changed": False, "plan_sha256": launch.PLAN_SHA,
            "prediction_sha256": launch.PREDICTION_SHA, "input_metadata_sha256": launch.META_SHA,
            "original_failure_receipt": {"path": str(self.old), "sha256": self.old_sha},
            "original_strict_gate_replay": {"status": "FAIL"},
            "operator_exception_record": {"path": str(self.exception), "sha256": self.exception_sha},
            "submit_count": 0, "upload_count": 0,
            "block_comparison": {"status": "PASS", "rows": [None] * 900, "changed_blocks": 177, "unchanged_blocks": 723},
            "output": {"shape": [360000, 18533]}}
        self.patch = mock.patch.multiple(launch, SUPPORT=self.support, EXCEPTION=self.exception,
                                        OLD_FAIL=self.old, OLD_FAIL_SHA=self.old_sha,
                                        DIRECTIVE=self.directive, DIRECTIVE_SHA=self.directive_sha)
        self.patch.start(); self.addCleanup(self.patch.stop)

    def save(self):
        if self.support.exists(): self.support.chmod(0o644)
        self.support.write_text(json.dumps(self.body)); self.support.chmod(0o444)
        return launch.sha(self.support)

    def verify(self):
        return launch.verify_review(self.save(), self.exception_sha)

    def test_actual_old_source_pins(self):
        for relative, digest in launch.SOURCE_PINS.items():
            launch.pinned(launch.BUILD / relative, digest)

    def test_genuine_support_pass_original_fail_preserved(self):
        original = self.old.read_bytes()
        result = self.verify()
        self.assertEqual(result["block_comparison"]["changed_blocks"], 177)
        self.assertEqual(result["original_preregistered_verdict"], "FAIL")
        self.assertEqual(self.old.read_bytes(), original)

    def test_rule_history_score_or_model_change_refused(self):
        original = dict(self.body)
        for key, value in (("original_preregistered_verdict", "PASS"), ("score_seen", True),
                           ("post_hoc_rule_correction", False), ("model_or_prediction_changed", True),
                           ("eligible_for_prep", False), ("status", "FAIL"),
                           ("prediction_sha256", "a" * 64), ("plan_sha256", "b" * 64)):
            with self.subTest(key=key):
                self.body = dict(original, **{key: value})
                with self.assertRaises(RuntimeError): self.verify()
        self.body = original

    def test_old_fail_or_exception_hash_tampering_refused(self):
        digest = self.save()
        self.old.write_text('{"status":"PASS"}\n')
        with self.assertRaises(RuntimeError): launch.verify_review(digest, self.exception_sha)
        self.old.write_text('{"status":"FAIL"}\n')
        with self.assertRaises(RuntimeError): launch.verify_review(digest, "0" * 64)

    def test_missing_metadata_or_writable_new_result_refused(self):
        self.body.pop("score_seen")
        with self.assertRaises(RuntimeError): self.verify()
        self.body["score_seen"] = False
        digest = self.save(); self.support.chmod(0o644)
        with self.assertRaisesRegex(RuntimeError, "IMMUTABLE"): launch.verify_review(digest, self.exception_sha)

    def args(self, mode="dryrun"):
        return argparse.Namespace(support_audit_sha256="a" * 64, operator_exception_sha256=self.exception_sha,
            binding_dir=self.root / "binding", mode=mode, prediction=launch.RUN / "prediction.h5ad",
            prediction_sha256=launch.PREDICTION_SHA, render_audit=launch.BUILD / "render_readiness/attempt_real_03/RENDER_COMPLETION.json",
            render_audit_sha256="b" * 64, one_variable_audit=self.support, one_variable_audit_sha256="a" * 64,
            input_audit=launch.BUILD / "INPUT_HASH_AUDIT.json", input_audit_sha256="c" * 64,
            dryrun_receipt=None, dryrun_receipt_sha256=None,
            attempt_dir=launch.BUILD / "prep_readiness/TEST_SYNTHETIC_NEVER_CREATED", execute=True)

    def test_driver_argv_prep_only_and_new_support_receipt(self):
        args = self.args(); command = launch.driver_command(args)
        self.assertEqual(command[:4], ["/usr/bin/python3", "-B", str(launch.DRIVER), "prep"])
        self.assertEqual(command[command.index("--one-variable-audit") + 1], str(self.support))
        for forbidden in ("render", "submit", "login", "--skip-limit-check"):
            self.assertNotIn(forbidden, command)
        self.assertIn("--execute", command)
        args.mode = "full"
        with self.assertRaises(RuntimeError): launch.driver_command(args)
        args.dryrun_receipt = launch.RUN / "prep_watch/dryrun/RESULT.json"; args.dryrun_receipt_sha256 = "d" * 64
        self.assertIn("--dryrun-receipt", launch.driver_command(args))

    def test_old_strict_receipt_cannot_be_used_as_new_support(self):
        args = self.args(); args.one_variable_audit = self.old
        with self.assertRaises(RuntimeError): launch.driver_command(args)

    def test_binding_written_before_mock_exec_and_contains_no_prep_pass_claim(self):
        args = self.args(); args.support_audit_sha256 = self.save()
        args.one_variable_audit_sha256 = args.support_audit_sha256
        calls = []
        with mock.patch.object(launch, "HERE", self.root):
            launch.main(args, executor=lambda path, command: calls.append((path, command)))
        binding = json.loads((args.binding_dir / "PREP_OPERATOR_EXCEPTION_BINDING.json").read_text())
        self.assertEqual(binding["original_preregistered_verdict"], "FAIL")
        self.assertEqual(binding["support_aware_review"], "PASS")
        self.assertEqual(binding["prep_execution_result"], "PENDING_SEPARATE_ACTUAL_CONTROLLER_RESULT")
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0][0], "/usr/bin/python3")


if __name__ == "__main__": unittest.main()
