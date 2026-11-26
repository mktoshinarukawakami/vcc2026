"""No data/job/power/auth tests for the narrow diagnostic composition."""
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest import mock

import launch_diagnostic as launch


class Tests(unittest.TestCase):
    def test_new_diagnostic_only_output_prefix_and_frozen_sources_unchanged(self):
        before = {str(launch.RUNNER): launch.sha(launch.RUNNER)}
        before.update({str(launch.BUILD / path): launch.sha(launch.BUILD / path) for path in launch.FROZEN})
        body = {"sources": {str(launch.DIAGNOSTIC): "a" * 64}}
        runner = launch.adapted_runner(body, "b" * 64, [])
        command = [runner.PYTHON, "-B", str(launch.DIAGNOSTIC),
                   "--render-receipt", str(launch.BUILD / "render_readiness/attempt_real_03/RENDER_COMPLETION.json"),
                   "--output-dir", str(launch.HERE / "TEST_SYNTHETIC_NEVER_CREATED")]
        runner.validate_command("output", command)
        for other in (launch.BUILD / "output_audit/audit_prediction.py", Path("/tmp/other.py")):
            changed = list(command); changed[2] = str(other)
            with self.subTest(other=other), self.assertRaises(RuntimeError):
                runner.validate_command("output", changed)
        self.assertEqual(runner.PINS[str(launch.DIAGNOSTIC.relative_to(launch.BUILD))], "a" * 64)
        self.assertEqual({path: launch.sha(path) for path in before}, before)

    def test_parent_child_forwarding_changes_only_frontend_and_manifest_arguments(self):
        calls = []; adaptations = []; digest = "b" * 64
        original = types.SimpleNamespace(Popen=lambda *args, **kwargs: calls.append((args, kwargs)))
        proxy = launch.ChildFrontendProxy(original, digest, adaptations)
        command = ["systemd-run", "--user", "--scope", "--quiet", "--unit=EXACT.scope",
                   "-p", "MemoryMax=6G", "-p", "MemorySwapMax=2G", "--", "/usr/bin/python3", "-B",
                   str(launch.RUNNER), "--scope-child", str(launch.BUILD / "audit_execution_v1/new/LAUNCH_CONFIG.json"),
                   "--config-sha256", "c" * 64]
        prior = list(command)
        proxy.Popen(command, cwd="SYNTHETIC", env={"LANG": "C.UTF-8"})
        adapted = calls[0][0][0]
        expected = list(command); expected[expected.index(str(launch.RUNNER))] = str(launch.FRONTEND)
        expected.extend(["--source-manifest-sha256", digest])
        self.assertEqual(adapted, expected)
        self.assertEqual(command, prior)
        self.assertEqual(calls[0][1], {"cwd": "SYNTHETIC", "env": {"LANG": "C.UTF-8"}})
        parsed, rest = launch.parse_frontend(adapted[adapted.index(str(launch.FRONTEND)) + 1:])
        self.assertEqual(parsed, digest)
        self.assertEqual(rest, ["--scope-child", command[-3], "--config-sha256", "c" * 64])
        self.assertEqual(len(adaptations), 1)

    def test_wrong_child_prefix_refused_without_popen(self):
        proxy = launch.ChildFrontendProxy(types.SimpleNamespace(Popen=lambda *args, **kwargs: self.fail("Popen")), "a" * 64, [])
        for command in (["bash", "-c", "false"],
                        ["systemd-run", "--user", "--scope", "--", "/usr/bin/python3", "-B", "/tmp/other.py", "--scope-child", "x", "--config-sha256", "a" * 64]):
            with self.subTest(command=command), self.assertRaises(RuntimeError):
                proxy.Popen(command)

    def manifest_fixture(self, root):
        files = {name: root / name for name in ("frontend.py", "diag.py", "runner.py", "dep.py")}
        for name, path in files.items():
            path.write_text("# SYNTHETIC " + name + "\n")
        sources = {str(path): launch.sha(path) for path in files.values()}
        path = root / "SOURCE_MANIFEST.json"
        body = {"schema": "uniform_cap_diagnostic_launch_source_manifest/1", "sources": sources}
        path.write_text(json.dumps(body)); path.chmod(0o444)
        return files, path, body

    def manifest_patches(self, root, files, path):
        return mock.patch.multiple(launch, BUILD=root, FRONTEND=files["frontend.py"], DIAGNOSTIC=files["diag.py"],
             RUNNER=files["runner.py"], RUNNER_SHA=launch.sha(files["runner.py"]),
             FROZEN={"dep.py": launch.sha(files["dep.py"])}, MANIFEST=path)

    def test_immutable_manifest_and_source_self_pins(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary); files, path, body = self.manifest_fixture(root)
            with self.manifest_patches(root, files, path):
                self.assertEqual(launch.verify_manifest(launch.sha(path)), body)
                files["frontend.py"].write_text("# ALTERED SELF\n")
                with self.assertRaisesRegex(RuntimeError, "SOURCE_BYTE_MISMATCH"):
                    launch.verify_manifest(launch.sha(path))

    def test_manifest_wrong_sha_writable_or_extra_source_refused(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary); files, path, body = self.manifest_fixture(root)
            with self.manifest_patches(root, files, path):
                with self.assertRaisesRegex(RuntimeError, "MANIFEST_SHA_MISMATCH"):
                    launch.verify_manifest("0" * 64)
                path.chmod(0o644)
                with self.assertRaisesRegex(RuntimeError, "IMMUTABLE_SOURCE_MANIFEST_REQUIRED"):
                    launch.verify_manifest(launch.sha(path))
                body["sources"]["/tmp/foreign.py"] = "a" * 64
                path.write_text(json.dumps(body)); path.chmod(0o444)
                with self.assertRaisesRegex(RuntimeError, "EXACT_PATH_SET"):
                    launch.verify_manifest(launch.sha(path))

    def test_frontend_flag_preserves_parent_auditor_remainder(self):
        command = ["--source-manifest-sha256", "a" * 64, "--kind", "output", "--attempt-dir", "SYNTHETIC",
                   "--execute", "--", "/home/user/vcc/.venv/bin/python", "-B", str(launch.DIAGNOSTIC),
                   "--render-receipt", "SYNTHETIC_RECEIPT", "--output-dir", "SYNTHETIC_OUTPUT"]
        digest, rest = launch.parse_frontend(command)
        self.assertEqual(digest, "a" * 64)
        self.assertEqual(rest, command[2:])


if __name__ == "__main__":
    unittest.main()
