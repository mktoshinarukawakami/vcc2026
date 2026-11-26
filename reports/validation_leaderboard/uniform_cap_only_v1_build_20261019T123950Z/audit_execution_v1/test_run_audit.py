"""Tiny no-power/no-scope/no-audit regression tests."""
import argparse
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest import mock

import run_audit as audit


class Tests(unittest.TestCase):
    def output_command(self):
        return [audit.PYTHON, "-B", str(audit.BUILD / audit.AUDITORS["output"]),
                "--render-receipt", str(audit.BUILD / "resume_20261020_01/RENDER_COMPLETION.json"),
                "--output-dir", str(audit.BUILD / "output_audit/TEST_SYNTHETIC_NEVER_CREATED")]

    def test_pinned_sources_match(self):
        audit.check_sources()

    def test_exact_output_command_accepts_and_mutations_refuse(self):
        command = self.output_command()
        audit.validate_command("output", command)
        mutations = [command[:1] + ["-c", "import os"],
                     ["/usr/bin/python3", *command[1:]],
                     command + ["--unknown", "value"],
                     command + ["--output-dir", str(audit.BUILD / "other")],
                     [*command[:-1], "/tmp/foreign_output"]]
        for value in mutations:
            with self.subTest(value=value), self.assertRaises(RuntimeError):
                audit.validate_command("output", value)

    def test_artifact_command_requires_exact_auditor_and_all_pinned_receipts(self):
        command = [audit.PYTHON, "-B", str(audit.BUILD / audit.AUDITORS["artifact"]),
                   "--execute-real-audit", "--vcc", str(audit.RUN / "uniform_cap_only_v1.vcc"),
                   "--source-manifest-sha256", "a" * 64,
                   "--output-dir", str(audit.BUILD / "artifact_audit/revision_v2/TEST_SYNTHETIC_NEVER_CREATED")]
        for key in ("full-prep-result", "output-audit", "prep-controller-receipt", "prep-safety-receipt", "prep-execution-binding"):
            path = audit.RUN / "prep_watch/full/RESULT.json" if key == "full-prep-result" else audit.BUILD / "synthetic.json"
            command.extend(["--" + key, str(path), "--" + key + "-sha256", "b" * 64])
        audit.validate_command("artifact", command)
        with self.assertRaises(RuntimeError):
            audit.validate_command("artifact", command[:-2])
        with self.assertRaises(RuntimeError):
            audit.validate_command("output", command)
        foreign = list(command)
        foreign[foreign.index("--full-prep-result") + 1] = str(audit.RUN / "prep_watch/dryrun/RESULT.json")
        with self.assertRaises(RuntimeError):
            audit.validate_command("artifact", foreign)

    def test_effective_6g2g_and_memory_high_exact(self):
        nominal = {"memory.max": audit.MEMORY, "memory.swap.max": audit.SWAP, "memory.high": "max"}
        audit.require_limits(nominal)
        for mutation in ({"memory.max": 23 * 2**30}, {"memory.swap.max": 0},
                         {"memory.max": "max"}, {"memory.high": audit.MEMORY - 1}):
            with self.subTest(mutation=mutation), self.assertRaises(RuntimeError):
                audit.require_limits(dict(nominal, **mutation))

    def test_pure_ancestor_reader_detects_tighter_limit(self):
        guard = audit.load("render_readiness/scope_guard.py", "synthetic_audit_guard")
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary); leaf = base / "user.slice/audit.scope"; leaf.mkdir(parents=True)
            for path in (leaf, leaf.parent):
                for key in ("memory.max", "memory.swap.max", "memory.high"):
                    (path / key).write_text("max")
            (leaf / "memory.max").write_text(str(audit.MEMORY))
            (leaf / "memory.swap.max").write_text(str(audit.SWAP))
            effective, rows = guard.effective_limits(leaf, base)
            audit.require_limits(effective)
            (leaf.parent / "memory.max").write_text(str(audit.MEMORY - 1))
            effective, rows = guard.effective_limits(leaf, base)
            with self.assertRaises(RuntimeError):
                audit.require_limits(effective)

    def test_exact_scope_adapter_does_not_mutate_original_lifecycle(self):
        unit = "uniform-cap-only-v1-audit-output-20261020t010203-abcdef12.scope"
        isolated = audit.exact_lifecycle(unit)
        isolated.require_owned_unit(unit)
        with self.assertRaises(RuntimeError):
            isolated.require_owned_unit(unit.replace("output", "artifact"))
        original = audit.load("safety_v2/lifecycle_safety.py", "synthetic_original_lifecycle")
        with self.assertRaises(original.SafetyStop):
            original.require_owned_unit(unit)

    def test_cleanup_failure_defers_restore_using_exact_audit_adapter(self):
        unit = "uniform-cap-only-v1-audit-output-20261020t010203-abcdef12.scope"
        lifecycle = audit.exact_lifecycle(unit)
        gate = lifecycle.RestoreGate()
        commands = []
        def runner(command, **kwargs):
            commands.append(command)
            return types.SimpleNamespace(returncode=1)
        reader = lambda name: {"LoadState": "loaded", "ActiveState": "active", "ControlGroup": "", "query_returncode": 0}
        with self.assertRaises(lifecycle.SafetyStop):
            lifecycle.cleanup_owned_scope(unit, gate, runner=runner, reader=reader, sleep=lambda seconds: None)
        self.assertFalse(gate.safe_to_restore)
        self.assertTrue(all(command[-1] == unit for command in commands))
        self.assertEqual(len(commands), 3)

    def test_clean_environment_reads_only_named_platform_values(self):
        allowed = {"WSL_INTEROP", "WSL_DISTRO_NAME", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"}
        class NarrowEnvironment:
            def get(self, key):
                if key not in allowed:
                    raise AssertionError("unexpected ambient value")
                return None
            def __iter__(self):
                raise AssertionError("environment enumeration")
        with mock.patch.object(audit.os, "environ", NarrowEnvironment()):
            env = audit.clean_environment()
        self.assertNotIn("VCC_TOKEN", env)
        self.assertNotIn("HOME", env)

    def test_check_only_never_constructs_power_or_scope(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = argparse.Namespace(kind="output", command=self.output_command(), attempt_dir=root / "check", execute=False)
            with mock.patch.object(audit, "HERE", root), \
                 mock.patch.object(audit.subprocess, "Popen", side_effect=AssertionError("real scope")), \
                 mock.patch.object(audit.subprocess, "run", side_effect=AssertionError("real command")):
                self.assertEqual(audit.run(args), 0)
            receipt = json.loads((args.attempt_dir / "AUDIT_EXECUTION_RESULT.json").read_text())
            self.assertEqual(receipt["cleanup_status"], "NO_SCOPE_LAUNCHED")
            self.assertEqual(receipt["peak_RSS"], "UNKNOWN_NOT_SAMPLED")
            self.assertEqual(receipt["peak_swap_bytes"], "UNKNOWN")


if __name__ == "__main__":
    unittest.main()
