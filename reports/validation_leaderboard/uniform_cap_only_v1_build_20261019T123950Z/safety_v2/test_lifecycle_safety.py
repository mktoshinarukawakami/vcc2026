"""Synthetic lifecycle tests: no real systemd, power, prep, render, auth, network."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import tempfile
import types
import unittest
from unittest import mock

import launch_v2 as launch
import lifecycle_safety as safety

UNIT = "uniform-cap-only-v1-render-20261020t010203-abcdef12.scope"
PREP_UNIT = "vcc-mock-def-full-prep-uco-full-20261020010203.scope"


class FakePower:
    def __init__(self):
        self.sleep = 180
        self.actions = []
    def snapshot(self, scheme=None):
        return {"scheme_guid": "SYNTHETIC", "active_guid": "SYNTHETIC",
                "sleep_ac_seconds": self.sleep, "sleep_dc_seconds": 60,
                "hibernate_ac_seconds": 0, "hibernate_dc_seconds": 60,
                "lid_ac": 0, "lid_dc": 1}
    def set_ac_sleep(self, scheme, seconds):
        self.actions.append(("set", seconds)); self.sleep = seconds
    def restore_snapshot(self, captured):
        self.actions.append(("restore", captured["sleep_ac_seconds"]))
        self.sleep = captured["sleep_ac_seconds"]
        return self.snapshot()


class ScopeFixture:
    def __init__(self, *, recover="stop", query_unknown=False):
        self.active = True
        self.commands = []
        self.recover = recover
        self.query_unknown = query_unknown
    def reader(self, unit):
        if self.query_unknown:
            raise safety.SafetyStop("SYNTHETIC_UNKNOWN")
        return {"LoadState": "loaded", "ActiveState": "active" if self.active else "inactive",
                "ControlGroup": "", "query_returncode": 0}
    def runner(self, command, **kwargs):
        self.commands.append(command)
        if self.recover == "timeout_term" and command[2] == "stop":
            raise subprocess.TimeoutExpired(command, kwargs["timeout"])
        if ((self.recover == "stop" and command[2] == "stop")
                or (self.recover == "timeout_term" and "--signal=SIGTERM" in command)
                or (self.recover == "kill" and "--signal=SIGKILL" in command)):
            self.active = False
        return types.SimpleNamespace(returncode=0 if not self.active else 1)
    def clean(self, gate, unit=UNIT, **kwargs):
        return safety.cleanup_owned_scope(unit, gate, reader=self.reader, runner=self.runner,
                                           sleep=lambda seconds: None, **kwargs)


class LifecycleTests(unittest.TestCase):
    def setUp(self):
        self.original = launch.load_original_render()
        self.authorization = json.loads((launch.REPORT / "RESOURCE_AUTHORIZATION.json").read_text())

    def guard(self, power, gate, events):
        return safety.temporary_ac_sleep(power, self.authorization, events.append,
                                         original=self.original, gate=gate)

    def test_stop_success_verifies_before_power_restore(self):
        gate = safety.RestoreGate(); power = FakePower(); events = []
        fixture = ScopeFixture()
        with self.guard(power, gate, events):
            gate.pending(UNIT)
            fixture.clean(gate)
            self.assertEqual(power.sleep, 0)
        self.assertFalse(fixture.active)
        self.assertTrue(gate.safe_to_restore)
        self.assertEqual(power.actions, [("set", 0), ("restore", 180)])
        self.assertEqual(len(fixture.commands), 1)

    def test_stop_failure_escalates_term_then_kill_exact_scope(self):
        gate = safety.RestoreGate(); fixture = ScopeFixture(recover="kill")
        receipt = fixture.clean(gate)
        self.assertEqual([c[2] for c in fixture.commands], ["stop", "kill", "kill"])
        self.assertIn("--signal=SIGTERM", fixture.commands[1])
        self.assertIn("--signal=SIGKILL", fixture.commands[2])
        self.assertTrue(all(c[-1] == UNIT for c in fixture.commands))
        self.assertEqual(receipt["status"], "OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY")

    def test_stop_timeout_can_recover_term(self):
        gate = safety.RestoreGate(); fixture = ScopeFixture(recover="timeout_term")
        receipt = fixture.clean(gate)
        self.assertEqual(len(fixture.commands), 2)
        self.assertEqual(receipt["attempts"][0]["failure_type"], "TimeoutExpired")
        self.assertTrue(gate.safe_to_restore)

    def test_all_stop_methods_fail_keeps_sleep0_and_reports_deferred(self):
        gate = safety.RestoreGate(); fixture = ScopeFixture(recover="never")
        power = FakePower(); events = []
        with self.assertRaises(safety.PowerRestoreDeferred):
            with self.guard(power, gate, events):
                gate.pending(UNIT)
                fixture.clean(gate)
        self.assertTrue(fixture.active)
        self.assertFalse(gate.safe_to_restore)
        self.assertEqual(power.actions, [("set", 0)])
        self.assertEqual(power.sleep, 0)
        self.assertEqual(events[-1]["event"], "POWER_RESTORE_DEFERRED_OWNED_SCOPE_NOT_VERIFIED_EMPTY")
        self.assertFalse(any(e["event"] == "POWER_RESTORED_VERIFIED" for e in events))

    def test_unknown_scope_state_also_defers(self):
        gate = safety.RestoreGate(); fixture = ScopeFixture(recover="never", query_unknown=True)
        with self.assertRaises(safety.SafetyStop):
            fixture.clean(gate)
        self.assertFalse(gate.safe_to_restore)
        self.assertEqual(len(fixture.commands), 3)

    def test_collected_empty_scope_requires_no_stop(self):
        gate = safety.RestoreGate()
        reader = lambda unit: {"LoadState": "not-found", "ActiveState": "inactive", "ControlGroup": ""}
        receipt = safety.cleanup_owned_scope(UNIT, gate, reader=reader,
            runner=lambda *a, **k: self.fail("no command for collected empty scope"))
        self.assertEqual(receipt["attempts"], [])
        self.assertTrue(gate.safe_to_restore)

    def test_foreign_scope_never_receives_command(self):
        for unit in ("SAFE.scope", "*.scope", UNIT + ".evil", "uniform-cap-only-v1-render-anything.scope"):
            with self.subTest(unit=unit), self.assertRaises(safety.SafetyStop):
                safety.cleanup_owned_scope(unit, safety.RestoreGate(),
                    runner=lambda *a, **k: self.fail("foreign command"))

    def test_prep_scope_is_supported_without_threshold_changes(self):
        fixture = ScopeFixture(); gate = safety.RestoreGate()
        fixture.clean(gate, unit=PREP_UNIT)
        self.assertEqual(fixture.commands[0][-1], PREP_UNIT)

    def test_remaining_cgroup_procs_block_empty_claim(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary); cg = base / "user.slice" / UNIT; cg.mkdir(parents=True)
            proc_file = cg / "cgroup.procs"; proc_file.write_text("42\n")
            state = {"LoadState": "loaded", "ActiveState": "inactive", "ControlGroup": "/user.slice/" + UNIT,
                     "query_returncode": 0}
            with self.assertRaisesRegex(safety.SafetyStop, "REMAINING_PROCESSES"):
                safety.require_empty(UNIT, state, cgroup_base=base)
            proc_file.write_text("")
            safety.require_empty(UNIT, state, cgroup_base=base)

    def test_driver_exit_does_not_replace_scope_check(self):
        fixture = ScopeFixture(recover="never"); gate = safety.RestoreGate()
        driver = types.SimpleNamespace(poll=lambda: 0)
        with self.assertRaises(safety.SafetyStop):
            fixture.clean(gate, driver=driver)
        self.assertFalse(gate.safe_to_restore)

    def test_only_known_driver_is_terminated_after_scope_empty(self):
        fixture = ScopeFixture(); gate = safety.RestoreGate(); state = {"rc": None, "actions": []}
        def wait(timeout):
            state["actions"].append("wait")
            if state["rc"] is None:
                raise subprocess.TimeoutExpired("SYNTHETIC_DRIVER", timeout)
        def terminate():
            self.assertFalse(fixture.active); state["actions"].append("terminate"); state["rc"] = -15
        driver = types.SimpleNamespace(poll=lambda: state["rc"], wait=wait, terminate=terminate,
                                       kill=lambda: self.fail("kill unnecessary"))
        fixture.clean(gate, driver=driver)
        self.assertEqual(state["actions"], ["wait", "terminate", "wait"])
        self.assertTrue(gate.safe_to_restore)

    def test_sigterm_always_cleans_scope_before_restore(self):
        gate = safety.RestoreGate(); power = FakePower(); events = []; fixture = ScopeFixture()
        with self.assertRaises(self.original.StopRequested):
            with self.guard(power, gate, events):
                gate.pending(UNIT)
                try:
                    os.kill(os.getpid(), signal.SIGTERM)
                finally:
                    fixture.clean(gate)
        self.assertFalse(fixture.active)
        self.assertEqual(power.actions[-1], ("restore", 180))

    def test_repeated_sigterm_during_cleanup_waits_until_empty(self):
        gate = safety.RestoreGate(); power = FakePower(); events = []; fixture = ScopeFixture()
        original_runner = fixture.runner
        def runner(command, **kwargs):
            os.kill(os.getpid(), signal.SIGTERM)
            return original_runner(command, **kwargs)
        with self.assertRaises(self.original.StopRequested):
            with self.guard(power, gate, events):
                gate.pending(UNIT)
                safety.cleanup_owned_scope(UNIT, gate, reader=fixture.reader, runner=runner)
        self.assertTrue(gate.safe_to_restore)
        self.assertFalse(fixture.active)
        self.assertEqual(power.actions[-1], ("restore", 180))

    def test_no_permission_causes_no_power_mutation_or_job(self):
        power = FakePower(); events = []
        with self.assertRaises(self.original.Stop):
            with safety.temporary_ac_sleep(power, {}, events.append,
                                             original=self.original, gate=safety.RestoreGate()):
                self.fail("body must not execute")
        self.assertEqual(power.actions, [])
        self.assertEqual(events, [])

    def test_nonlaunch_failure_restores_original180(self):
        gate = safety.RestoreGate(); power = FakePower(); events = []
        with self.assertRaisesRegex(RuntimeError, "before job"):
            with self.guard(power, gate, events):
                raise RuntimeError("before job")
        self.assertEqual(power.actions, [("set", 0), ("restore", 180)])

    def test_render_proxy_marks_pending_and_preserves_argv(self):
        calls = []; gate = safety.RestoreGate()
        proxy = launch.ScopedSubprocessProxy(types.SimpleNamespace(Popen=lambda *a, **k: calls.append((a, k))), gate)
        command = ["systemd-run", "--user", "--scope", "--unit", UNIT,
                   "-p", "MemoryMax=23G", "-p", "MemorySwapMax=8G", "--", "SYNTHETIC"]
        proxy.Popen(command, cwd="SYNTHETIC", stdout="SYNTHETIC")
        self.assertFalse(gate.safe_to_restore)
        self.assertIs(calls[0][0][0], command)
        self.assertEqual(gate.scope_unit, UNIT)

    def test_render_check_only_has_no_power_or_scope_calls(self):
        module = launch.load_original_render()
        with tempfile.TemporaryDirectory() as temporary:
            here = Path(temporary)
            args = argparse.Namespace(attempt_dir=here / "check", authorization=launch.REPORT / "RESOURCE_AUTHORIZATION.json",
                                      execute=False)
            with mock.patch.object(module, "HERE", here), \
                 mock.patch.object(module, "verify_inputs", return_value=({}, {})), \
                 mock.patch.object(module, "sha", return_value="SYNTHETIC"), \
                 mock.patch.object(module, "WindowsPower", side_effect=AssertionError("real power forbidden")), \
                 mock.patch.object(module, "other_heavy_processes", side_effect=AssertionError("job preflight forbidden")):
                rc = launch.run_render(args, module=module)
            self.assertEqual(rc, 0)
            receipt = json.loads((args.attempt_dir / "SAFETY_V2_RESULT.json").read_text())
            self.assertFalse(receipt["real_execute_requested"])
            self.assertEqual(receipt["cleanup_status"], "NO_SCOPE_LAUNCHED")

    def test_original_heavy_guard_and_science_source_remain_unchanged(self):
        module = launch.load_original_render()
        heavy = module.other_heavy_processes
        launch.configure_render(module)
        self.assertIs(module.other_heavy_processes, heavy)
        prep = launch.load_original_prep()
        old_parse = prep.cp.parse_dryrun
        old_execute = prep.cp.execute
        launch.configure_prep(prep)
        self.assertIs(prep.cp.parse_dryrun, old_parse)
        self.assertIs(prep.cp.execute, old_execute)
        self.assertEqual(prep.cp.sha(prep.cp.WATCHDOG), prep.cp.WATCHDOG_SHA)

    def prep_integration(self, *, recover="stop", failure=None, config=True):
        module = launch.configure_prep(launch.load_original_prep())
        gate = module._safety_v2_gate; power = FakePower(); events = []
        fixture = ScopeFixture(recover=recover)
        helper = launch.load_original_render()
        actual_cleanup = safety.cleanup_owned_scope
        def cleanup(unit, guard, **kwargs):
            return actual_cleanup(unit, guard, reader=fixture.reader, runner=fixture.runner,
                                  sleep=lambda seconds: None, **kwargs)
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary); attempt = root / "outer"; attempt.mkdir()
            run = root / "candidate"; run.mkdir()
            def executor(request_path):
                if config:
                    target = run / "prep_watch" / "full" / "launch_config.json"
                    target.parent.mkdir(parents=True)
                    target.write_text(json.dumps({"unit": PREP_UNIT.removesuffix(".scope")}))
                if failure == "SIGTERM":
                    os.kill(os.getpid(), signal.SIGTERM)
                elif failure:
                    raise RuntimeError(failure)
                return {"status": "PASS"}
            with mock.patch.object(module.cp, "RUN", run), \
                 mock.patch.object(safety, "cleanup_owned_scope", side_effect=cleanup):
                try:
                    result = module.controlled_prep(helper, power, self.authorization,
                        {"mode": "full", "prediction_sha256": "a" * 64}, attempt, events.append,
                        executor=executor, preflight_builder=lambda *args: {"status": "PASS"})
                    error = None
                except BaseException as caught:
                    result, error = None, caught
        return result, error, power, gate, fixture, events

    def test_prep_v2_normal_cleanup_and_restore(self):
        result, error, power, gate, fixture, events = self.prep_integration()
        self.assertIsNone(error)
        self.assertEqual(result["status"], "PASS")
        self.assertFalse(fixture.active)
        self.assertEqual(power.actions[-1], ("restore", 180))
        self.assertEqual([e["event"] for e in events][-2:],
                         ["PREP_SCOPE_CLEANUP_BEFORE_POWER_RESTORE", "POWER_RESTORED_VERIFIED"])

    def test_prep_v2_failed_cleanup_defers_restore(self):
        result, error, power, gate, fixture, events = self.prep_integration(recover="never")
        self.assertIsInstance(error, safety.PowerRestoreDeferred)
        self.assertTrue(fixture.active)
        self.assertEqual(power.actions, [("set", 0)])
        self.assertFalse(gate.safe_to_restore)

    def test_prep_v2_executor_failure_before_launch_restores(self):
        result, error, power, gate, fixture, events = self.prep_integration(failure="before launch", config=False)
        self.assertIsInstance(error, RuntimeError)
        self.assertEqual(fixture.commands, [])
        self.assertEqual(gate.cleanup_status, "NO_PREP_LAUNCH_CONFIG_CREATED")
        self.assertEqual(power.actions[-1], ("restore", 180))

    def test_prep_v2_sigterm_stops_scope_and_restores(self):
        result, error, power, gate, fixture, events = self.prep_integration(failure="SIGTERM")
        self.assertEqual(type(error).__name__, "StopRequested")
        self.assertFalse(fixture.active)
        self.assertTrue(gate.safe_to_restore)
        self.assertEqual(power.actions[-1], ("restore", 180))

    def render_integration(self, *, recover="stop", signal_during_popen=False):
        module = launch.load_original_render()
        power = FakePower(); fixture = ScopeFixture(recover=recover)
        actual_cleanup = safety.cleanup_owned_scope
        def cleanup(unit, guard, **kwargs):
            return actual_cleanup(unit, guard, reader=fixture.reader, runner=fixture.runner,
                                  sleep=lambda seconds: None, **kwargs)
        def popen(command, **kwargs):
            receipt = Path(command[command.index("--receipt") + 1])
            receipt.write_text(json.dumps({"status": "PASS_BEFORE_EXEC", "render_exec_attempted": True}))
            if signal_during_popen:
                os.kill(os.getpid(), signal.SIGTERM)
            return types.SimpleNamespace(poll=lambda: 0, returncode=0)
        fake_subprocess = types.SimpleNamespace(Popen=popen, STDOUT=subprocess.STDOUT,
            run=lambda *args, **kwargs: types.SimpleNamespace(returncode=0, stdout="", stderr=""))
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = argparse.Namespace(attempt_dir=root / "attempt", authorization=launch.REPORT / "RESOURCE_AUTHORIZATION.json",
                                      execute=True)
            with mock.patch.object(module, "HERE", root), \
                 mock.patch.object(module, "verify_inputs", return_value=({"run_dir": str(root)}, {"metadata_sha256": "a" * 64})), \
                 mock.patch.object(module, "sha", return_value="SYNTHETIC"), \
                 mock.patch.object(module, "WindowsPower", return_value=power), \
                 mock.patch.object(module, "ac_online", return_value=1), \
                 mock.patch.object(module, "reboot_state", return_value={}), \
                 mock.patch.object(module, "other_heavy_processes", return_value=[]), \
                 mock.patch.object(module, "preflight", return_value={"status": "PASS"}), \
                 mock.patch.object(module.shutil, "disk_usage", return_value=types.SimpleNamespace(free=200 * 2**30)), \
                 mock.patch.object(module, "subprocess", fake_subprocess), \
                 mock.patch.object(safety, "cleanup_owned_scope", side_effect=cleanup):
                result_code = launch.run_render(args, module=module)
            receipt = json.loads((args.attempt_dir / "RENDER_RECEIPT.json").read_text())
            v2_receipt = json.loads((args.attempt_dir / "SAFETY_V2_RESULT.json").read_text())
        return result_code, receipt, v2_receipt, power, fixture

    def test_original_render_main_v2_normal_cleanup(self):
        code, receipt, v2, power, fixture = self.render_integration()
        self.assertEqual(code, 0)
        self.assertEqual(receipt["status"], "RENDER_PROCESS_EXITED_0_PENDING_OUTPUT_AUDIT")
        self.assertFalse(fixture.active)
        self.assertTrue(v2["safe_to_restore"])
        self.assertEqual(power.actions[-1], ("restore", 180))

    def test_original_render_main_v2_cleanup_failure_defers_restore(self):
        code, receipt, v2, power, fixture = self.render_integration(recover="never")
        self.assertEqual(code, 1)
        self.assertEqual(receipt["status"], "STOP_RENDER_REVIEW")
        self.assertEqual(receipt["failure_type"], "PowerRestoreDeferred")
        self.assertTrue(v2["power_restore_deferred"])
        self.assertTrue(fixture.active)
        self.assertEqual(power.actions, [("set", 0)])

    def test_original_render_main_sigterm_before_popen_returns_stops_scope(self):
        code, receipt, v2, power, fixture = self.render_integration(signal_during_popen=True)
        self.assertEqual(code, 1)
        self.assertEqual(receipt["failure_type"], "StopRequested")
        self.assertFalse(fixture.active)
        self.assertTrue(v2["safe_to_restore"])
        self.assertEqual(power.actions[-1], ("restore", 180))


if __name__ == "__main__":
    unittest.main()
