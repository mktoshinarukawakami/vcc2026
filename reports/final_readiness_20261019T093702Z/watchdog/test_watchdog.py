"""Synthetic rule-boundary and failure tests; no external modules or processes."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from watchdog_rules import (
    load_ruleset, canonical_sha256, EXPECTED_RULESET_SHA256, SnapshotError,
    IDENTITY_CHECKS, COMPLETION_CHECKS, evaluate_prestart, evaluate_running,
    evaluate_completion,
)
from resource_policy import audit_resource_plan

GIB = 2 ** 30


def prestart():
    return dict(identity_checks=dict.fromkeys(IDENTITY_CHECKS, True),
                ac_online=True, sleep_on_ac_never=True, reboot_pending=False,
                cgroup_psi_available=True, no_other_heavy_process=True,
                output_path_empty=True, preptmp_empty=True,
                swap_free_bytes=45 * GIB, disk_free_bytes=80 * GIB)


def sample(t=0, **kw):
    value = dict(wall_s=100000 + t, monotonic_s=t, swap_total_bytes=64 * GIB,
                 swap_free_bytes=50 * GIB, mem_available_bytes=3 * GIB,
                 ac_online=True, sleep_on_ac_never=True, reboot_pending=False,
                 scope_present=True, journal_oom=False, journal_clock_jump=False,
                 process_exit_code=None, psi_full_avg60=0, cgroup_cpu_usec=0,
                 tree_cpu_s=0, scope_swap_peak_bytes=0, tmp_files=1,
                 fs_marker=[1, 2, 3], tree_io=dict.fromkeys(
                     ("rchar", "wchar", "read_bytes", "write_bytes"), 0))
    value.update(kw)
    return value


def completion():
    return dict(wrapper_rc=0, prep_rc=0, state_status="PASS", gate_state="COMPLETE",
                artifact_exists=True, artifact_bytes=1,
                actual_sha256="a" * 64, sidecar_sha256="a" * 64,
                record_sha256="a" * 64, state_sha256="a" * 64,
                checks=dict.fromkeys(COMPLETION_CHECKS, True))


class WatchdogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rules = load_ruleset()

    def run_trace(self, rows, mode="production"):
        return evaluate_running(mode, rows, self.rules)

    def test_same_rules_hash_and_results_for_mock_and_production(self):
        self.assertEqual(canonical_sha256(self.rules), EXPECTED_RULESET_SHA256)
        trace = [sample(), sample(5, journal_oom=True)]
        a, b = self.run_trace(trace, "mock"), self.run_trace(trace)
        self.assertEqual(a["ruleset_sha256"], b["ruleset_sha256"])
        self.assertEqual({k: v for k, v in a.items() if k != "mode"},
                         {k: v for k, v in b.items() if k != "mode"})

    def test_rules_tampering_or_unknown_mode_refused(self):
        rules = deepcopy(self.rules)
        rules["runtime"]["ac_off_stop_gt_s"] = 600
        with self.assertRaises(SnapshotError):
            evaluate_running("production", [sample()], rules)
        with self.assertRaises(SnapshotError):
            self.run_trace([sample()], "typo")

    def test_prestart_exact_swap_and_disk_boundary(self):
        self.assertEqual(evaluate_prestart("production", prestart(), self.rules)["status"], "READY_EVIDENCE_ONLY")
        for field in ("swap_free_bytes", "disk_free_bytes"):
            with self.subTest(field=field):
                row = prestart()
                row[field] -= 1
                self.assertEqual(evaluate_prestart("mock", row, self.rules)["status"], "STOP")

    def test_every_prestart_categorical_gate_can_block(self):
        for field in ("ac_online", "sleep_on_ac_never", "reboot_pending", "cgroup_psi_available",
                      "no_other_heavy_process", "output_path_empty", "preptmp_empty"):
            row = prestart()
            row[field] = not row[field]
            self.assertIn("PRESTART:" + field, evaluate_prestart("production", row, self.rules)["stop_codes"])
        for field in IDENTITY_CHECKS:
            row = prestart()
            row["identity_checks"][field] = False
            self.assertIn("IDENTITY:" + field, evaluate_prestart("mock", row, self.rules)["stop_codes"])

    def test_missing_prestart_evidence_blocks(self):
        row = prestart()
        del row["sleep_on_ac_never"]
        self.assertEqual(evaluate_prestart("production", row, self.rules)["status"], "BLOCK_MONITOR_INPUT")

    def test_runtime_reboot_sleep_low_mem_and_scope_swap_are_observed(self):
        row = sample(reboot_pending=True, sleep_on_ac_never=False,
                     mem_available_bytes=GIB - 1, scope_swap_peak_bytes=4 * GIB + 1)
        result = self.run_trace([row])
        self.assertEqual(result["stop_codes"], [])
        self.assertEqual(set(result["observed_codes"]), {
            "REBOOT_PENDING", "SLEEP_ON_AC_CHANGED_NOT_IN_LEGACY_RUNTIME_LOOP",
            "MEMAVAILABLE_LT_1GIB", "SWAP_GT_4GIB"})

    def test_ac_threshold_is_strict_and_resets(self):
        rows = [sample(t, ac_online=False) for t in range(0, 61, 5)]
        self.assertNotIn("G_AC_LOST", self.run_trace(rows)["stop_codes"])
        self.assertIn("G_AC_LOST", self.run_trace(rows + [sample(61, ac_online=False)])["stop_codes"])
        rows[6]["ac_online"] = True
        self.assertNotIn("G_AC_LOST", self.run_trace(rows + [sample(61, ac_online=False)])["stop_codes"])

    def test_monitor_gap_threshold(self):
        self.assertNotIn("STOP_MONITOR_GAP", self.run_trace([sample(), sample(30)])["stop_codes"])
        self.assertIn("STOP_MONITOR_GAP", self.run_trace([sample(), sample(30.01)])["stop_codes"])

    def test_clock_jump_and_journal(self):
        self.assertNotIn("H_CLOCK_JUMP", self.run_trace([sample(), sample(5, wall_s=100015)])["stop_codes"])
        self.assertIn("H_CLOCK_JUMP", self.run_trace([sample(), sample(5, wall_s=100015.1)])["stop_codes"])
        self.assertIn("H_CLOCK_JUMP_JOURNAL", self.run_trace([sample(journal_clock_jump=True)])["stop_codes"])

    def test_swap_free_threshold_and_ninety_percent(self):
        self.assertNotIn("D_SWAPFREE_LT_8GIB", self.run_trace([sample(swap_free_bytes=8 * GIB)])["stop_codes"])
        self.assertIn("D_SWAPFREE_LT_8GIB", self.run_trace([sample(swap_free_bytes=8 * GIB - 1)])["stop_codes"])
        self.assertIn("C_SWAP_90PCT", self.run_trace([sample(swap_total_bytes=1000, swap_free_bytes=100)])["stop_codes"])
        self.assertNotIn("C_SWAP_90PCT", self.run_trace([sample(swap_total_bytes=1000, swap_free_bytes=101)])["stop_codes"])

    def test_psi_exact_streak_boundary_and_reset(self):
        rows = [sample(t, psi_full_avg60=50) for t in range(0, 301, 5)]
        self.assertNotIn("E_PSI_FULL_AVG60_GE_50_300S", self.run_trace(rows[:-1])["stop_codes"])
        self.assertIn("E_PSI_FULL_AVG60_GE_50_300S", self.run_trace(rows)["stop_codes"])
        rows[30]["psi_full_avg60"] = 49.99
        self.assertNotIn("E_PSI_FULL_AVG60_GE_50_300S", self.run_trace(rows)["stop_codes"])

    def test_psi_unavailable_scope_and_no_scope_fail_closed(self):
        self.assertIn("MONITOR_UNAVAILABLE", self.run_trace([sample(psi_full_avg60=None)])["stop_codes"])
        self.assertEqual(self.run_trace([sample(scope_present=False)])["status"], "BLOCK_MONITOR_INPUT")

    def no_progress_trace(self, growth=0.5 * GIB):
        return [sample(t, swap_free_bytes=50 * GIB - int(growth * t / 1800))
                for t in range(0, 1801, 5)]

    def test_real_no_progress_conjunction_and_exact_growth_boundary(self):
        name = "F_NO_PROGRESS_30MIN_SWAP_GROWING"
        self.assertIn(name, self.run_trace(self.no_progress_trace())["stop_codes"])
        self.assertNotIn(name, self.run_trace(self.no_progress_trace()[:-1])["stop_codes"])
        self.assertNotIn(name, self.run_trace(self.no_progress_trace(0.25 * GIB))["stop_codes"])

    def test_any_cpu_io_or_filesystem_progress_prevents_stall(self):
        name = "F_NO_PROGRESS_30MIN_SWAP_GROWING"
        for field, value in (("cgroup_cpu_usec", 60e6), ("tree_cpu_s", 60),
                             ("fs_marker", [9, 9, 9]), ("tmp_files", 2),
                             ("tree_io", dict(rchar=64 * 2 ** 20, wchar=0, read_bytes=0, write_bytes=0))):
            rows = self.no_progress_trace()
            rows[-1][field] = value
            self.assertNotIn(name, self.run_trace(rows)["stop_codes"], field)

    def test_swap_must_still_grow_in_last_five_minutes(self):
        rows = self.no_progress_trace()
        for row in rows:
            if row["monotonic_s"] >= 1500:
                row["swap_free_bytes"] = rows[300]["swap_free_bytes"]
        self.assertNotIn("F_NO_PROGRESS_30MIN_SWAP_GROWING", self.run_trace(rows)["stop_codes"])

    def test_oom_and_nonzero_or_signal_exit_stop(self):
        self.assertIn("B_JOURNAL_OOM", self.run_trace([sample(journal_oom=True)])["stop_codes"])
        for rc in (-15, 1):
            self.assertIn("PROCESS_EXIT_NONZERO_OR_SIGNAL", self.run_trace([sample(process_exit_code=rc)])["stop_codes"])

    def test_stops_latch_and_no_continuation_after_exit(self):
        self.assertIn("B_JOURNAL_OOM", self.run_trace([sample(journal_oom=True), sample(5)])["stop_codes"])
        self.assertEqual(self.run_trace([sample(process_exit_code=0), sample(5)])["status"], "BLOCK_MONITOR_INPUT")

    def test_missing_nan_bool_numeric_data_does_not_become_healthy(self):
        for bad in (None, float("nan"), float("inf"), True):
            self.assertEqual(self.run_trace([sample(cgroup_cpu_usec=bad)])["status"], "BLOCK_MONITOR_INPUT")
        row = sample()
        del row["process_exit_code"]
        self.assertEqual(self.run_trace([row])["status"], "BLOCK_MONITOR_INPUT")

    def test_completion_requires_exit_zero_COMPLETE_and_agreeing_hashes(self):
        run = self.run_trace([sample(process_exit_code=0)])
        good = evaluate_completion("production", completion(), run, self.rules)
        self.assertEqual(good["status"], "COMPLETE_EVIDENCE_ONLY")
        self.assertFalse(good["launch_or_signal_authorized"])
        for field, value in (("gate_state", "READY_FOR_PREP"), ("state_status", "FAIL"),
                             ("artifact_bytes", 0), ("actual_sha256", "b" * 64),
                             ("record_sha256", None), ("prep_rc", -9), ("wrapper_rc", 1)):
            row = completion()
            row[field] = value
            self.assertNotEqual(evaluate_completion("production", row, run, self.rules)["status"], "COMPLETE_EVIDENCE_ONLY", field)

    def test_every_completion_assertion_is_required(self):
        run = self.run_trace([sample(process_exit_code=0)])
        for key in COMPLETION_CHECKS:
            row = completion()
            row["checks"][key] = False
            self.assertEqual(evaluate_completion("production", row, run, self.rules)["status"], "STOP", key)

    def test_failed_or_unexited_runtime_cannot_claim_complete(self):
        for rows in ([sample()], [sample(journal_oom=True, process_exit_code=0)]):
            run = self.run_trace(rows)
            self.assertEqual(evaluate_completion("production", completion(), run, self.rules)["status"], "STOP")

    def test_input_snapshots_and_rules_are_never_modified(self):
        rows, rules = [sample(), sample(5)], deepcopy(self.rules)
        before = deepcopy((rows, rules))
        evaluate_running("production", rows, rules)
        self.assertEqual((rows, rules), before)


class ResourceTests(unittest.TestCase):
    def setUp(self):
        self.policy = json.loads(Path(__file__).with_name("RESOURCE_POLICY_PENDING_REVIEW.json").read_text())

    def observations(self, historical=False):
        sha = canonical_sha256(self.policy)
        current = self.policy["current_user_ceiling"]
        stages = {}
        for stage in self.policy["required_stages"]:
            limits = self.policy["preserved_safe_envelope"][stage] if historical else current
            stages[stage] = {source: dict(limits, policy_sha256=sha)
                             for source in ("yaml", "launcher", "documentation", "effective_scope")}
        return dict(stages=stages, disk_allocation_decision="APPROVED_BY_HUMAN",
                    watchdog_rules_sha256=EXPECTED_RULESET_SHA256)

    def test_old_safe_envelope_blocks_without_auto_raising_caps(self):
        before = deepcopy(self.policy)
        result = audit_resource_plan(self.policy, self.observations(historical=True))
        self.assertEqual(result["status"], "STOP_RESOURCE_POLICY_REVIEW")
        self.assertTrue(any("EXCEEDS_CURRENT_AUTHORIZATION" in c for c in result["conflicts"]))
        self.assertTrue(any("UNCAPPED_OUTSIDE_CURRENT_AUTHORIZATION" in c for c in result["conflicts"]))
        self.assertIsNone(result["selected_or_increased_limits"])
        self.assertEqual(self.policy, before)

    def test_even_consistent_synthetic_plan_does_not_authorize_launch(self):
        result = audit_resource_plan(self.policy, self.observations())
        self.assertEqual(result["conflicts"], [])
        self.assertEqual(result["status"], "STOP_RESOURCE_POLICY_REVIEW")
        self.assertFalse(result["launch_authorized"])
        self.assertEqual(result["operational_activation"], "NOT_DONE")

    def test_yaml_launcher_doc_scope_divergence_and_wrong_hash_block(self):
        observed = self.observations()
        observed["stages"]["prep"]["launcher"]["memory_max_bytes"] = 23 * GIB
        observed["stages"]["prep"]["documentation"]["policy_sha256"] = "0" * 64
        result = audit_resource_plan(self.policy, observed)
        self.assertIn("prep:YAML_LAUNCHER_DOC_SCOPE_CONFLICT", result["conflicts"])
        self.assertIn("prep:documentation:SOURCE_OF_TRUTH_NOT_WIRED", result["conflicts"])

    def test_unknown_scope_disk_or_stage_cannot_pass(self):
        observed = self.observations()
        del observed["stages"]["render"]["effective_scope"]
        observed["disk_allocation_decision"] = "UNKNOWN"
        result = audit_resource_plan(self.policy, observed)
        self.assertIn("render:effective_scope:UNKNOWN_LIMITS", result["conflicts"])
        self.assertIn("DISK_ALLOCATION_REVIEW_PENDING", result["conflicts"])

    def test_malformed_limits_return_structured_stop_not_hashability_exception(self):
        # A reviewer found lists/dicts were marked INVALID and then placed in
        # a set comparison anyway. Invalid evidence must remain a structured
        # refusal for either cap field, without selecting any replacement.
        for name, bad in (("list", []), ("dict", {}), ("bool", True),
                          ("NaN", float("nan")), ("Inf", float("inf"))):
            for key in ("memory_max_bytes", "memory_swap_max_bytes"):
                with self.subTest(type=name, key=key):
                    observed = self.observations()
                    observed["stages"]["render"]["launcher"][key] = bad
                    policy_before = deepcopy(self.policy)
                    result = audit_resource_plan(self.policy, observed)
                    self.assertEqual(result["status"], "STOP_RESOURCE_POLICY_REVIEW")
                    self.assertIn(f"render:launcher:{key}:INVALID", result["conflicts"])
                    self.assertFalse(result["launch_authorized"])
                    self.assertIsNone(result["selected_or_increased_limits"])
                    self.assertEqual(self.policy, policy_before)


if __name__ == "__main__":
    unittest.main()
