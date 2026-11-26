"""Tiny stdlib tests; no real prep, network, credentials, or scope launches."""
import ast
import builtins
import copy
import hashlib
import inspect
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest import mock

import candidate_prep as cp


CLI = Path("/home/user/.local/share/uv/tools/vcc-cli/lib/python3.11/site-packages/vcc/cli.py")
SYNTHETIC_LOG = """This prediction has 2,397,716,529 stored entries (6,660 per cell); packaging it may need about 61 GiB of RAM.
✓ dry run — no .vcc written
  cells:         360000
  genes:         18533  (encoding: float32)
  contexts:      column 'context' → A=120000, B=120000, C=120000
  targets:       verified against the official list
"""


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.run = self.root / "candidate/run"
        self.run.mkdir(parents=True)
        self.plan = self.root / "plan.yaml"
        self.plan.write_text("synthetic-plan: true\n")
        self.plan.chmod(0o444)
        self.bundle = self.root / "bundle"
        self.bundle.mkdir()
        (self.bundle / "gene_names.csv").write_text("synthetic_gene\n")
        (self.bundle / "pert_counts.csv").write_text("synthetic_target\n")
        self.paths = cp.Paths(worktree=self.root / "candidate", run=self.run,
                              plan=self.plan, plan_sha=cp.sha(self.plan), bundle=self.bundle,
                              genes_sha=cp.sha(self.bundle / "gene_names.csv"),
                              perts_sha=cp.sha(self.bundle / "pert_counts.csv"))
        self.pred = self.run / "prediction.h5ad"
        self.pred.write_bytes(b"SYNTHETIC ONLY NOT H5AD")
        self.pred_sha = cp.sha(self.pred)
        self.counter = 0
        self.resource = {"status": "PASS", "for_mode": "dryrun", "prediction_sha256": self.pred_sha,
                         "swap_free_bytes": 45 * cp.GIB, "disk_free_bytes": 100 * cp.GIB,
                         "disk_over_200gb_boundary_recorded": True,
                         **{k: True for k in ("ac_online_60s", "sleep_on_ac_never",
                            "lid_close_on_ac_do_nothing", "no_reboot_pending", "no_other_heavy_process",
                            "sufficient_disk", "cgroup_psi_available", "fresh_live_check")}}
        self.authz = {"schema": "uniform_cap_render_authorization/1",
                      "explicit_user_approval": True, "plan_sha256": self.paths.plan_sha,
                      "candidate": "uniform-cap-only-v1", "approved_actions": ["candidate_prep"],
                      "approval_evidence": "SYNTHETIC_TEST_ONLY",
                      "prep": {"MemoryMax": "uncapped", "MemorySwapMax": "uncapped",
                               "OOMPolicy": "continue", "watchdog_source_sha256": cp.WATCHDOG_SHA}}
        passed = {"status": "PASS", "prediction_sha256": self.pred_sha}
        self.request = {"candidate": "uniform-cap-only-v1", "mode": "dryrun",
                        "plan_path": str(self.plan), "plan_sha256": self.paths.plan_sha,
                        "prediction_path": str(self.pred), "prediction_sha256": self.pred_sha,
                        "input_audit": self.ref({"status": "PASS"}),
                        "render_audit": self.ref(passed), "one_variable_audit": self.ref(passed),
                        "resource_authorization": self.ref(self.authz),
                        "resource_preflight": self.ref(self.resource)}

    def ref(self, value):
        self.counter += 1
        p = self.root / f"receipt_{self.counter}.json"
        p.write_text(json.dumps(value))
        return {"path": str(p), "sha256": cp.sha(p)}

    def validate(self, request=None):
        return cp.validate_request(request or self.request, self.paths)

    def test_account_and_quota_are_not_build_gates(self):
        self.request.update(account="UNKNOWN", quota="UNKNOWN", token=None, persistent_login=False)
        result = self.validate()
        self.assertFalse(result["auth_required"])
        self.assertFalse(result["submission_authorized_by_this_wrapper"])
        self.assertEqual(result["account"], "UNKNOWN")

    def test_execute_refuses_missing_audit_before_scope_or_output_creation(self):
        request = copy.deepcopy(self.request)
        del request["one_variable_audit"]
        path = self.root / "request.json"; path.write_text(json.dumps(request))
        with mock.patch.object(cp.subprocess, "Popen", side_effect=AssertionError("scope launch")), \
             mock.patch.object(cp.subprocess, "call", side_effect=AssertionError("scope launch")):
            with self.assertRaises(cp.Refusal): cp.execute(path, self.paths)
        self.assertFalse((self.run / "prep_watch").exists())

    def test_scope_child_denies_actual_cap_before_exec(self):
        request_path = self.root / "request.json"
        request_path.write_text(json.dumps(self.request))
        config = {"mode": "dryrun", "prediction_path": str(self.pred),
                  "request_path": str(request_path), "request_sha256": cp.sha(request_path),
                  "prep_argv": cp.prep_argv(self.pred, "dryrun", self.paths),
                  "plan_sha256": self.paths.plan_sha, "unit": "vcc-mock-def-full-prep-uco-test"}
        config_path = self.run / "config.json"; config_path.write_text(json.dumps(config))
        with mock.patch.object(cp, "Paths", return_value=self.paths), \
             mock.patch.object(cp, "PLAN", self.plan), \
             mock.patch.object(cp, "PLAN_SHA", self.paths.plan_sha), \
             mock.patch.object(cp, "effective_scope_snapshot", side_effect=cp.Refusal("EFFECTIVE_SCOPE_CAPPED")), \
             mock.patch.object(cp.os, "execve", side_effect=AssertionError("prep exec")):
            with self.assertRaisesRegex(cp.Refusal, "CAPPED"): cp.scope_child(config_path)

    def test_scope_child_request_tamper_denied_before_exec(self):
        config = {"mode": "dryrun", "prediction_path": str(self.pred),
                  "request_path": str(self.plan), "request_sha256": "0" * 64}
        config_path = self.run / "config.json"; config_path.write_text(json.dumps(config))
        with mock.patch.object(cp, "Paths", return_value=self.paths), \
             mock.patch.object(cp.os, "execve", side_effect=AssertionError("prep exec")):
            with self.assertRaisesRegex(cp.Refusal, "REQUEST_HASH_MISMATCH"): cp.scope_child(config_path)

    def test_missing_or_failed_audits_refused(self):
        for key in ("input_audit", "render_audit", "one_variable_audit"):
            with self.subTest(key=key):
                r = copy.deepcopy(self.request)
                del r[key]
                with self.assertRaises(cp.Refusal): self.validate(r)
                r[key] = self.ref({"status": "FAIL", "prediction_sha256": self.pred_sha})
                with self.assertRaises(cp.Refusal): self.validate(r)

    def test_audit_from_different_prediction_refused(self):
        self.request["render_audit"] = self.ref({"status": "PASS", "prediction_sha256": "0" * 64})
        with self.assertRaisesRegex(cp.Refusal, "IDENTITY_MISMATCH"): self.validate()

    def test_receipt_tamper_refused(self):
        Path(self.request["render_audit"]["path"]).write_text("{}")
        with self.assertRaisesRegex(cp.Refusal, "HASH_MISMATCH"): self.validate()

    def test_prediction_tamper_refused(self):
        self.pred.write_bytes(b"changed")
        with self.assertRaisesRegex(cp.Refusal, "PREDICTION_HASH_MISMATCH"): self.validate()

    def test_plan_write_bit_refused(self):
        self.plan.chmod(0o644)
        with self.assertRaisesRegex(cp.Refusal, "WRITABLE"): self.validate()

    def test_plan_wrong_hash_refused(self):
        self.request["plan_sha256"] = "0" * 64
        with self.assertRaisesRegex(cp.Refusal, "FROZEN_PLAN"): self.validate()

    def test_foreign_or_symlinked_prediction_refused(self):
        foreign = self.root / "elsewhere.h5ad"
        foreign.write_bytes(b"foreign")
        self.pred.unlink()
        self.pred.symlink_to(foreign)
        with self.assertRaisesRegex(cp.Refusal, "OUTSIDE_CANDIDATE"): self.validate()

    def test_explicit_resource_approval_and_original_limits_required(self):
        for mutation in ({"explicit_user_approval": False}, {"approved_actions": []},
                         {"candidate": "other"}, {"plan_sha256": "0" * 64},
                         {"prep": {"MemoryMax": "6G", "MemorySwapMax": "2G"}},
                         {"prep": []}):
            with self.subTest(mutation=mutation):
                a = copy.deepcopy(self.authz); a.update(mutation)
                self.request["resource_authorization"] = self.ref(a)
                with self.assertRaisesRegex(cp.Refusal, "RESOURCE_POLICY_REVIEW"): self.validate()

    def test_preflight_missing_power_or_reboot_proof_refused(self):
        for key in ("ac_online_60s", "sleep_on_ac_never", "lid_close_on_ac_do_nothing",
                    "no_reboot_pending", "no_other_heavy_process", "cgroup_psi_available"):
            for value in (False, None, "UNKNOWN"):
                with self.subTest(key=key, value=value):
                    p = copy.deepcopy(self.resource); p[key] = value
                    self.request["resource_preflight"] = self.ref(p)
                    with self.assertRaises(cp.Refusal): self.validate()

    def test_original_swap_and_disk_boundaries(self):
        self.validate()
        for key, low in (("swap_free_bytes", 45 * cp.GIB - 1), ("disk_free_bytes", 100 * cp.GIB - 1)):
            with self.subTest(key=key):
                p = copy.deepcopy(self.resource); p[key] = low
                self.request["resource_preflight"] = self.ref(p)
                with self.assertRaises(cp.Refusal): self.validate()

    def test_unknown_boolean_nan_resources_stop(self):
        for value in (None, True, float("nan"), float("inf"), "48GiB"):
            with self.subTest(value=value):
                p = copy.deepcopy(self.resource); p["swap_free_bytes"] = value
                self.request["resource_preflight"] = self.ref(p)
                with self.assertRaises(cp.Refusal): self.validate()

    def test_nonempty_tmp_and_existing_output_refused(self):
        self.paths.tmp.mkdir(); (self.paths.tmp / "partial").write_text("partial")
        with self.assertRaisesRegex(cp.Refusal, "TMP_NOT_EMPTY"): self.validate()
        (self.paths.tmp / "partial").unlink()
        self.paths.output.write_text("old artifact")
        with self.assertRaisesRegex(cp.Refusal, "ALREADY_EXISTS"): self.validate()

    def test_full_requires_same_prediction_dryrun_pass(self):
        self.request["mode"] = "full"
        p = copy.deepcopy(self.resource); p["for_mode"] = "full"
        self.request["resource_preflight"] = self.ref(p)
        with self.assertRaises(cp.Refusal): self.validate()
        dry = {"status": "PASS", "mode": "dryrun", "prediction_sha256": self.pred_sha,
               "plan_sha256": self.paths.plan_sha, "watchdog_sha256": self.paths.watchdog_sha,
               "resource_gate": {"status": "PASS"}}
        self.request["dryrun_receipt"] = self.ref(dry)
        self.assertIn("-o", self.validate()["prep_argv"])
        dry["resource_gate"]["status"] = "STOP_RESOURCE_REVIEW"
        self.request["dryrun_receipt"] = self.ref(dry)
        with self.assertRaises(cp.Refusal): self.validate()

    def test_argv_is_prep_only_unchanged_defaults(self):
        args = self.validate()["prep_argv"]
        self.assertEqual(args[1], "prep")
        self.assertEqual(args[-1], "--dry-run")
        for forbidden in ("submit", "login", "--force", "--no-verify-targets", "--no-require-counts"):
            self.assertNotIn(forbidden, args)

    def test_receipts_are_never_overwritten(self):
        p = self.root / "exclusive.json"
        cp.write_new(p, {"value": 1})
        with self.assertRaises(FileExistsError): cp.write_new(p, {"value": 2})
        self.assertEqual(json.loads(p.read_text())["value"], 1)

    def test_original_watchdog_hash_thresholds_and_function_unchanged(self):
        attempt = self.run / "fake_watch"; attempt.mkdir()
        module = cp.load_watchdog(self.paths, attempt, "vcc-mock-def-full-prep-uco-test")
        self.assertEqual(cp.sha(cp.WATCHDOG), cp.WATCHDOG_SHA)
        self.assertEqual({k: getattr(module, k) for k in cp.THRESHOLDS}, cp.THRESHOLDS)
        raw = types.ModuleType("original_comparison")
        raw.__file__ = str(cp.WATCHDOG)
        exec(compile(cp.WATCHDOG.read_bytes(), str(cp.WATCHDOG), "exec"), raw.__dict__)
        self.assertEqual(module.a2_watch.__code__.co_code, raw.a2_watch.__code__.co_code)
        self.assertEqual(module.a2_watch.__code__.co_consts, raw.a2_watch.__code__.co_consts)
        for key, value in vars(module).items():
            if isinstance(value, Path): self.assertFalse(cp.within(value, cp.SAFE), key)

    def test_only_candidate_files_feed_filesystem_progress_observers(self):
        attempt = self.run / "fake_watch"; attempt.mkdir()
        module = cp.load_watchdog(self.paths, attempt, "vcc-mock-def-full-prep-uco-test")
        self.paths.tmp.mkdir(); (self.paths.tmp / "chunk").write_bytes(b"12345")
        self.paths.output.write_bytes(b"123")
        Path(str(self.paths.output) + ".prep.log").write_bytes(b"1234567")
        self.assertEqual(module.preptmp_stats(), (5, 1))
        self.assertEqual(module.fs_marker(), ((7, -1, 3, 5), 1))

    def test_scope_view_cannot_observe_or_stop_other_candidate(self):
        app = self.root / "cgroups"; app.mkdir()
        name = "vcc-mock-def-full-prep-uco-test.scope"
        (app / name).mkdir()
        (app / "vcc-mock-def-full-prep-SAFE.scope").mkdir()
        view = cp.CandidateScopeView(app, name)
        self.assertEqual(view.glob("vcc-mock-def-full-prep-*.scope"), [app / name])
        self.assertEqual(view.glob("vcc-mockdef-J-prep-attempt2-*.scope"), [])

    def test_wrong_watchdog_bytes_stop_before_execution(self):
        bad = self.root / "wrong_watchdog.py"; bad.write_text("raise AssertionError('must not execute')")
        p = cp.Paths(watchdog=bad)
        with self.assertRaisesRegex(cp.Refusal, "WATCHDOG_HASH_MISMATCH"):
            cp.load_watchdog(p, self.run, "vcc-mock-def-full-prep-uco-test")

    def test_actual_scope_guard_all_ancestors_uncapped(self):
        cg = self.root / "cg"; leaf = cg / "user.slice/prep.scope"; leaf.mkdir(parents=True)
        for path in (leaf, leaf.parent):
            (path / "memory.max").write_text("max")
            (path / "memory.swap.max").write_text("max")
        snapshot = cp.effective_scope_snapshot(cg, "0::/user.slice/prep.scope\n")
        self.assertEqual(snapshot["effective_memory_max"], "max")
        (leaf.parent / "memory.swap.max").write_text(str(2 * cp.GIB))
        with self.assertRaisesRegex(cp.Refusal, "CAPPED"):
            cp.effective_scope_snapshot(cg, "0::/user.slice/prep.scope\n")

    def test_actual_scope_unknown_or_path_escape_refused(self):
        cg = self.root / "cg"; cg.mkdir()
        for membership in ("no unified membership", "0::/../escape", "0::/missing"):
            with self.subTest(membership=membership), self.assertRaises(cp.Refusal):
                cp.effective_scope_snapshot(cg, membership)

    def test_environment_is_constructed_without_reading_ambient_values(self):
        class NoReadEnvironment(dict):
            def __getitem__(self, key): raise AssertionError("ambient read")
            def get(self, *args): raise AssertionError("ambient read")
            def __iter__(self): raise AssertionError("ambient iteration")
            def keys(self): raise AssertionError("ambient iteration")
            def copy(self): raise AssertionError("ambient copy")
        with mock.patch.object(cp.os, "environ", NoReadEnvironment()):
            env = cp.minimal_env(self.paths.tmp)
        self.assertNotIn("VCC_TOKEN", env)
        self.assertNotIn("VCC_PROFILE", env)
        self.assertEqual(env["TMPDIR"], str(self.paths.tmp))


class DryrunParsing(unittest.TestCase):
    def test_nominal61gib(self):
        gate = cp.parse_dryrun(SYNTHETIC_LOG)
        self.assertEqual(gate["status"], "PASS")
        self.assertEqual(gate["stored_entries"], 2397716529)

    def test_exact_boundaries_pass(self):
        text = SYNTHETIC_LOG.replace("2,397,716,529", "2,520,000,000").replace("61 GiB", "64 GiB")
        self.assertEqual(cp.parse_dryrun(text)["status"], "PASS")

    def test_either_limit_exceeded_stops(self):
        for text in (SYNTHETIC_LOG.replace("61 GiB", "64.000001 GiB"),
                     SYNTHETIC_LOG.replace("2,397,716,529", "2,520,000,001")):
            with self.subTest(text=text): self.assertEqual(cp.parse_dryrun(text)["status"], "STOP_RESOURCE_REVIEW")

    def test_missing_ambiguous_or_malformed_resource_numbers_refused(self):
        for text in (SYNTHETIC_LOG.replace("61 GiB", "UNKNOWN GiB"), SYNTHETIC_LOG * 2,
                     SYNTHETIC_LOG.replace("61 GiB", "1..2 GiB"),
                     SYNTHETIC_LOG.replace("61 GiB", "0 GiB"),
                     SYNTHETIC_LOG.replace("2,397,716,529", "0")):
            with self.subTest(text=text), self.assertRaises(cp.Refusal): cp.parse_dryrun(text)

    def test_wrong_panel_shape_or_unverified_targets_refused(self):
        for before, after in (("A=120000, B=120000, C=120000", "D=120000, E=120000, F=120000"),
                              ("360000", "900"), ("18533", "100"),
                              ("verified against the official list", "NOT verified")):
            with self.subTest(before=before), self.assertRaises(cp.Refusal):
                cp.parse_dryrun(SYNTHETIC_LOG.replace(before, after))


class InstalledCliUnauthenticatedRoute(unittest.TestCase):
    def test_cli_callback_and_prep_run_without_auth_import_or_network(self):
        tree = ast.parse(CLI.read_text())
        selected = []
        for node in tree.body:
            if isinstance(node, ast.FunctionDef) and node.name in {"cli", "prep"}:
                node.decorator_list = []; selected.append(node)
        self.assertEqual({n.name for n in selected}, {"cli", "prep"})
        calls = []
        def run_prep(**kw): calls.append(kw); return object()
        def import_only_prep(name, globals=None, locals=None, fromlist=(), level=0):
            if name == "__future__":
                return builtins.__import__(name, globals, locals, fromlist, level)
            if name == "vcc" and fromlist == ("prep",):
                return types.SimpleNamespace(prep=types.SimpleNamespace(run_prep=run_prep))
            raise AssertionError("Unexpected import on unauthenticated route: " + name)
        bindings = dict(vars(builtins)); bindings["__import__"] = import_only_prep
        ctx = types.SimpleNamespace(obj={}, ensure_object=lambda cls: None,
                                    exit=lambda code: (_ for _ in ()).throw(AssertionError(code)))
        ns = {"__builtins__": bindings, "click": types.SimpleNamespace(UsageError=ValueError),
              "_echo_prep_result": lambda result, as_json: None}
        code = ast.Module(body=[ast.ImportFrom(module="__future__", names=[ast.alias(name="annotations")], level=0)] + selected, type_ignores=[])
        compiled = compile(ast.fix_missing_locations(code), str(CLI), "exec")
        exec(compiled, ns)
        ns["cli"](ctx, False, None, None)
        kw = dict(ctx=ctx, input_arg="SYNTHETIC.h5ad", input_opt=None, genes="synthetic_genes.csv",
                  perts="synthetic_perts.csv", verify_targets=True, check_cell_counts=True,
                  cells_per_pert=400, output=None, pert_col="target_gene", celltype_col=None,
                  ntc_name="non-targeting", output_pert_col="target_gene", output_celltype_col="celltype",
                  context_col="context", contexts="A,B,C", encoding="32", allow_discrete=False,
                  require_counts=True, reject_controls=True, expected_gene_dim=18533,
                  max_cell_dim=400000, max_nnz=-1, max_counts_per_cell=1000000,
                  dry_run=True, force=False, json_output=False)
        ns["prep"](**kw)
        self.assertEqual(len(calls), 1)
        self.assertTrue(calls[0]["dry_run"])
        self.assertEqual(calls[0]["required_contexts"], ("A", "B", "C"))

    def test_no_auth_import_in_local_prep_dependencies(self):
        for name in ("prep", "sizing", "vccfile"):
            path = CLI.parent / (name + ".py")
            tree = ast.parse(path.read_text())
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom):
                    self.assertNotIn(node.module, {"vcc.auth", "vcc.api", "httpx", "requests"})
                    if node.module == "vcc":
                        self.assertFalse({a.name for a in node.names} & {"auth", "api"})


if __name__ == "__main__":
    unittest.main()
