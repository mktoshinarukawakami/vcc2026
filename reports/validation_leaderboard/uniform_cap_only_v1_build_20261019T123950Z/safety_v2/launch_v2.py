"""Append-only V2 lifecycle wrapper around SHA-pinned original candidate launchers.

CLI: launch_v2.py render|prep <same original flags>. No auth, submit or upload.
Only cleanup and temporary-power lifecycle are overridden. Original model argv,
resource limits, watchdog, thresholds and heavy-process guard remain unchanged.
"""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import lifecycle_safety as safety

HERE = Path(__file__).resolve().parent
REPORT = HERE.parent
PINS = {
    "render_readiness/render_launcher.py": "e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003",
    "prep_readiness/candidate_prep.py": "1fee296ba5fc3824679779d7a3057dc2831b41762e4f35a0f0cfd320f8384df3",
    "prep_readiness/prep_controller.py": "aa4715fea9fa9fe7d1db1966908869914d06f00ebda472c33dabb6908eb579a4",
}


def sha(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_pinned(relative, name):
    path = REPORT / relative
    safety.require(sha(path) == PINS[relative], "ORIGINAL_LAUNCHER_SOURCE_PIN_MISMATCH:" + relative)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_original_render():
    return load_pinned("render_readiness/render_launcher.py", "uniform_cap_safety_v2_original_render")


def load_original_prep():
    load_pinned("prep_readiness/candidate_prep.py", "candidate_prep")
    return load_pinned("prep_readiness/prep_controller.py", "uniform_cap_safety_v2_original_prep")


class ScopedSubprocessProxy:
    """Mark the exact owned render scope unsafe before Popen can launch it."""
    def __init__(self, original, gate):
        self.original, self.gate = original, gate
    def __getattr__(self, name):
        return getattr(self.original, name)
    def Popen(self, command, *args, **kwargs):
        safety.require(isinstance(command, list) and command[:3] == ["systemd-run", "--user", "--scope"],
                       "UNEXPECTED_RENDER_LAUNCH_COMMAND")
        index = command.index("--unit")
        unit = command[index + 1]
        safety.require_owned_unit(unit)
        safety.require(unit.startswith("uniform-cap-only-v1-render-"), "WRONG_RENDER_SCOPE")
        self.gate.pending(unit)
        return self.original.Popen(command, *args, **kwargs)


def configure_render(module, gate=None):
    """Root may inject its separately audited process classifier before calling."""
    gate = safety.RestoreGate() if gate is None else gate
    source = Path(module.__file__)
    safety.require(source == REPORT / "render_readiness/render_launcher.py"
                   and sha(source) == PINS["render_readiness/render_launcher.py"], "RENDER_MODULE_SOURCE_PIN_MISMATCH")
    module.subprocess = ScopedSubprocessProxy(module.subprocess, gate)
    def power_context(power, authorization, event_sink):
        return safety.temporary_ac_sleep(power, authorization, event_sink, original=module, gate=gate)
    def cleanup(unit, proc, receipt):
        if unit is None:
            safety.require(gate.safe_to_restore, "RENDER_SCOPE_IDENTITY_UNKNOWN_RESTORE_DEFERRED")
            return
        result = safety.cleanup_owned_scope(unit, gate, driver=proc)
        receipt["scope_stop"] = result
        receipt["scope_state_after_cleanup"] = result["verified_state"]
    module.temporary_ac_sleep = power_context
    module.stop_child_before_restore = cleanup
    module._safety_v2_gate = gate
    return module


def configure_prep(module, gate=None):
    """No original watchdog/helper bytes or numerical gates are changed."""
    gate = safety.RestoreGate() if gate is None else gate
    safety.require(Path(module.__file__) == REPORT / "prep_readiness/prep_controller.py"
                   and sha(module.__file__) == PINS["prep_readiness/prep_controller.py"], "PREP_MODULE_SOURCE_PIN_MISMATCH")
    cp = module.cp
    def controlled(power_helper, power, authorization, request, attempt, event_sink,
                   *, executor=cp.execute, preflight_builder=module.fresh_preflight,
                   cleaner=None):
        safety.require(cleaner is None, "V2_UNVERIFIED_CLEANER_OVERRIDE_FORBIDDEN")
        power_helper.require_authorization(authorization,
            required_actions=("candidate_prep", "temporary_ac_sleep_change_restore"))
        config_path = cp.RUN / "prep_watch" / request["mode"] / "launch_config.json"
        with safety.temporary_ac_sleep(power, authorization, event_sink, original=power_helper, gate=gate):
            try:
                preflight = preflight_builder(power_helper, power, request)
                preflight_path = attempt / "RESOURCE_PREFLIGHT.json"
                cp.write_new(preflight_path, preflight); preflight_path.chmod(0o444)
                request = dict(request, resource_preflight=module.ref(preflight_path, cp.sha(preflight_path)))
                request_path = attempt / "PREP_REQUEST.json"
                cp.write_new(request_path, request); request_path.chmod(0o444)
                gate.pending()
                result = executor(request_path)
            finally:
                if config_path.exists():
                    config = cp.bounded_json(config_path)
                    unit = config["unit"] + ".scope"
                    safety.require(unit.startswith("vcc-mock-def-full-prep-uco-"), "WRONG_PREP_SCOPE")
                    cleanup = safety.cleanup_owned_scope(unit, gate)
                else:
                    # Original execute writes config atomically before any scope
                    # launch; no config means no launch could have occurred.
                    gate.verified(None, "NO_PREP_LAUNCH_CONFIG_CREATED")
                    cleanup = {"status": gate.cleanup_status}
                event_sink({"event": "PREP_SCOPE_CLEANUP_BEFORE_POWER_RESTORE", "utc": cp.timestamp(),
                            "result": cleanup})
        return result
    module.controlled_prep = controlled
    module._safety_v2_gate = gate
    return module


def wrapper_receipt(module, args, result_code, kind):
    gate = module._safety_v2_gate
    value = {"schema": "uniform_cap_lifecycle_safety_v2/1", "kind": kind,
             "underlying_returncode": result_code, "real_execute_requested": args.execute,
             "safe_to_restore": gate.safe_to_restore, "scope_unit": gate.scope_unit,
             "cleanup_status": gate.cleanup_status, "cleanup_evidence": gate.events,
             "power_restore_deferred": not gate.safe_to_restore,
             "original_source_sha256": PINS,
             "wrapper_sha256": sha(__file__), "lifecycle_safety_sha256": sha(HERE / "lifecycle_safety.py"),
             "numerical_threshold_changes": 0, "resource_limit_changes": 0,
             "model_argv_changes": 0, "heavy_process_exemptions_added_by_this_wrapper": 0,
             "submit_count": 0, "upload_count": 0, "credential_reads": 0}
    path = args.attempt_dir / "SAFETY_V2_RESULT.json"
    if args.attempt_dir.is_dir():
        with path.open("x") as handle:
            json.dump(value, handle, indent=2, allow_nan=False); handle.write("\n")
    return value


def run_render(args, *, module=None):
    module = configure_render(load_original_render() if module is None else module)
    result_code = 1
    try:
        result_code = module.main(args)
        return result_code
    finally:
        wrapper_receipt(module, args, result_code, "render")


def run_prep(args, *, module=None):
    module = configure_prep(load_original_prep() if module is None else module)
    result_code = 1
    try:
        result_code = module.main(args)
        return result_code
    finally:
        wrapper_receipt(module, args, result_code, "prep")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="kind", required=True)
    render = sub.add_parser("render")
    render.add_argument("--authorization", required=True, type=Path)
    render.add_argument("--attempt-dir", required=True, type=Path)
    render.add_argument("--execute", action="store_true")
    prep = sub.add_parser("prep")
    prep.add_argument("--mode", required=True, choices=("dryrun", "full"))
    prep.add_argument("--prediction", required=True, type=Path)
    prep.add_argument("--prediction-sha256", required=True)
    for key in ("render-audit", "one-variable-audit", "input-audit"):
        prep.add_argument("--" + key, required=True, type=Path)
        prep.add_argument("--" + key + "-sha256", required=True)
    prep.add_argument("--dryrun-receipt", type=Path)
    prep.add_argument("--dryrun-receipt-sha256")
    prep.add_argument("--attempt-dir", required=True, type=Path)
    prep.add_argument("--execute", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    options = parse_args()
    raise SystemExit(run_render(options) if options.kind == "render" else run_prep(options))
