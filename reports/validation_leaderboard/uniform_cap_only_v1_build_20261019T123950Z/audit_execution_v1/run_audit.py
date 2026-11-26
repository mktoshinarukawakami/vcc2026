"""Credential-free, exact-command audit launcher; default is check-only.

Uses approved temporary AC sleep lifecycle and generic6GiB/2GiB scope. It never
renders, preps, authenticates, submits, uploads, or retries an auditor itself.
"""
import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent
PYTHON = "/home/user/vcc/.venv/bin/python"
RUN = Path("/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1")
PLAN = BUILD.parent / "uniform_cap_only_v1_plan.yaml"
PLAN_SHA = "68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162"
AUTHORIZATION = BUILD / "RESOURCE_AUTHORIZATION.json"
AUTHORIZATION_SHA = "08aeeb87da6b417fde0d5af126de6081dbbf3761866b438be91ddea1ed721183"
IDE_EVIDENCE_SHA = "3a7bf400d33ee75057129ce6554111e9172fc83fff153428f60b1af3a8deb313"
MEMORY, SWAP = 6 * 2**30, 2 * 2**30
PINS = {
    "safety_v2/lifecycle_safety.py": "3ef36d1de74cfa1080344f580a83130e0bd397b88b333c5b649cd3b76f2d0e8c",
    "render_readiness/render_launcher.py": "e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003",
    "render_readiness/scope_guard.py": "02bd66d2aa6a1790aadb3c61fd00a4acff4b6d0b980add4a91ce2923ecac58b9",
    "resume_20261020_01/ide_controlplane_v2.py": "31edaf0c3b54bd9a524dac0a4112d7d738bda75d8bac94ce749b10600fae706e",
    "output_audit/audit_prediction.py": "bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008",
    "artifact_audit/revision_v2/audit_vcc_v2.py": "9a31ade04ba4535405c4657e93010e30dfdc1d5932daf9f253f7c92647b84bf9",
}
AUDITORS = {"output": "output_audit/audit_prediction.py",
            "artifact": "artifact_audit/revision_v2/audit_vcc_v2.py"}


def require(test, reason):
    if not test:
        raise RuntimeError(reason)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def write_new(path, value):
    with Path(path).open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False); handle.write("\n")


def read_json(path):
    path = Path(path)
    require(path.is_file() and path.stat().st_size <= 16 * 2**20, "MISSING_OR_OVERSIZE_JSON")
    value = json.loads(path.read_text())
    require(isinstance(value, dict), "JSON_OBJECT_REQUIRED")
    return value


def clean_environment():
    env = {"PATH": "/home/user/.local/bin:/usr/local/bin:/usr/bin:/bin",
           "XDG_RUNTIME_DIR": "/run/user/1000", "DBUS_SESSION_BUS_ADDRESS": "unix:path=/run/user/1000/bus",
           "LANG": "C.UTF-8", "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1"}
    for key in ("WSL_INTEROP", "WSL_DISTRO_NAME", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        value = os.environ.get(key)
        if value is not None:
            env[key] = value
    return env


def load(relative, name):
    path = BUILD / relative
    require(sha(path) == PINS[relative], "FROZEN_SOURCE_HASH_MISMATCH:" + relative)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def check_sources():
    for relative, expected in PINS.items():
        require(sha(BUILD / relative) == expected, "FROZEN_SOURCE_HASH_MISMATCH:" + relative)
    for path, digest in ((PLAN, PLAN_SHA), (AUTHORIZATION, AUTHORIZATION_SHA)):
        require(sha(path) == digest and not path.is_symlink() and path.stat().st_mode & 0o222 == 0,
                "IMMUTABLE_PLAN_OR_AUTHORIZATION_MISMATCH")


def validate_command(kind, command):
    require(kind in AUDITORS and isinstance(command, list)
            and all(isinstance(item, str) for item in command), "BAD_AUDIT_COMMAND")
    require(command[:3] == [PYTHON, "-B", str(BUILD / AUDITORS[kind])], "AUDITOR_PREFIX_NOT_ALLOWLISTED")
    rest, flags = command[3:], {}
    if kind == "artifact":
        require(rest[:1] == ["--execute-real-audit"], "ARTIFACT_AUDIT_EXPLICIT_OPT_IN_REQUIRED")
        rest = rest[1:]
        required = {"--vcc", "--source-manifest-sha256", "--output-dir"}
        for key in ("full-prep-result", "output-audit", "prep-controller-receipt", "prep-safety-receipt", "prep-execution-binding"):
            required.update({"--" + key, "--" + key + "-sha256"})
    else:
        required = {"--render-receipt", "--output-dir"}
    require(len(rest) % 2 == 0, "AUDITOR_OPTIONS_REQUIRE_VALUES")
    for flag, value in zip(rest[::2], rest[1::2]):
        require(flag in required and flag not in flags and value and not value.startswith("--"),
                "UNKNOWN_DUPLICATE_OR_MISSING_AUDITOR_OPTION")
        flags[flag] = value
    require(set(flags) == required, "AUDITOR_REQUIRED_OPTIONS_MISMATCH")
    for flag, value in flags.items():
        if flag.endswith("-sha256"):
            require(re.fullmatch(r"[a-f0-9]{64}", value) is not None, "INVALID_RECEIPT_SHA")
        elif flag == "--vcc":
            require(Path(value) == RUN / "uniform_cap_only_v1.vcc", "WRONG_CANDIDATE_VCC")
        elif flag == "--full-prep-result":
            require(Path(value) == RUN / "prep_watch/full/RESULT.json", "WRONG_CANDIDATE_FULL_PREP_RESULT")
        else:
            path = Path(value)
            require(path.is_absolute() and path.resolve().is_relative_to(BUILD.resolve()),
                    "AUDIT_METADATA_PATH_OUTSIDE_BUILD")
    output = Path(flags["--output-dir"])
    parent = BUILD / ("output_audit" if kind == "output" else "artifact_audit/revision_v2")
    require(output.resolve().is_relative_to(parent.resolve()) and output.resolve() != parent.resolve(),
            "AUDITOR_OUTPUT_PATH_OUTSIDE_OWN_DIRECTORY")
    require(not output.exists(), "AUDITOR_OUTPUT_ALREADY_EXISTS_NO_RETRY")
    return flags


def require_limits(effective):
    require(effective.get("memory.max") == MEMORY and effective.get("memory.swap.max") == SWAP,
            "STOP_AUDIT_EFFECTIVE_LIMITS_NOT_6G_2G")
    high = effective.get("memory.high")
    require(high == "max" or type(high) is int and high >= MEMORY, "AUDIT_MEMORY_HIGH_TIGHTER_OR_UNKNOWN")


def exact_lifecycle(unit):
    require(re.fullmatch(r"uniform-cap-only-v1-audit-(?:output|artifact)-\d{8}t\d{6}-[a-f0-9]{8}\.scope", unit)
            is not None, "INVALID_AUDIT_SCOPE_IDENTITY")
    # New module identity per invocation; no imported/frozen module is mutated.
    module = load("safety_v2/lifecycle_safety.py", "audit_only_lifecycle_" + uuid.uuid4().hex)
    def exact(candidate):
        require(candidate == unit, "REFUSE_NONOWNED_AUDIT_SCOPE")
    module.require_owned_unit = exact
    return module


def scope_child(config_path, config_sha, *, executor=os.execve):
    require(config_path.resolve().is_relative_to(HERE.resolve()), "CHILD_CONFIG_OUTSIDE_AUDIT_EXECUTION")
    require(sha(config_path) == config_sha and config_path.stat().st_mode & 0o222 == 0,
            "CHILD_CONFIG_HASH_OR_MODE_MISMATCH")
    config = read_json(config_path)
    require(config["launcher_sha256"] == sha(__file__), "AUDIT_LAUNCHER_CHANGED")
    check_sources()
    validate_command(config["kind"], config["command"])
    unified = [line.split("::", 1)[1] for line in Path("/proc/self/cgroup").read_text().splitlines()
               if line.startswith("0::")]
    require(len(unified) == 1 and Path(unified[0]).name == config["unit"], "WRONG_ACTUAL_AUDIT_SCOPE")
    guard = load("render_readiness/scope_guard.py", "audit_effective_limit_reader")
    own = Path("/sys/fs/cgroup") / unified[0].lstrip("/")
    effective, ancestors = guard.effective_limits(own, Path("/sys/fs/cgroup"))
    require_limits(effective)
    write_new(config_path.parent / "SCOPE_GUARD.json", {"status": "PASS_BEFORE_EXEC",
        "unit": config["unit"], "self_cgroup": str(own), "effective": effective,
        "ancestors": ancestors, "audit_exec_attempted": True, "utc": now(), "command": config["command"]})
    executor(config["command"][0], config["command"], clean_environment())
    return 0


def sample_scope(guard_path, unit):
    if not guard_path.exists():
        return None
    guard = read_json(guard_path)
    require(guard["status"] == "PASS_BEFORE_EXEC" and guard["unit"] == unit, "AUDIT_GUARD_IDENTITY_MISMATCH")
    path = Path(guard["self_cgroup"]).resolve()
    require(path.is_relative_to(Path("/sys/fs/cgroup")) and path.name == unit, "AUDIT_SAMPLE_SCOPE_PATH_MISMATCH")
    values = {}
    for name in ("memory.current", "memory.peak", "memory.swap.current", "memory.swap.peak"):
        try:
            text = (path / name).read_text().strip()
            values[name] = int(text) if text.isdigit() else "UNKNOWN"
        except OSError:
            values[name] = "UNKNOWN"
    return values


def run(args):
    require(args.kind in AUDITORS, "BAD_AUDIT_KIND")
    attempt = args.attempt_dir.absolute()
    require(attempt.parent.resolve() == HERE.resolve() and not attempt.exists(), "NEW_DIRECT_AUDIT_ATTEMPT_REQUIRED")
    validate_command(args.kind, args.command)
    check_sources()
    attempt.mkdir()
    events_path = attempt / "events.jsonl"
    events_path.touch(exist_ok=False)
    def event(value):
        with events_path.open("a") as handle:
            handle.write(json.dumps(value, allow_nan=False) + "\n")
    result = {"status": "CHECK_ONLY_NO_SCOPE_OR_POWER_CHANGE", "kind": args.kind, "command": args.command,
              "started_utc": now(), "execute_requested": args.execute, "source_pins": PINS,
              "launcher_sha256": sha(__file__), "plan_sha256": PLAN_SHA,
              "submit_count": 0, "upload_count": 0, "credential_reads": 0,
              "peak_RSS": "UNKNOWN_NOT_SAMPLED", "peak_swap_bytes": "UNKNOWN",
              "peak_cgroup_memory_bytes": "UNKNOWN", "resource_label": "cgroup charged memory is not RSS"}
    unit = "uniform-cap-only-v1-audit-" + args.kind + "-" + dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dt%H%M%S") + "-" + uuid.uuid4().hex[:8] + ".scope"
    lifecycle = exact_lifecycle(unit)
    gate = lifecycle.RestoreGate()
    proc = None
    started = time.monotonic()
    try:
        if args.execute:
            power = load("render_readiness/render_launcher.py", "audit_power_original")
            classifier = load("resume_20261020_01/ide_controlplane_v2.py", "audit_ide_classifier")
            classifier.install(power, IDE_EVIDENCE_SHA, event)
            authorization = read_json(AUTHORIZATION)
            power.require_authorization(authorization, required_actions=("temporary_ac_sleep_change_restore",))
            require(power.ac_online() == 1, "AUDIT_AC_OFFLINE_BEFORE_POWER_CHANGE")
            power.reboot_state()
            require(not power.other_heavy_processes(), "AUDIT_OTHER_HEAVY_PROCESS")
            config = {"kind": args.kind, "command": args.command, "unit": unit, "launcher_sha256": sha(__file__)}
            config_path = attempt / "LAUNCH_CONFIG.json"
            write_new(config_path, config); config_path.chmod(0o444)
            launch = ["systemd-run", "--user", "--scope", "--quiet", "--unit=" + unit,
                      "-p", "MemoryMax=6G", "-p", "MemorySwapMax=2G", "-p", "OOMPolicy=continue", "--",
                      "/usr/bin/python3", "-B", str(Path(__file__).resolve()), "--scope-child", str(config_path),
                      "--config-sha256", sha(config_path)]
            result.update(unit=unit, scope_command=launch)
            with lifecycle.temporary_ac_sleep(power.WindowsPower(), authorization, event, original=power, gate=gate):
                try:
                    require(power.ac_online() == 1, "AUDIT_AC_OFFLINE_BEFORE_LAUNCH")
                    power.reboot_state()
                    require(not power.other_heavy_processes(), "AUDIT_OTHER_HEAVY_PROCESS_BEFORE_LAUNCH")
                    gate.pending(unit)
                    with (attempt / "auditor.stdout_stderr.log").open("x") as output:
                        proc = subprocess.Popen(launch, cwd="/home/user/vcc", env=clean_environment(),
                            stdin=subprocess.DEVNULL, stdout=output, stderr=subprocess.STDOUT)
                        offline = None
                        while proc.poll() is None:
                            current = time.monotonic()
                            if power.ac_online() == 0:
                                offline = current if offline is None else offline
                                require(current - offline <= 60, "AUDIT_AC_OFFLINE_GT60S")
                            else:
                                offline = None
                            sample = sample_scope(attempt / "SCOPE_GUARD.json", unit)
                            if sample:
                                event({"event": "AUDIT_CGROUP_RESOURCE_SAMPLE", "utc": now(), "sample": sample})
                                for name, key in (("memory.peak", "peak_cgroup_memory_bytes"),
                                                  ("memory.swap.peak", "peak_swap_bytes")):
                                    if type(sample[name]) is int:
                                        old = result[key]
                                        result[key] = max(old, sample[name]) if type(old) is int else sample[name]
                            time.sleep(5)
                    result["auditor_returncode"] = proc.returncode
                    require(proc.returncode == 0, "AUDITOR_NONZERO_RETURN")
                    guard = read_json(attempt / "SCOPE_GUARD.json")
                    require(guard["status"] == "PASS_BEFORE_EXEC" and guard["unit"] == unit,
                            "AUDIT_SCOPE_GUARD_NOT_PASS")
                    result["scope_guard"] = guard
                    result["status"] = "AUDITOR_PROCESS_PASS_PENDING_RESULT_REVIEW"
                finally:
                    if gate.scope_unit is not None:
                        result["scope_cleanup"] = lifecycle.cleanup_owned_scope(unit, gate, driver=proc)
    except BaseException as error:
        result.update(status="STOP_AUDIT_EXECUTION_REVIEW", failure_type=type(error).__name__, failure=str(error))
    finally:
        if args.execute and result.get("unit"):
            try:
                journal = subprocess.run(["journalctl", "--user", "-u", unit, "--no-pager", "-o", "cat"],
                    capture_output=True, text=True, timeout=15, env=clean_environment())
                path = attempt / "scope_journal.log"
                with path.open("x") as handle:
                    handle.write(journal.stdout + journal.stderr)
                result.update(journal_returncode=journal.returncode, journal_sha256=sha(path),
                    journal_memory_summary=[line for line in journal.stdout.splitlines() if "Consumed " in line],
                    journal_peaks="SEE_ROUNDED_RAW_SUMMARY_OR_UNKNOWN_IF_ABSENT")
            except BaseException as error:
                result["journal_status"] = "UNKNOWN:" + type(error).__name__
        result.update(finished_utc=now(), wall_s=time.monotonic() - started,
                      cleanup_status=gate.cleanup_status, power_restore_deferred=not gate.safe_to_restore,
                      events_sha256=sha(events_path),
                      cgroup_peak_precision="sampled cgroup lifetime peaks through last observation; final journal display is rounded")
        auditor_log = attempt / "auditor.stdout_stderr.log"
        if auditor_log.is_file():
            result["auditor_log_sha256"] = sha(auditor_log)
        write_new(attempt / "AUDIT_EXECUTION_RESULT.json", result)
    print(json.dumps({key: result[key] for key in ("status", "wall_s", "power_restore_deferred")}))
    return 0 if result["status"] in {"CHECK_ONLY_NO_SCOPE_OR_POWER_CHANGE", "AUDITOR_PROCESS_PASS_PENDING_RESULT_REVIEW"} else 1


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", choices=("output", "artifact"))
    parser.add_argument("--attempt-dir", type=Path)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--scope-child", type=Path)
    parser.add_argument("--config-sha256")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.scope_child:
        require(args.config_sha256 is not None, "CHILD_CONFIG_SHA_REQUIRED")
    else:
        require(args.kind and args.attempt_dir, "KIND_AND_ATTEMPT_REQUIRED")
        if args.command[:1] == ["--"]:
            args.command = args.command[1:]
    return args


if __name__ == "__main__":
    if sys.argv[1:2] != ["--clean-env-child"] and "--scope-child" not in sys.argv:
        os.execve("/usr/bin/python3", ["/usr/bin/python3", "-B", str(Path(__file__).resolve()),
                  "--clean-env-child", *sys.argv[1:]], clean_environment())
    if sys.argv[1:2] == ["--clean-env-child"]:
        sys.argv.pop(1)
    options = parse_args()
    raise SystemExit(scope_child(options.scope_child, options.config_sha256) if options.scope_child else run(options))
