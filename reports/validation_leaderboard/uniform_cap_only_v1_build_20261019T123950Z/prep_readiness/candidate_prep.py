"""Candidate-local, unauthenticated prep launcher; execution is an explicit opt-in.

Never submits. The accepted original watchdog bytes and a2_watch function are
unchanged. Only filesystem bindings/observers point at the candidate. The actual
scope checks its inherited limits before exec'ing the local prep command.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import datetime as dt
import fnmatch
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import types

BASE = Path("/home/user/vcc")
SAFE = Path("/home/user/vcc_mock_rehearsal")
WORKTREE = BASE / "worktrees/uniform-cap-only-v1"
RUN = WORKTREE / "production_runs/validation_leaderboard/uniform_cap_only_v1"
WATCHDOG = SAFE / "reports/mock_def/attempt2_resume/orchestrate.py"
WATCHDOG_SHA = "3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5"
PLAN = BASE / "reports/validation_leaderboard/uniform_cap_only_v1_plan.yaml"
PLAN_SHA = "68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162"
BUNDLE = BASE / "data/external/vcc_2026_controls"
GENES_SHA = "25bfa66715e186bebabce7ac788bbcea47e2bf59ca70be1f8f3a06f2f0e47201"
PERTS_SHA = "f57edd7b912ebd718efc7ee9d0f334772513e7cc418d133ce525470e373b3276"
PYTHON = Path("/home/user/vcc/.venv/bin/python")
VCC = Path("/home/user/.local/bin/vcc")
APP = Path("/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice")
GIB = 2 ** 30
THRESHOLDS = dict(E_PSI_FULL=50.0, E_PSI_SECONDS=300, GAP_S=30.0,
                  F_WINDOW_S=1800, F_CPU_S=60.0, F_IO_BYTES=64 * 2 ** 20,
                  F_SWAP_GROW=0.25 * GIB, SWAP_STOP=4.0)
RESOURCE_ROUTE = "safe_valcheck_original_watchdog_uncapped"


class Refusal(ValueError):
    """Structured STOP before any prep command."""


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def bounded_json(path: Path) -> dict:
    if not path.is_file() or path.stat().st_size > 16 << 20:
        raise Refusal("MISSING_OR_OVERSIZE_JSON")
    value = json.loads(path.read_text())
    if not isinstance(value, dict):
        raise Refusal("JSON_OBJECT_REQUIRED")
    return value


def write_new(path: Path, value: dict) -> None:
    """Never overwrite a receipt, log, artifact, or frozen file."""
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def timestamp() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def finite_number(value: object) -> bool:
    return isinstance(value, (float, int)) and not isinstance(value, bool) and math.isfinite(value)


@dataclass(frozen=True)
class Paths:
    worktree: Path = WORKTREE
    run: Path = RUN
    plan: Path = PLAN
    plan_sha: str = PLAN_SHA
    bundle: Path = BUNDLE
    genes_sha: str = GENES_SHA
    perts_sha: str = PERTS_SHA
    watchdog: Path = WATCHDOG
    watchdog_sha: str = WATCHDOG_SHA

    @property
    def output(self) -> Path:
        return self.run / "uniform_cap_only_v1.vcc"

    @property
    def tmp(self) -> Path:
        return self.run / "prep_tmp"


def within(path: Path, root: Path) -> bool:
    return path.resolve().is_relative_to(root.resolve())


def local_output(path: Path, paths: Paths) -> None:
    if not within(path, paths.run) or within(path, SAFE):
        raise Refusal("OUTPUT_PATH_OUTSIDE_CANDIDATE")


def checked_receipt(ref: object) -> dict:
    if not isinstance(ref, dict) or set(ref) != {"path", "sha256"}:
        raise Refusal("PINNED_RECEIPT_REQUIRED")
    path = Path(ref["path"])
    if sha(path) != ref["sha256"]:
        raise Refusal("RECEIPT_HASH_MISMATCH")
    return bounded_json(path)


def require_pass(receipt: dict, name: str) -> None:
    if receipt.get("verdict", receipt.get("status")) != "PASS":
        raise Refusal(name + "_NOT_PASS")


def prep_argv(prediction: Path, mode: str, paths: Paths) -> list[str]:
    if mode not in {"dryrun", "full"}:
        raise Refusal("BAD_MODE")
    args = [str(VCC), "prep", str(prediction), "-g", str(paths.bundle / "gene_names.csv"),
            "--perts", str(paths.bundle / "pert_counts.csv")]
    return args + (["--dry-run"] if mode == "dryrun" else ["-o", str(paths.output)])


def resource_gate(receipt: dict, mode: str, prediction_sha: str) -> None:
    """No auth/quota gate. Preserve original pre-start thresholds/units."""
    require_pass(receipt, "RESOURCE_PREFLIGHT")
    if receipt.get("for_mode") != mode or receipt.get("prediction_sha256") != prediction_sha:
        raise Refusal("RESOURCE_PREFLIGHT_IDENTITY_MISMATCH")
    for key in ("ac_online_60s", "sleep_on_ac_never", "lid_close_on_ac_do_nothing",
                "no_reboot_pending", "no_other_heavy_process", "sufficient_disk",
                "cgroup_psi_available", "fresh_live_check"):
        if receipt.get(key) is not True:
            raise Refusal("RESOURCE_PREFLIGHT_" + key.upper())
    free_swap = receipt.get("swap_free_bytes")
    free_disk = receipt.get("disk_free_bytes")
    if not finite_number(free_swap) or free_swap < 45 * GIB:
        raise Refusal("SWAP_FREE_BELOW_45_GIB_OR_UNKNOWN")
    # Successful valcheck_prep.py preflight uses100GiB; original watchdog's
    # separate mock identity preflight uses80GiB. Keep this validation route100.
    if not finite_number(free_disk) or free_disk < 100 * GIB:
        raise Refusal("DISK_FREE_BELOW_100_GIB_OR_UNKNOWN")
    if receipt.get("disk_over_200gb_boundary_recorded") is not True:
        raise Refusal("DISK_200GB_BOUNDARY_NOT_RECORDED")


def validate_request(request: dict, paths: Paths = Paths(), *, hash_prediction: bool = True) -> dict:
    mode = request.get("mode")
    if request.get("candidate") != "uniform-cap-only-v1" or mode not in {"dryrun", "full"}:
        raise Refusal("WRONG_CANDIDATE_OR_MODE")
    if request.get("plan_path") != str(paths.plan) or request.get("plan_sha256") != paths.plan_sha:
        raise Refusal("WRONG_FROZEN_PLAN")
    if sha(paths.plan) != paths.plan_sha or paths.plan.stat().st_mode & 0o222:
        raise Refusal("FROZEN_PLAN_CHANGED_OR_WRITABLE")
    prediction = Path(request.get("prediction_path", ""))
    local_output(prediction, paths)
    if not prediction.is_file() or prediction.stat().st_size <= 0:
        raise Refusal("PREDICTION_MISSING")
    prediction_sha = request.get("prediction_sha256")
    if not isinstance(prediction_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", prediction_sha):
        raise Refusal("PREDICTION_SHA_REQUIRED")
    if hash_prediction and sha(prediction) != prediction_sha:
        raise Refusal("PREDICTION_HASH_MISMATCH")
    for key in ("input_audit", "render_audit", "one_variable_audit"):
        receipt = checked_receipt(request.get(key))
        require_pass(receipt, key.upper())
        if key != "input_audit" and receipt.get("prediction_sha256") != prediction_sha:
            raise Refusal(key.upper() + "_IDENTITY_MISMATCH")
    authorization = checked_receipt(request.get("resource_authorization"))
    prep_policy = authorization.get("prep", {})
    if (authorization.get("schema") != "uniform_cap_render_authorization/1"
            or authorization.get("explicit_user_approval") is not True
            or authorization.get("plan_sha256") != paths.plan_sha
            or authorization.get("candidate") != "uniform-cap-only-v1"
            or not isinstance(authorization.get("approved_actions"), list)
            or "candidate_prep" not in authorization["approved_actions"]
            or not isinstance(authorization.get("approval_evidence"), str)
            or not authorization["approval_evidence"]
            or not isinstance(prep_policy, dict)
            or prep_policy.get("MemoryMax") != "uncapped"
            or prep_policy.get("MemorySwapMax") != "uncapped"
            or prep_policy.get("OOMPolicy") != "continue"
            or prep_policy.get("watchdog_source_sha256") != paths.watchdog_sha):
        raise Refusal("STOP_RESOURCE_POLICY_REVIEW")
    resource_gate(checked_receipt(request.get("resource_preflight")), mode, prediction_sha)
    for name, expected in (("gene_names.csv", paths.genes_sha), ("pert_counts.csv", paths.perts_sha)):
        if sha(paths.bundle / name) != expected:
            raise Refusal("OFFICIAL_BUNDLE_HASH_MISMATCH")
    for path in (paths.output, Path(str(paths.output) + ".sha256"), Path(str(paths.output) + ".record.json")):
        local_output(path, paths)
        if path.exists():
            raise Refusal("OUTPUT_ALREADY_EXISTS_NO_RETRY")
    local_output(paths.tmp, paths)
    if paths.tmp.exists() and any(paths.tmp.iterdir()):
        raise Refusal("PRIVATE_TMP_NOT_EMPTY")
    if mode == "full":
        dry = checked_receipt(request.get("dryrun_receipt"))
        require_pass(dry, "DRYRUN")
        if (dry.get("mode") != "dryrun" or dry.get("prediction_sha256") != prediction_sha
                or dry.get("plan_sha256") != paths.plan_sha
                or dry.get("watchdog_sha256") != paths.watchdog_sha
                or dry.get("resource_gate", {}).get("status") != "PASS"):
            raise Refusal("DRYRUN_IDENTITY_OR_GATE_MISMATCH")
    return dict(mode=mode, prediction=prediction, prediction_sha256=prediction_sha,
                prep_argv=prep_argv(prediction, mode, paths),
                auth_required=False, account="UNKNOWN", quota="UNKNOWN",
                submission_authorized_by_this_wrapper=False)


def parse_dryrun(text: str) -> dict:
    entries = re.findall(r"([\d,]+) stored entries", text)
    ram = re.findall(r"may need about ([\d.]+) GiB of RAM", text)
    if len(entries) != 1 or len(ram) != 1:
        raise Refusal("DRYRUN_RESOURCE_NUMBERS_MISSING_OR_AMBIGUOUS")
    try:
        n_entries = int(entries[0].replace(",", ""))
        ram_gib = float(ram[0])
    except ValueError as error:
        raise Refusal("DRYRUN_RESOURCE_NUMBERS_MALFORMED") from error
    if n_entries <= 0 or not math.isfinite(ram_gib) or ram_gib <= 0:
        raise Refusal("DRYRUN_RESOURCE_NUMBERS_INVALID")
    checks = {
        "dry_run_complete": "✓ dry run — no .vcc written" in text,
        "contexts_ABC": bool(re.search(r"contexts:.*A=120000,\s*B=120000,\s*C=120000", text)),
        "cells_360000": bool(re.search(r"cells:\s+360000\b", text)),
        "genes_18533": bool(re.search(r"genes:\s+18533\b", text)),
        "target_verification": "targets:       verified against the official list" in text,
    }
    if not all(checks.values()):
        raise Refusal("DRYRUN_PANEL_OR_COMPLETION_CHECK_FAILED")
    status = "PASS" if ram_gib <= 64.0 and n_entries <= 2520000000 else "STOP_RESOURCE_REVIEW"
    return dict(status=status, estimated_ram_gib=ram_gib, stored_entries=n_entries,
                ram_review_above_gib=64.0, entries_review_above=2520000000,
                checks=checks, cells_per_target=400,
                note="400 cells/target is enforced by unchanged CLI defaults and verified official perts; independent output audit remains required")


class CandidateScopeView:
    """Path-only scope view: unchanged watchdog can observe/stop only this scope."""
    def __init__(self, app: Path, unit: str):
        self.app, self.unit = app, unit

    def glob(self, pattern: str):
        path = self.app / self.unit
        return [path] if fnmatch.fnmatch(self.unit, pattern) and path.exists() else []


def load_watchdog(paths: Paths, attempt: Path, unit: str):
    source = paths.watchdog.read_bytes()
    if hashlib.sha256(source).hexdigest() != paths.watchdog_sha:
        raise Refusal("ORIGINAL_WATCHDOG_HASH_MISMATCH")
    module = types.ModuleType("candidate_original_watchdog")
    module.__file__ = str(paths.watchdog)
    # Do not inherit this wrapper's future flags into the original source.
    exec(compile(source, str(paths.watchdog), "exec", dont_inherit=True), module.__dict__)
    if any(getattr(module, key) != expected for key, expected in THRESHOLDS.items()):
        raise Refusal("ORIGINAL_WATCHDOG_THRESHOLDS_MISMATCH")
    # Rebind every original Safe Path global, including unused record paths.
    for key, value in list(vars(module).items()):
        if isinstance(value, Path) and within(value, SAFE):
            setattr(module, key, attempt / "unused_original_bindings" / key)
    module.R, module.RUN = paths.worktree, paths.run
    module.D = module.REP = attempt
    module.STATE = attempt / "unused_watchdog_state.json"
    module.DRV_LOG = attempt / "unused_driver.log"
    module.OLOG, module.OREC = attempt / "watchdog.log", attempt / "orchestrator.json"
    module.A2, module.A2D, module.A2REC = "uniform-cap-only-v1-prep", attempt, attempt / "watch_record.json"
    module.A2_APPROVAL = attempt / "unused_approval.json"
    module.A2_CONSUMED = attempt / "unused_consumed.json"
    module.rec, module.a2 = {}, {}
    module.APP = CandidateScopeView(APP, unit + ".scope")

    def preptmp_stats():
        total = count = 0
        if paths.tmp.exists():
            for root, _, files in os.walk(paths.tmp):
                for name in files:
                    count += 1
                    try:
                        total += os.lstat(os.path.join(root, name)).st_size
                    except OSError:
                        pass
        return total, count

    def fs_marker():
        vcc = paths.output
        sizes = [(p.stat().st_size if p.exists() else -1) for p in (
            Path(str(vcc) + ".prep.log"), Path(str(vcc) + ".dry_run.log"), vcc)]
        total, count = preptmp_stats()
        return tuple(sizes) + (total,), count

    # Exactly the original observers' algorithms, only their paths relocated.
    module.preptmp_stats, module.fs_marker = preptmp_stats, fs_marker
    for key, value in vars(module).items():
        if isinstance(value, Path) and within(value, SAFE):
            raise Refusal("SAFE_PATH_BINDING_REMAINS:" + key)
    return module


def effective_scope_snapshot(cgroup_root: Path = Path("/sys/fs/cgroup"),
                             membership: str | None = None) -> dict:
    membership = Path("/proc/self/cgroup").read_text() if membership is None else membership
    lines = [line.split("::", 1)[1] for line in membership.splitlines() if line.startswith("0::")]
    if len(lines) != 1:
        raise Refusal("UNIFIED_SCOPE_MEMBERSHIP_UNKNOWN")
    cgroup_root = cgroup_root.resolve()
    current = (cgroup_root / lines[0].lstrip("/")).resolve()
    if not current.is_relative_to(cgroup_root):
        raise Refusal("BAD_CGROUP_PATH")
    rows = []
    while current != cgroup_root:
        row = {"path": str(current)}
        for name in ("memory.max", "memory.swap.max"):
            path = current / name
            if not path.is_file():
                raise Refusal("EFFECTIVE_SCOPE_LIMIT_UNREADABLE")
            row[name] = path.read_text().strip()
            if row[name] != "max":
                raise Refusal("STOP_RESOURCE_POLICY_REVIEW_EFFECTIVE_SCOPE_CAPPED")
        rows.append(row)
        current = current.parent
    return {"membership": lines[0], "ancestors": rows,
            "effective_memory_max": "max", "effective_memory_swap_max": "max"}


def minimal_env(tmp: Path) -> dict[str, str]:
    # Construct constants; never enumerate/read os.environ or a token value.
    runtime = f"/run/user/{os.getuid()}"
    return {"PATH": "/home/user/.local/bin:/usr/local/bin:/usr/bin:/bin",
            "TMPDIR": str(tmp), "PYTHONUNBUFFERED": "1", "LANG": "C.UTF-8",
            "XDG_RUNTIME_DIR": runtime, "DBUS_SESSION_BUS_ADDRESS": "unix:path=" + runtime + "/bus"}


def scope_child(config_path: Path) -> int:
    config = bounded_json(config_path)
    paths = Paths()
    local_output(config_path, paths)
    mode = config["mode"]
    request_path = Path(config["request_path"])
    if sha(request_path) != config["request_sha256"]:
        raise Refusal("SCOPE_CHILD_REQUEST_HASH_MISMATCH")
    verified = validate_request(bounded_json(request_path), paths)
    argv = prep_argv(Path(config["prediction_path"]), mode, paths)
    if (config["prep_argv"] != argv or verified["prep_argv"] != argv
            or config["plan_sha256"] != PLAN_SHA or sha(PLAN) != PLAN_SHA):
        raise Refusal("SCOPE_CHILD_REQUEST_CHANGED")
    # Check the real cgroup and ancestors before loading anndata / allocating prep.
    scope = effective_scope_snapshot()
    if not scope["membership"].endswith("/" + config["unit"] + ".scope"):
        raise Refusal("WRONG_ACTUAL_PREP_SCOPE")
    write_new(config_path.parent / "effective_scope.json", scope)
    os.execve(str(VCC), argv, minimal_env(paths.tmp))
    return 4  # unreachable


def scope_wrapper(config_path: Path) -> int:
    config = bounded_json(config_path)
    paths = Paths()
    local_output(config_path, paths)
    log_path = Path(config["prep_log"])
    local_output(log_path, paths)
    # Dedicated uncapped scope, identical accepted OOMPolicy and no 6G/2G caps.
    command = ["systemd-run", "--user", "--scope", "--quiet", "--unit=" + config["unit"],
               "-p", "OOMPolicy=continue", "--", str(PYTHON), str(Path(__file__).resolve()),
               "--scope-child", str(config_path)]
    started = time.monotonic()
    with log_path.open("x") as handle:
        rc = subprocess.call(command, cwd=paths.worktree, env=minimal_env(paths.tmp),
                             stdout=handle, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    result = dict(mode=config["mode"], rc=rc, seconds=time.monotonic() - started,
                  command=command, prep_argv=config["prep_argv"], log=str(log_path), log_sha256=sha(log_path))
    write_new(config_path.parent / "scope_result.json", result)
    return rc


def execute(request_path: Path, paths: Paths = Paths()) -> dict:
    request = bounded_json(request_path)
    verified = validate_request(request, paths)
    mode = verified["mode"]
    # One attempt/mode; failure preserves partials and never retries automatically.
    attempt = paths.run / "prep_watch" / mode
    local_output(attempt, paths)
    attempt.parent.mkdir(parents=True, exist_ok=True)
    attempt.mkdir()
    paths.tmp.mkdir(exist_ok=True)
    unit = "vcc-mock-def-full-prep-uco-" + mode + "-" + dt.datetime.now(dt.timezone.utc).strftime("%Y%m%d%H%M%S")
    prep_log = Path(str(paths.output) + (".dry_run.log" if mode == "dryrun" else ".prep.log"))
    config = dict(mode=mode, unit=unit, prediction_path=str(verified["prediction"]),
                  prediction_sha256=verified["prediction_sha256"], prep_argv=verified["prep_argv"],
                  plan_sha256=paths.plan_sha, prep_log=str(prep_log),
                  request_path=str(request_path.resolve()), request_sha256=sha(request_path))
    config_path = attempt / "launch_config.json"
    write_new(config_path, config)
    config_path.chmod(0o444)
    wrapper = attempt / "j_prep_only.py"
    source = "import sys\nfrom pathlib import Path\nsys.path.insert(0," + repr(str(Path(__file__).resolve().parent)) + ")\nfrom candidate_prep import scope_wrapper\nraise SystemExit(scope_wrapper(Path(" + repr(str(config_path)) + ")))\n"
    with wrapper.open("x") as handle:
        handle.write(source)
    wrapper.chmod(0o444)
    module = load_watchdog(paths, attempt, unit)
    result = dict(candidate="uniform-cap-only-v1", mode=mode, started_utc=timestamp(),
                  watchdog_sha256=paths.watchdog_sha, plan_sha256=paths.plan_sha,
                  prediction_sha256=verified["prediction_sha256"], request_sha256=sha(request_path),
                  status="STARTING", account="UNKNOWN", quota="UNKNOWN", auth_required=False,
                  submit_count=0, upload_count=0, thresholds=THRESHOLDS)
    # Capture code identity before invoking; only path observers have replacement code.
    result["original_a2_watch_bytecode_sha256"] = hashlib.sha256(module.a2_watch.__code__.co_code).hexdigest()
    try:
        watch = module.a2_watch()
    except BaseException:
        # Stop only this candidate's own scope; never broad-pattern stop anything.
        subprocess.run(["systemctl", "--user", "stop", unit + ".scope"],
                       env=minimal_env(paths.tmp), capture_output=True)
        result.update(status="STOP_WATCHDOG_EXCEPTION", finished_utc=timestamp())
        write_new(attempt / "RESULT.json", result)
        raise
    result["watch"] = watch
    scope_result = bounded_json(attempt / "scope_result.json") if (attempt / "scope_result.json").exists() else {}
    result["scope_result"] = scope_result
    actual_scope_path = attempt / "effective_scope.json"
    good = (watch.get("wrapper_rc") == 0 and not watch.get("stops")
            and not watch.get("journal_oom_lines") and scope_result.get("rc") == 0 and actual_scope_path.exists())
    if good:
        result["effective_scope"] = bounded_json(actual_scope_path)
        text = prep_log.read_text()
        if mode == "dryrun":
            try:
                result["resource_gate"] = parse_dryrun(text)
                good = result["resource_gate"]["status"] == "PASS" and not paths.output.exists()
            except Refusal as error:
                result["resource_gate"] = {"status": "STOP", "reason": str(error)}
                good = False
        else:
            good = "✓ prep complete" in text and paths.output.is_file() and paths.output.stat().st_size > 0
            if good:
                digest = sha(paths.output)
                with Path(str(paths.output) + ".sha256").open("x") as handle:
                    handle.write(digest + "\n")
                record = dict(vcc=str(paths.output), vcc_sha256=digest, bytes=paths.output.stat().st_size,
                              prediction_sha256=verified["prediction_sha256"], plan_sha256=paths.plan_sha,
                              prep_contexts="A,B,C", prep_cells_per_pert=400, prep_gene_dim=18533,
                              prep_argv=verified["prep_argv"], watchdog_sha256=paths.watchdog_sha,
                              independent_artifact_audit="PENDING", submit_count=0, upload_count=0)
                write_new(Path(str(paths.output) + ".record.json"), record)
                result.update(vcc_sha256=digest, vcc_bytes=record["bytes"], independent_artifact_audit="PENDING")
    result.update(status="PASS" if good else "STOPPED_PREP_OR_RESOURCE_AUDIT", finished_utc=timestamp())
    write_new(attempt / "RESULT.json", result)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", nargs="?", type=Path)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--scope-child", type=Path)
    args = parser.parse_args()
    try:
        if args.scope_child is not None:
            return scope_child(args.scope_child)
        if args.request is None:
            parser.error("request is required")
        if args.execute:
            result = execute(args.request)
        else:
            result = validate_request(bounded_json(args.request), hash_prediction=False)
            result["prediction_hash_recalculation"] = "EXECUTE_ONLY"
        print(json.dumps(result, indent=2, default=str))
        return 0 if result.get("status", "PASS") == "PASS" else 1
    except (Refusal, OSError, ValueError, KeyError, TypeError) as error:
        print(json.dumps({"status": "STOP", "reason_type": type(error).__name__,
                          "reason": str(error), "submit_count": 0, "upload_count": 0}))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
