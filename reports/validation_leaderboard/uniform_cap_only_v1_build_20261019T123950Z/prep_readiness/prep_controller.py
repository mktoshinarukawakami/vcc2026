"""Approved candidate-only outer prep controller. Default is check-only.

No credentials or ambient environment values are read. Real execution requires
completed render/output audits; this file does not submit or upload anything.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import time

import candidate_prep as cp

HERE = Path(__file__).resolve().parent
REPORT = HERE.parent
POWER_HELPER = REPORT / "render_readiness/render_launcher.py"
POWER_HELPER_SHA = "e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003"
PREP_HELPER_SHA = "1fee296ba5fc3824679779d7a3057dc2831b41762e4f35a0f0cfd320f8384df3"
AUTHORIZATION = REPORT / "RESOURCE_AUTHORIZATION.json"
AUTHORIZATION_SHA = "08aeeb87da6b417fde0d5af126de6081dbbf3761866b438be91ddea1ed721183"


def require(test, reason):
    if not test:
        raise cp.Refusal(reason)


def ref(path, digest):
    return {"path": str(Path(path).resolve()), "sha256": digest}


def load_power_helper():
    require(cp.sha(POWER_HELPER) == POWER_HELPER_SHA, "POWER_HELPER_SOURCE_CHANGED")
    require(cp.sha(HERE / "candidate_prep.py") == PREP_HELPER_SHA, "PREP_HELPER_SOURCE_CHANGED")
    spec = importlib.util.spec_from_file_location("uniform_cap_shared_power", POWER_HELPER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_authorization(power_helper):
    require(cp.sha(AUTHORIZATION) == AUTHORIZATION_SHA, "RESOURCE_AUTHORIZATION_HASH_MISMATCH")
    require(not AUTHORIZATION.is_symlink() and AUTHORIZATION.stat().st_mode & 0o222 == 0,
            "RESOURCE_AUTHORIZATION_NOT_IMMUTABLE")
    authorization = cp.bounded_json(AUTHORIZATION)
    power_helper.require_authorization(authorization,
        required_actions=("candidate_prep", "temporary_ac_sleep_change_restore"))
    policy = authorization.get("prep", {})
    require(policy == {"MemoryMax": "uncapped", "MemorySwapMax": "uncapped",
                       "OOMPolicy": "continue", "watchdog_source_sha256": cp.WATCHDOG_SHA},
            "APPROVED_PREP_ENVELOPE_MISMATCH")
    evidence = Path(authorization["approval_evidence"])
    require(cp.sha(evidence) == authorization.get("approval_evidence_sha256"),
            "USER_APPROVAL_EVIDENCE_HASH_MISMATCH")
    require(cp.sha(cp.PLAN) == cp.PLAN_SHA and cp.PLAN.stat().st_mode & 0o222 == 0,
            "FROZEN_PLAN_CHANGED")
    return authorization


def initial_request(args):
    require(args.mode in {"dryrun", "full"}, "BAD_MODE")
    require(re.fullmatch(r"[a-f0-9]{64}", args.prediction_sha256) is not None,
            "PREDICTION_SHA_REQUIRED")
    cp.local_output(args.prediction, cp.Paths())
    require(args.prediction.is_file() and args.prediction.stat().st_size > 0,
            "PREDICTION_MISSING")
    require(not (cp.RUN / "prep_watch" / args.mode).exists(), "PREP_MODE_ALREADY_ATTEMPTED_NO_AUTOMATIC_RETRY")
    request = {"candidate": "uniform-cap-only-v1", "mode": args.mode,
               "prediction_path": str(args.prediction.resolve()), "prediction_sha256": args.prediction_sha256,
               "plan_path": str(cp.PLAN), "plan_sha256": cp.PLAN_SHA,
               "resource_authorization": ref(AUTHORIZATION, AUTHORIZATION_SHA)}
    for name in ("input_audit", "render_audit", "one_variable_audit"):
        request[name] = ref(getattr(args, name), getattr(args, name + "_sha256"))
        receipt = cp.checked_receipt(request[name])
        cp.require_pass(receipt, name.upper())
        if name != "input_audit":
            require(receipt.get("prediction_sha256") == args.prediction_sha256,
                    name.upper() + "_PREDICTION_MISMATCH")
    if args.mode == "full":
        require(args.dryrun_receipt is not None and args.dryrun_receipt_sha256 is not None,
                "FULL_REQUIRES_PINNED_DRYRUN_RESULT")
        request["dryrun_receipt"] = ref(args.dryrun_receipt, args.dryrun_receipt_sha256)
        dry = cp.checked_receipt(request["dryrun_receipt"])
        cp.require_pass(dry, "DRYRUN")
        require(dry.get("mode") == "dryrun" and dry.get("prediction_sha256") == args.prediction_sha256
                and dry.get("plan_sha256") == cp.PLAN_SHA
                and dry.get("watchdog_sha256") == cp.WATCHDOG_SHA
                and dry.get("resource_gate", {}).get("status") == "PASS",
                "DRYRUN_PROVENANCE_MISMATCH")
    return request


def ac_stable_60s(power_helper, *, monotonic=time.monotonic, sleep=time.sleep):
    start = monotonic()
    samples = 0
    while True:
        require(power_helper.ac_online() == 1, "AC_OFFLINE_DURING_60S_PREFLIGHT")
        samples += 1
        elapsed = monotonic() - start
        if elapsed >= 60.0:
            return {"samples": samples, "elapsed_monotonic_s": elapsed, "status": "PASS"}
        sleep(min(5.0, 60.0 - elapsed))


def fresh_preflight(power_helper, power, request, *, ac_checker=ac_stable_60s,
                    meminfo_path=Path("/proc/meminfo"), psi_path=cp.APP / "memory.pressure"):
    stable = ac_checker(power_helper)
    snap = power.snapshot()
    require(snap["sleep_ac_seconds"] == 0 and snap["hibernate_ac_seconds"] == 0 and snap["lid_ac"] == 0,
            "AC_SLEEP_HIBERNATE_OR_LID_PREFLIGHT_FAILED")
    require(power_helper.ac_online() == 1, "AC_OFFLINE_AT_FINAL_PREFLIGHT")
    reboot = power_helper.reboot_state()
    require(reboot.get("cbc_reboot_pending") is False and reboot.get("wu_reboot_required") is False,
            "REBOOT_PENDING_OR_UNKNOWN")
    heavy = power_helper.other_heavy_processes()
    require(not heavy, "OTHER_HEAVY_PROCESS")
    memory = {}
    for line in meminfo_path.read_text().splitlines():
        key, value = line.split(":", 1)
        if key in {"MemTotal", "MemAvailable", "SwapTotal", "SwapFree"}:
            memory[key] = int(value.split()[0]) * 1024
    require(set(memory) == {"MemTotal", "MemAvailable", "SwapTotal", "SwapFree"},
            "MEMINFO_FIELDS_UNKNOWN")
    require(memory["SwapFree"] >= 45 * cp.GIB, "SWAP_FREE_BELOW_45_GIB")
    disk = shutil.disk_usage(cp.RUN)
    require(disk.free >= 100 * cp.GIB, "DISK_FREE_BELOW_100_GIB")
    psi_text = psi_path.read_text()
    values = re.findall(r"(?m)^full .*\bavg60=([\d.]+)(?:\s|$)", psi_text)
    require(len(values) == 1 and math.isfinite(float(values[0])) and float(values[0]) >= 0,
            "CGROUP_PSI_UNAVAILABLE")
    preflight = {"status": "PASS", "utc": cp.timestamp(), "for_mode": request["mode"],
                 "prediction_sha256": request["prediction_sha256"], "power_snapshot": snap,
                 "ac_stability": stable, "reboot": reboot, "memory_bytes": memory,
                 "swap_free_bytes": memory["SwapFree"], "disk_free_bytes": disk.free,
                 "cgroup_psi_path": str(psi_path), "cgroup_psi_full_avg60": float(values[0]),
                 "other_heavy_processes": [], "ac_online_60s": True, "sleep_on_ac_never": True,
                 "lid_close_on_ac_do_nothing": True, "no_reboot_pending": True,
                 "no_other_heavy_process": True, "sufficient_disk": True,
                 "cgroup_psi_available": True, "fresh_live_check": True,
                 "disk_over_200gb_boundary_recorded": True,
                 "disk_boundary_evidence": str(REPORT / "USER_RESOURCE_APPROVAL.json"),
                 "actual_uncapped_scope_proof": "MUST_PASS_INSIDE_EXISTING_PREP_SCOPE_CHILD_BEFORE_EXEC",
                 "account": "UNKNOWN", "quota": "UNKNOWN", "auth_required": False}
    cp.resource_gate(preflight, request["mode"], request["prediction_sha256"])
    return preflight


def require_owned_prep_unit(unit):
    require(re.fullmatch(r"vcc-mock-def-full-prep-uco-(?:dryrun|full)-\d{14}\.scope", unit) is not None,
            "REFUSE_NONCANDIDATE_PREP_UNIT")


def owned_prep_state(unit, *, runner=subprocess.run):
    require_owned_prep_unit(unit)
    result = runner(["systemctl", "--user", "show", unit, "--no-pager",
                     "--property=LoadState", "--property=ActiveState", "--property=ControlGroup"],
                    capture_output=True, text=True, timeout=15)
    state = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    require(set(state) == {"LoadState", "ActiveState", "ControlGroup"}, "PREP_SCOPE_STATE_UNKNOWN")
    state["query_returncode"] = result.returncode
    return state


def require_prep_empty(unit, state, cgroup_base=Path("/sys/fs/cgroup")):
    require_owned_prep_unit(unit)
    if state["LoadState"] == "not-found":
        require(state["ActiveState"] == "inactive" and state["ControlGroup"] == "",
                "COLLECTED_PREP_SCOPE_INCONSISTENT")
        return
    require(state["query_returncode"] == 0 and state["LoadState"] == "loaded"
            and state["ActiveState"] == "inactive", "PREP_SCOPE_NOT_VERIFIED_INACTIVE")
    if state["ControlGroup"]:
        base = cgroup_base.resolve()
        cg = (base / state["ControlGroup"].lstrip("/")).resolve()
        require(cg.is_relative_to(base) and cg.name == unit, "PREP_SCOPE_PATH_MISMATCH")
        if cg.exists():
            for procs in cg.rglob("cgroup.procs"):
                require(not procs.read_text().strip(), "PREP_SCOPE_HAS_REMAINING_PROCESSES")


def cleanup_prep(config_path, events, *, state_reader=owned_prep_state,
                 runner=subprocess.run, empty_checker=require_prep_empty):
    if not config_path.exists():
        return {"status": "NO_PREP_LAUNCH_CONFIG_CREATED"}
    config = cp.bounded_json(config_path)
    unit = config["unit"] + ".scope"
    require_owned_prep_unit(unit)
    old_mask = signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGINT, signal.SIGTERM})
    try:
        before = state_reader(unit)
        if before["LoadState"] == "not-found":
            empty_checker(unit, before)
            result = {"status": "COLLECTED_PREP_SCOPE_ABSENCE_VERIFIED", "unit": unit, "state": before}
        else:
            stop = runner(["systemctl", "--user", "stop", unit], capture_output=True, text=True, timeout=30)
            require(stop.returncode == 0, "PREP_SCOPE_STOP_FAILED_MANUAL_REVIEW")
            after = state_reader(unit)
            empty_checker(unit, after)
            result = {"status": "PREP_SCOPE_STOPPED_AND_EMPTY", "unit": unit, "before": before, "after": after}
        events({"event": "PREP_SCOPE_CLEANUP_BEFORE_POWER_RESTORE", "utc": cp.timestamp(), "result": result})
        return result
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, old_mask)


def parse_journal_peaks(text):
    lines = [line for line in text.splitlines() if "Consumed " in line]
    row = {"status": "UNKNOWN", "memory_peak_bytes": "UNKNOWN", "swap_peak_bytes": "UNKNOWN",
           "rss_peak": "NOT_AVAILABLE_FROM_SYSTEMD_JOURNAL",
           "precision": "systemd journal display is rounded; not exact allocation bytes"}
    if not lines:
        return row
    row["consumed_line"] = lines[-1]
    units = {"B": 1, "K": 2 ** 10, "M": 2 ** 20, "G": 2 ** 30, "T": 2 ** 40}
    for kind, label in (("memory_peak_bytes", "memory peak"), ("swap_peak_bytes", "memory swap peak")):
        hits = re.findall(r"([\d.]+)([BKMGT]?) " + label + r"\b", lines[-1])
        if len(hits) == 1:
            value, unit = hits[0]
            try:
                number = float(value)
            except ValueError:
                continue
            if math.isfinite(number) and number >= 0:
                row[kind] = number * units[unit or "B"]
    if row["memory_peak_bytes"] != "UNKNOWN":
        row["status"] = "JOURNAL_MEMORY_PEAK_CAPTURED"
    return row


def journal_receipt(config_path, attempt, *, runner=subprocess.run):
    if not config_path.exists():
        return {"status": "UNKNOWN_NO_LAUNCH_CONFIG"}
    unit = cp.bounded_json(config_path)["unit"] + ".scope"
    require_owned_prep_unit(unit)
    result = runner(["journalctl", "--user", "-u", unit, "--no-pager", "-o", "cat"],
                    capture_output=True, text=True, timeout=15)
    path = attempt / "scope_journal.log"
    with path.open("x") as handle:
        handle.write(result.stdout)
        handle.write(result.stderr)
    receipt = parse_journal_peaks(result.stdout) if result.returncode == 0 else parse_journal_peaks("")
    receipt.update(unit=unit, journal_returncode=result.returncode,
                   journal_path=str(path), journal_sha256=cp.sha(path), utc=cp.timestamp())
    cp.write_new(attempt / "JOURNAL_RESOURCES.json", receipt)
    return receipt


def controlled_prep(power_helper, power, authorization, request, attempt, event_sink,
                    *, executor=cp.execute, preflight_builder=fresh_preflight,
                    cleaner=cleanup_prep):
    power_helper.require_authorization(authorization,
        required_actions=("candidate_prep", "temporary_ac_sleep_change_restore"))
    config_path = cp.RUN / "prep_watch" / request["mode"] / "launch_config.json"
    # This handler converts SIGTERM/SIGINT into exceptions. Cleanup's finally
    # executes inside the power context, before captured AC180 is restored.
    with power_helper.temporary_ac_sleep(power, authorization, event_sink):
        try:
            preflight = preflight_builder(power_helper, power, request)
            preflight_path = attempt / "RESOURCE_PREFLIGHT.json"
            cp.write_new(preflight_path, preflight); preflight_path.chmod(0o444)
            request = dict(request, resource_preflight=ref(preflight_path, cp.sha(preflight_path)))
            request_path = attempt / "PREP_REQUEST.json"
            cp.write_new(request_path, request); request_path.chmod(0o444)
            result = executor(request_path)
        finally:
            cleaner(config_path, event_sink)
    return result


def main(args):
    attempt = args.attempt_dir.absolute()
    require(attempt.parent.resolve() == HERE and attempt.is_relative_to(HERE), "NEW_DIRECT_CHILD_ATTEMPT_REQUIRED")
    attempt.mkdir(exist_ok=False)
    events_path = attempt / "events.jsonl"
    events_path.touch(exist_ok=False)
    def event_sink(value):
        with events_path.open("a") as handle:
            handle.write(json.dumps(value, allow_nan=False) + "\n")
    result = {"status": "STOP_BEFORE_PREP", "started_utc": cp.timestamp(), "mode": args.mode,
              "real_prep_exec_requested": args.execute, "account": "UNKNOWN", "quota": "UNKNOWN",
              "auth_is_build_gate": False, "submit_count": 0, "upload_count": 0, "safe_changes": 0}
    config_path = cp.RUN / "prep_watch" / args.mode / "launch_config.json"
    try:
        power_helper = load_power_helper()
        authorization = load_authorization(power_helper)
        request = initial_request(args)
        result.update(plan_sha256=cp.PLAN_SHA, prediction_sha256=args.prediction_sha256,
                      authorization_sha256=AUTHORIZATION_SHA, controller_sha256=cp.sha(Path(__file__)),
                      prep_helper_sha256=PREP_HELPER_SHA, power_helper_sha256=POWER_HELPER_SHA)
        if not args.execute:
            result["status"] = "CHECK_ONLY_NO_PREP_OR_POWER_CHANGE"
        else:
            # Gates that do not require temporary power0 run before mutation.
            require(power_helper.ac_online() == 1, "AC_OFFLINE_BEFORE_POWER_CHANGE")
            power_helper.reboot_state()
            require(not power_helper.other_heavy_processes(), "OTHER_HEAVY_PROCESS_BEFORE_POWER_CHANGE")
            prep = controlled_prep(power_helper, power_helper.WindowsPower(), authorization,
                                   request, attempt, event_sink)
            result["prep_result_status"] = prep.get("status")
            result["prep_result_path"] = str(cp.RUN / "prep_watch" / args.mode / "RESULT.json")
            result["prep_result_sha256"] = cp.sha(Path(result["prep_result_path"]))
            result["status"] = "PREP_PASS_PENDING_INDEPENDENT_ARTIFACT_AUDIT" if prep.get("status") == "PASS" else "PREP_STOPPED"
    except BaseException as error:
        result.update(status="STOP_PREP_CONTROLLER_REVIEW", failure_type=type(error).__name__, failure=str(error))
    finally:
        # Separate append-only evidence: do not edit the helper's immutable RESULT.
        if args.execute:
            try:
                result["journal_resources"] = journal_receipt(config_path, attempt)
            except BaseException as error:
                result["journal_resources"] = {"status": "UNKNOWN", "failure_type": type(error).__name__}
        result["finished_utc"] = cp.timestamp()
        cp.write_new(attempt / "CONTROLLER_RESULT.json", result)
    print(json.dumps(result, indent=2))
    return 0 if result["status"] in {"CHECK_ONLY_NO_PREP_OR_POWER_CHANGE", "PREP_PASS_PENDING_INDEPENDENT_ARTIFACT_AUDIT"} else 1


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=("dryrun", "full"))
    parser.add_argument("--prediction", required=True, type=Path)
    parser.add_argument("--prediction-sha256", required=True)
    for key in ("render-audit", "one-variable-audit", "input-audit"):
        parser.add_argument("--" + key, required=True, type=Path)
        parser.add_argument("--" + key + "-sha256", required=True)
    parser.add_argument("--dryrun-receipt", type=Path)
    parser.add_argument("--dryrun-receipt-sha256")
    parser.add_argument("--attempt-dir", required=True, type=Path)
    parser.add_argument("--execute", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    raise SystemExit(main(parse_args()))
