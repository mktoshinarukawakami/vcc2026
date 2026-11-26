"""Readiness-only, pure snapshot evaluator. No process, host or artifact IO.

`load_ruleset` reads this directory's JSON explicitly; evaluation functions only
consume caller-supplied facts. They never launch, stop or monitor real work.
Mock and production use exactly the same rules and canonical hash.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

EXPECTED_RULESET_SHA256 = "3518cf50636b2d436dc8e9f10bc08bf670d19cc11f5a18c03b0cf1e3e39e2e4f"
IDENTITY_CHECKS = (
    "input_hash_identity", "semantic_identity", "output_validation",
    "resolved_spec_identity", "gate_ready_for_prep", "command_identity",
    "prep_inputs_identity", "dry_run_identity", "dry_run_rc_and_targets",
    "mode_metadata", "tool_identity", "tracked_source_identity",
)
COMPLETION_CHECKS = (
    "scope_records_present", "no_scope_oom", "no_journal_oom",
    "no_submit_artifact", "record_input_is_validated_prediction",
    "dimensions_and_contexts_verified", "targets_verified", "prep_complete_line",
    "mode_metadata_verified", "prep_inputs_unchanged", "dry_run_log_unchanged",
)
IO_KEYS = ("rchar", "wchar", "read_bytes", "write_bytes")


class SnapshotError(ValueError):
    """Missing/invalid evidence cannot become a healthy snapshot."""


def canonical_sha256(value):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"),
                     ensure_ascii=False, allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def load_ruleset():
    """Explicit local JSON read only; never import the old orchestrator."""
    with Path(__file__).with_name("RULESET.json").open() as handle:
        rules = json.load(handle)
    verify_ruleset(rules)
    return rules


def verify_ruleset(rules):
    if canonical_sha256(rules) != EXPECTED_RULESET_SHA256:
        raise SnapshotError("RULESET_HASH_MISMATCH")


def _mode(mode, rules):
    verify_ruleset(rules)
    if mode not in rules["modes"]:
        raise SnapshotError("UNKNOWN_MODE")


def _number(row, name, *, minimum=None):
    value = row.get(name)
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise SnapshotError(f"MISSING_OR_NONFINITE:{name}")
    if minimum is not None and value < minimum:
        raise SnapshotError(f"OUT_OF_RANGE:{name}")
    return value


def _bool(row, name):
    value = row.get(name)
    if type(value) is not bool:
        raise SnapshotError(f"MISSING_OR_NONBOOLEAN:{name}")
    return value


def _assertions(row, key, required):
    checks = row.get(key)
    if not isinstance(checks, dict) or set(checks) != set(required):
        raise SnapshotError(f"INCOMPLETE_ASSERTION_SET:{key}")
    if any(type(value) is not bool for value in checks.values()):
        raise SnapshotError(f"INVALID_ASSERTION_VALUE:{key}")
    return [name for name in required if not checks[name]]


def _result(mode, status, stops=(), observed=(), incomplete=()):
    return {"mode": mode, "ruleset_sha256": EXPECTED_RULESET_SHA256,
            "status": status, "stop_codes": list(dict.fromkeys(stops)),
            "observed_codes": list(dict.fromkeys(observed)),
            "incomplete_evidence": list(dict.fromkeys(incomplete)),
            "operational_activation": "NOT_DONE", "real_monitoring_performed": False,
            "launch_or_signal_authorized": False}


def evaluate_prestart(mode, snapshot, rules):
    """Apply old prestart gates to supplied facts; READY never launches work."""
    _mode(mode, rules)
    limits = rules["prestart"]
    try:
        stops = [f"IDENTITY:{name}" for name in _assertions(snapshot, "identity_checks", IDENTITY_CHECKS)]
        required = {
            "ac_online": True, "sleep_on_ac_never": True,
            "reboot_pending": False, "cgroup_psi_available": True,
            "no_other_heavy_process": True, "output_path_empty": True,
            "preptmp_empty": True,
        }
        for field, expected in required.items():
            if _bool(snapshot, field) != expected:
                stops.append("PRESTART:" + field)
        if _number(snapshot, "swap_free_bytes", minimum=0) < limits["swap_free_min_bytes"]:
            stops.append("PRESTART:SWAPFREE_LT_45GIB")
        if _number(snapshot, "disk_free_bytes", minimum=0) < limits["disk_free_min_bytes"]:
            stops.append("PRESTART:DISKFREE_LT_80GIB")
        return _result(mode, "STOP" if stops else "READY_EVIDENCE_ONLY", stops)
    except SnapshotError as exc:
        return _result(mode, "BLOCK_MONITOR_INPUT", incomplete=[str(exc)])


def _running_sample(sample):
    out = {}
    for key in ("wall_s", "monotonic_s"):
        out[key] = _number(sample, key)
    for key in ("swap_total_bytes", "swap_free_bytes", "mem_available_bytes"):
        out[key] = _number(sample, key, minimum=0)
    if out["swap_total_bytes"] <= 0 or out["swap_free_bytes"] > out["swap_total_bytes"]:
        raise SnapshotError("INVALID_SWAP_CAPACITY")
    for key in ("ac_online", "sleep_on_ac_never", "reboot_pending", "scope_present",
                "journal_oom", "journal_clock_jump"):
        out[key] = _bool(sample, key)
    if "process_exit_code" not in sample:
        raise SnapshotError("MISSING_PROCESS_EXIT_STATE")
    rc = sample["process_exit_code"]
    if rc is not None and type(rc) is not int:
        raise SnapshotError("INVALID_PROCESS_EXIT_CODE")
    out["process_exit_code"] = rc
    if out["scope_present"]:
        # An absent PSI value is a source-defined monitor-unavailable stop.
        out["psi_full_avg60"] = sample.get("psi_full_avg60")
        if out["psi_full_avg60"] is not None:
            out["psi_full_avg60"] = _number(sample, "psi_full_avg60", minimum=0)
        for key in ("cgroup_cpu_usec", "tree_cpu_s", "scope_swap_peak_bytes", "tmp_files"):
            out[key] = _number(sample, key, minimum=0)
        if "fs_marker" not in sample:
            raise SnapshotError("MISSING_FILESYSTEM_PROGRESS_MARKER")
        out["fs_marker"] = json.dumps(sample["fs_marker"], sort_keys=True, allow_nan=False)
        counters = sample.get("tree_io")
        if not isinstance(counters, dict) or set(counters) != set(IO_KEYS):
            raise SnapshotError("INCOMPLETE_TREE_IO_COUNTERS")
        out["tree_io"] = sum(_number(counters, key, minimum=0) for key in IO_KEYS)
    return out


def evaluate_running(mode, snapshots, rules):
    """Evaluate a chronological trace without any clock/process/filesystem reads.

    No stop is reset by a later healthy sample. Missing input is an explicit
    readiness block, not the old source's implicit CPU=None -> 0 fallback.
    """
    _mode(mode, rules)
    r = rules["runtime"]
    stops, observed, incomplete, history = [], [], [], []
    previous = None
    psi_start = ac_off_start = None
    last_rc = None
    try:
        if not snapshots:
            raise SnapshotError("NO_RUNTIME_SNAPSHOTS")
        for raw in snapshots:
            s = _running_sample(raw)
            t, wall = s["monotonic_s"], s["wall_s"]
            if previous is not None:
                gap = t - previous["monotonic_s"]
                if gap < 0:
                    raise SnapshotError("NONMONOTONIC_TRACE")
                jump = wall - previous["wall_s"] - gap
                if gap > r["monitor_gap_stop_gt_s"]:
                    stops.append("STOP_MONITOR_GAP")
                if abs(jump) > r["clock_jump_stop_abs_gt_s"]:
                    stops.append("H_CLOCK_JUMP")
                if previous["process_exit_code"] is not None:
                    raise SnapshotError("SAMPLE_AFTER_PROCESS_EXIT")
            previous, last_rc = s, s["process_exit_code"]
            used = s["swap_total_bytes"] - s["swap_free_bytes"]
            if used >= r["swap_used_stop_ge_fraction"] * s["swap_total_bytes"]:
                stops.append("C_SWAP_90PCT")
            if s["swap_free_bytes"] < r["swap_free_stop_lt_bytes"]:
                stops.append("D_SWAPFREE_LT_8GIB")
            if not s["ac_online"]:
                if ac_off_start is None:
                    ac_off_start = t
                if t - ac_off_start > r["ac_off_stop_gt_s"]:
                    stops.append("G_AC_LOST")
            else:
                ac_off_start = None
            if s["mem_available_bytes"] < r["mem_available_observe_lt_bytes"]:
                observed.append("MEMAVAILABLE_LT_1GIB")
            if s["reboot_pending"]:
                observed.append("REBOOT_PENDING")
            if not s["sleep_on_ac_never"]:
                observed.append("SLEEP_ON_AC_CHANGED_NOT_IN_LEGACY_RUNTIME_LOOP")
            if s["journal_oom"]:
                stops.append("B_JOURNAL_OOM")
            if s["journal_clock_jump"]:
                stops.append("H_CLOCK_JUMP_JOURNAL")
            if s["scope_present"]:
                if s["psi_full_avg60"] is None:
                    stops.append("MONITOR_UNAVAILABLE")
                elif s["psi_full_avg60"] >= r["psi_full_avg60_stop_ge_percent"]:
                    if psi_start is None:
                        psi_start = t
                    if t - psi_start >= r["psi_streak_stop_ge_s"]:
                        stops.append("E_PSI_FULL_AVG60_GE_50_300S")
                else:
                    psi_start = None
                if s["scope_swap_peak_bytes"] > r["scope_swap_peak_observe_gt_bytes"]:
                    observed.append("SWAP_GT_4GIB")
                h = dict(mono=t, fs=s["fs_marker"], n=s["tmp_files"], cpu=s["cgroup_cpu_usec"],
                         tcpu=s["tree_cpu_s"], io=s["tree_io"], swap=used)
                history.append(h)
                history = [x for x in history if t - x["mono"] <= r["no_progress_window_s"] + r["history_retention_extra_s"]]
                old = [x for x in history if t - x["mono"] >= r["no_progress_window_s"]]
                if old:
                    h0 = old[-1]
                    h5 = [x for x in history if t - x["mono"] >= r["no_progress_recent_swap_window_s"]][-1]
                    window = history[history.index(h0):]
                    if (all(x["fs"] == h0["fs"] and x["n"] == h0["n"] for x in window)
                        and h["cpu"] - h0["cpu"] < r["no_progress_cgroup_cpu_delta_lt_s"] * 1e6
                        and h["tcpu"] - h0["tcpu"] < r["no_progress_tree_cpu_delta_lt_s"]
                        and h["io"] - h0["io"] < r["no_progress_tree_io_delta_lt_bytes"]
                        and used - h0["swap"] > r["no_progress_swap_growth_gt_bytes"]
                        and used > h5["swap"]):
                        stops.append("F_NO_PROGRESS_30MIN_SWAP_GROWING")
            else:
                incomplete.append("PREP_SCOPE_NOT_OBSERVED")
            if last_rc is not None and last_rc != 0:
                stops.append("PROCESS_EXIT_NONZERO_OR_SIGNAL")
    except (SnapshotError, TypeError, ValueError) as exc:
        incomplete.append(str(exc))
    status = ("STOP" if stops else "BLOCK_MONITOR_INPUT" if incomplete else
              "EXITED_NEEDS_COMPLETION_EVIDENCE" if last_rc == 0 else "RUNNING_EVIDENCE_ONLY")
    return _result(mode, status, stops, observed, incomplete)


def evaluate_completion(mode, snapshot, running_result, rules):
    """Judge supplied final hashes/COMPLETE/exit facts; never hash a real file."""
    _mode(mode, rules)
    stops = []
    try:
        if (running_result.get("ruleset_sha256") != EXPECTED_RULESET_SHA256
            or running_result.get("mode") != mode
            or running_result.get("status") != "EXITED_NEEDS_COMPLETION_EVIDENCE"
            or running_result.get("stop_codes") or running_result.get("incomplete_evidence")):
            stops.append("RUNTIME_NOT_SUCCESSFULLY_EXITED_AND_VERIFIED")
        for key in ("wrapper_rc", "prep_rc"):
            if type(snapshot.get(key)) is not int or snapshot[key] != 0:
                stops.append("COMPLETION:" + key)
        for key, expected in (("state_status", "PASS"), ("gate_state", "COMPLETE")):
            if snapshot.get(key) != expected:
                stops.append("COMPLETION:" + key)
        if not _bool(snapshot, "artifact_exists") or _number(snapshot, "artifact_bytes", minimum=0) <= 0:
            stops.append("COMPLETION:ARTIFACT_MISSING_OR_EMPTY")
        stops.extend("COMPLETION:" + name for name in _assertions(snapshot, "checks", COMPLETION_CHECKS))
        fields = ("actual_sha256", "sidecar_sha256", "record_sha256", "state_sha256")
        values = [snapshot.get(key) for key in fields]
        if not all(isinstance(v, str) and len(v) == 64 and all(c in "0123456789abcdef" for c in v) for v in values):
            stops.append("COMPLETION:HASH_EVIDENCE_MISSING_OR_INVALID")
        elif len(set(values)) != 1:
            stops.append("COMPLETION:ARTIFACT_HASH_MISMATCH")
        return _result(mode, "STOP" if stops else "COMPLETE_EVIDENCE_ONLY", stops,
                       running_result.get("observed_codes", []))
    except SnapshotError as exc:
        return _result(mode, "BLOCK_MONITOR_INPUT", stops, incomplete=[str(exc)])
