"""Lifecycle-only safety: never restore finite AC sleep with a live/unknown job.

Only exact owned candidate scopes may be stopped. Stop, TERM, KILL are bounded;
all success claims require a fresh inactive/empty scope observation. No science,
authentication, resource ceiling, watchdog threshold, or process exemption lives here.
"""
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
import re
import signal
import subprocess
import time


class SafetyStop(RuntimeError):
    pass


class PowerRestoreDeferred(SafetyStop):
    pass


@dataclass
class RestoreGate:
    safe_to_restore: bool = True
    scope_unit: str | None = None
    cleanup_status: str = "NO_SCOPE_LAUNCHED"
    events: list = field(default_factory=list)

    def pending(self, unit=None):
        self.safe_to_restore = False
        self.scope_unit = unit
        self.cleanup_status = "SCOPE_MAY_BE_ACTIVE_CLEANUP_REQUIRED"

    def verified(self, unit, status):
        self.safe_to_restore = True
        self.scope_unit = unit
        self.cleanup_status = status


def require(test, reason):
    if not test:
        raise SafetyStop(reason)


def require_owned_unit(unit):
    require(isinstance(unit, str) and (
        re.fullmatch(r"uniform-cap-only-v1-render-\d{8}t\d{6}-[a-f0-9]{8}\.scope", unit)
        or re.fullmatch(r"vcc-mock-def-full-prep-uco-(?:dryrun|full)-\d{14}\.scope", unit)),
        "REFUSE_NONCANDIDATE_SCOPE")


def scope_state(unit, *, runner=subprocess.run):
    require_owned_unit(unit)
    result = runner(["systemctl", "--user", "show", unit, "--no-pager",
                     "--property=LoadState", "--property=ActiveState", "--property=ControlGroup"],
                    capture_output=True, text=True, timeout=15)
    state = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    require(set(state) == {"LoadState", "ActiveState", "ControlGroup"}, "OWNED_SCOPE_STATE_UNKNOWN")
    state["query_returncode"] = result.returncode
    return state


def require_empty(unit, state, *, cgroup_base=Path("/sys/fs/cgroup")):
    require_owned_unit(unit)
    if state["LoadState"] == "not-found":
        require(state["ActiveState"] == "inactive" and state["ControlGroup"] == "",
                "COLLECTED_SCOPE_STATE_INCONSISTENT")
        return
    require(state["query_returncode"] == 0 and state["LoadState"] == "loaded"
            and state["ActiveState"] == "inactive", "SCOPE_NOT_VERIFIED_INACTIVE")
    if state["ControlGroup"]:
        base = cgroup_base.resolve()
        path = (base / state["ControlGroup"].lstrip("/")).resolve()
        require(path.is_relative_to(base) and path.name == unit, "OWNED_SCOPE_CGROUP_PATH_MISMATCH")
        if path.exists():
            for proc_file in path.rglob("cgroup.procs"):
                require(proc_file.resolve().is_relative_to(path), "OWNED_SCOPE_CGROUP_SYMLINK")
                require(not proc_file.read_text().strip(), "OWNED_SCOPE_HAS_REMAINING_PROCESSES")


def cleanup_owned_scope(unit, gate, *, driver=None, runner=subprocess.run,
                        reader=scope_state, empty_checker=require_empty,
                        sleep=time.sleep):
    """Exact scope stop with escalation, then independently verify empty.

    The driver is the exact Popen object returned by our launcher, never a pid
    search. Driver exit never substitutes for real scope state verification.
    """
    require_owned_unit(unit)
    gate.pending(unit)
    old_mask = signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGINT, signal.SIGTERM})
    record = {"unit": unit, "attempts": [], "status": "CLEANUP_PENDING"}
    try:
        def verify():
            try:
                current = reader(unit)
                empty_checker(unit, current)
                record["verified_state"] = current
                return True
            except Exception as error:
                record.setdefault("verification_failures", []).append({"type": type(error).__name__,
                                                                         "reason": str(error)})
                return False

        empty = verify()
        commands = [
            (["systemctl", "--user", "stop", unit], 30),
            (["systemctl", "--user", "kill", "--kill-whom=all", "--signal=SIGTERM", unit], 15),
            (["systemctl", "--user", "kill", "--kill-whom=all", "--signal=SIGKILL", unit], 15),
        ]
        for command, timeout in commands:
            if empty:
                break
            attempt = {"argv": command}
            try:
                attempt["returncode"] = runner(command, capture_output=True, text=True,
                                                timeout=timeout).returncode
            except Exception as error:
                attempt.update(failure_type=type(error).__name__, failure=str(error))
            record["attempts"].append(attempt)
            # Signals may require a short scheduling interval; requery every
            # time, retaining original success criteria rather than guessing.
            for count in range(3):
                if count:
                    sleep(0.25)
                if verify():
                    empty = True
                    break
        require(empty, "OWNED_SCOPE_CLEANUP_FAILED_RESTORE_DEFERRED")
        if driver is not None and driver.poll() is None:
            driver_actions = []
            for action in ("wait", "terminate", "kill"):
                try:
                    if action != "wait":
                        getattr(driver, action)()
                    driver.wait(timeout=5)
                except (subprocess.TimeoutExpired, ProcessLookupError) as error:
                    driver_actions.append({"action": action, "result": type(error).__name__})
                else:
                    driver_actions.append({"action": action, "result": "EXITED"})
                if driver.poll() is not None:
                    break
            record["driver_actions"] = driver_actions
            require(driver.poll() is not None, "OWNED_DRIVER_EXIT_UNKNOWN_RESTORE_DEFERRED")
        # Reverify after client cleanup; no race-prone use of its exit as proof.
        require(verify(), "OWNED_SCOPE_FINAL_RECHECK_FAILED_RESTORE_DEFERRED")
        record["status"] = "OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY"
        gate.verified(unit, record["status"])
        gate.events.append(record)
        return record
    except BaseException:
        record["status"] = "CLEANUP_FAILED_POWER_RESTORE_DEFERRED"
        gate.cleanup_status = record["status"]
        gate.events.append(record)
        raise
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, old_mask)


@contextmanager
def temporary_ac_sleep(power, authorization, event_sink, *, original, gate):
    """Same approved AC180→0 behavior, guarded restoration after exact cleanup."""
    original.require_authorization(authorization, required_actions=("temporary_ac_sleep_change_restore",))
    captured = power.snapshot()
    original.require(captured["sleep_ac_seconds"] == 180,
                     "captured AC sleep differs from approved original180seconds")
    original.require(captured["scheme_guid"] == captured["active_guid"], "original scheme is not active")
    original.require(captured["lid_ac"] == 0 and captured["hibernate_ac_seconds"] == 0,
                     "lid/hibernate preflight failed; no automatic change allowed")
    event_sink({"event": "POWER_ORIGINAL_BEFORE_MUTATION", "utc": original.now(), "snapshot": captured})
    state = {"cleanup": False, "deferred_signals": []}
    previous = {s: signal.getsignal(s) for s in (signal.SIGINT, signal.SIGTERM)}
    def handler(signum, frame):
        if state["cleanup"]:
            state["deferred_signals"].append(signum)
        else:
            raise original.StopRequested(signum)
    for signum in previous:
        signal.signal(signum, handler)
    dirty = False
    try:
        dirty = True
        power.set_ac_sleep(captured["scheme_guid"], 0)
        current = power.snapshot(captured["scheme_guid"])
        original.require(current["active_guid"] == captured["scheme_guid"]
                         and current["sleep_ac_seconds"] == 0, "temporary AC sleep0 not effective")
        for key in ("sleep_dc_seconds", "hibernate_ac_seconds", "hibernate_dc_seconds", "lid_ac", "lid_dc"):
            original.require(current[key] == captured[key], "non-AC-sleep setting changed:" + key)
        event_sink({"event": "POWER_TEMPORARY_SLEEP_0_VERIFIED", "utc": original.now(), "snapshot": current})
        yield current
    finally:
        state["cleanup"] = True
        try:
            if dirty and not gate.safe_to_restore:
                event_sink({"event": "POWER_RESTORE_DEFERRED_OWNED_SCOPE_NOT_VERIFIED_EMPTY",
                            "utc": original.now(), "scope_unit": gate.scope_unit,
                            "cleanup_status": gate.cleanup_status, "captured_snapshot": captured,
                            "power_setting": "AC_SLEEP0_LEFT_IN_PLACE_PENDING_MANUAL_REVIEW",
                            "manual_action": "Stop exact owned scope and verify inactive/empty before restoring captured180seconds",
                            "deferred_signals": state["deferred_signals"]})
                raise PowerRestoreDeferred("OWNED_SCOPE_NOT_VERIFIED_EMPTY_AC_SLEEP0_RESTORE_DEFERRED")
            if dirty:
                try:
                    restored = power.restore_snapshot(captured)
                    event_sink({"event": "POWER_RESTORED_VERIFIED", "utc": original.now(),
                                "snapshot": restored, "scope_cleanup_status": gate.cleanup_status,
                                "deferred_signals": state["deferred_signals"]})
                except BaseException as error:
                    event_sink({"event": "POWER_RESTORE_FAILED", "utc": original.now(),
                                "failure": str(error), "captured_snapshot": captured})
                    raise
        finally:
            for signum, previous_handler in previous.items():
                signal.signal(signum, previous_handler)
