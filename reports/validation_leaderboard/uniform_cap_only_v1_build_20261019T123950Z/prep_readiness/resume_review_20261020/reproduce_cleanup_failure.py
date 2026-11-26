"""Synthetic reproduction only. No real power, scope, prep, auth, or network."""
from pathlib import Path
import json
import sys
import tempfile
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import candidate_prep as cp
import prep_controller as pc

helper = pc.load_power_helper()
authorization = pc.load_authorization(helper)
events = []
state = {"scope_active": False, "sleep_ac_seconds": 180}
original = {"scheme_guid": "SYNTHETIC", "active_guid": "SYNTHETIC",
            "sleep_ac_seconds": 180, "sleep_dc_seconds": 60,
            "hibernate_ac_seconds": 0, "hibernate_dc_seconds": 60,
            "lid_ac": 0, "lid_dc": 1}

class FakePower:
    def snapshot(self, scheme=None):
        return dict(original, sleep_ac_seconds=state["sleep_ac_seconds"])
    def set_ac_sleep(self, scheme, seconds):
        state["sleep_ac_seconds"] = seconds
        events.append({"event": "FAKE_SET_AC_SLEEP", "seconds": seconds})
    def restore_snapshot(self, snapshot):
        events.append({"event": "FAKE_RESTORE_WHILE_SCOPE_ACTIVE",
                       "scope_active": state["scope_active"]})
        state["sleep_ac_seconds"] = snapshot["sleep_ac_seconds"]
        return self.snapshot()

def executor(request):
    state["scope_active"] = True
    return {"status": "PASS"}

def failed_cleanup(config_path, sink):
    events.append({"event": "FAKE_CLEANUP_FAILURE"})
    raise cp.Refusal("PREP_SCOPE_STOP_FAILED_MANUAL_REVIEW")

with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    attempt = root / "attempt"
    attempt.mkdir()
    with mock.patch.object(cp, "RUN", root / "candidate"), \
         mock.patch.object(pc.subprocess, "run", side_effect=AssertionError("real command forbidden")), \
         mock.patch.object(pc.subprocess, "Popen", side_effect=AssertionError("real launch forbidden")):
        try:
            pc.controlled_prep(helper, FakePower(), authorization,
                {"mode": "full", "prediction_sha256": "a" * 64},
                attempt, events.append, executor=executor,
                preflight_builder=lambda *args: {"status": "PASS"}, cleaner=failed_cleanup)
        except cp.Refusal as error:
            failure = str(error)
        else:
            raise AssertionError("expected cleanup failure")

assert failure == "PREP_SCOPE_STOP_FAILED_MANUAL_REVIEW"
assert state == {"scope_active": True, "sleep_ac_seconds": 180}
assert any(e.get("event") == "FAKE_RESTORE_WHILE_SCOPE_ACTIVE" and e["scope_active"] for e in events)
print(json.dumps({"status": "VERIFIED_SYNTHETIC_BUG_REPRODUCED",
    "bug": "AC sleep restores180 even when own prep scope cleanup raises and scope remains active",
    "production_source_changed": False, "real_power_changes": 0, "real_scope_launches": 0,
    "real_prep_runs": 0, "credential_reads": 0, "network_calls": 0,
    "final_synthetic_state": state, "failure": failure, "events": events}, indent=2))
