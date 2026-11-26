"""Read a whoami JSON document from stdin and emit only allowlisted check results.

This tool never reads credentials, makes requests, changes login state or submits.
A passing identity check does not authorize final submission or resolve backup.
"""
import json
import sys

TEAM_ID = "Fw2nY4ZmIxMozDnzFKPC"
TEAM_NAME = "Toshi"


def evaluate(payload):
    outer = payload if isinstance(payload, dict) else {}
    identity = outer.get("identity")
    identity = identity if isinstance(identity, dict) else {}
    blockers = identity.get("blockers")
    checks = {
        "fresh_server_identity": outer.get("cached") is False,
        "expected_team_id": identity.get("team_id") == TEAM_ID,
        "expected_team_name": identity.get("team_name") == TEAM_NAME,
        "can_submit": identity.get("can_submit") is True,
        "no_blockers": isinstance(blockers, list) and not blockers,
    }
    passed = all(checks.values())
    return {
        "identity_status": "PASS" if passed else "STOP_FOR_ACCOUNT_REVIEW",
        "checks": checks,
        "expected_team_id": TEAM_ID,
        "expected_team_name": TEAM_NAME,
        "blocker_count": len(blockers) if isinstance(blockers, list) else "UNKNOWN",
        "final_submission_authorized": False,
        "backup_operator_resolved_by_this_check": False,
    }


def main():
    try:
        raw = json.load(sys.stdin, parse_constant=lambda _: (_ for _ in ()).throw(ValueError()))
        result = evaluate(raw)
    except (ValueError, TypeError):
        result = {"identity_status": "STOP_FOR_ACCOUNT_REVIEW", "error": "INVALID_IDENTITY_JSON",
                  "final_submission_authorized": False}
    print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    return 0 if result["identity_status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
