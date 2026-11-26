"""Account check run right before any `vcc submit` (scripts/production/prep_and_submit.sh), and on demand.

Runs `vcc whoami --json` (VCC_TOKEN must already be in the environment; it is never read, printed or written
here) and STOPs (exit 1) unless:
  identity.team_id == configs/submit_account.yaml expected_team_id, identity.can_submit is true,
  identity.blockers is empty, and -- for a FORMAL submit, i.e. a spec from a final adapter --
  backup_operator_status is "resolved" (an operational blocker for the formal submit only).
The record it prints / writes keeps only non-identifying fields. Email, token source and personal name are
redacted and are never written.

Usage: python scripts/production/account_check.py --spec <spec.json> [--record out.json] [--whoami-json f]
       (--whoami-json: read a saved whoami output instead of calling vcc; for tests)
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
KEEP = ("team_id", "team_name", "display_name", "approved", "identity_verified", "status", "can_submit", "blockers",
        "pending_team_invites")
REDACTED = ("email", "token_source", "name")


def check(whoami: dict, account: dict, adapter_name: str) -> dict:
    from vcc2026.production.neighbor_policy import FINAL_ADAPTERS
    ident = whoami.get("identity") or {}
    formal = adapter_name in FINAL_ADAPTERS
    problems = []
    if ident.get("team_id") != account["expected_team_id"]:
        problems.append(f"team_id {ident.get('team_id')!r} != expected {account['expected_team_id']!r}")
    if ident.get("can_submit") is not True:
        problems.append(f"can_submit is {ident.get('can_submit')!r}")
    if ident.get("blockers"):
        problems.append(f"blockers {ident.get('blockers')!r}")
    if formal and account.get("backup_operator_status") != "resolved":
        problems.append(f"backup operator {account.get('backup_operator_status')!r} (deadline "
                        f"{account.get('backup_operator_deadline')}) -> formal submit blocked")
    return dict(checked_at=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                command="vcc whoami --json (token from the environment; never written)",
                spec_adapter=adapter_name, formal_submit=formal,
                **{k: ident.get(k) for k in KEEP},
                expected_team_id=account["expected_team_id"],
                backup_operator_status=account.get("backup_operator_status"),
                backup_operator_deadline=account.get("backup_operator_deadline"),
                redacted_fields=list(REDACTED), problems=problems, verdict="PASS" if not problems else "STOP")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True, type=Path)
    ap.add_argument("--account", type=Path, default=ROOT / "configs" / "submit_account.yaml")
    ap.add_argument("--record", type=Path, default=None)
    ap.add_argument("--whoami-json", type=Path, default=None)
    a = ap.parse_args()
    account = yaml.safe_load(a.account.read_text())
    adapter = json.loads(a.spec.read_text())["adapter"]["name"]
    if a.whoami_json:
        raw = a.whoami_json.read_text()
    else:
        p = subprocess.run(["vcc", "whoami", "--json"], capture_output=True, text=True, timeout=120)
        if p.returncode != 0:
            print(f"STOP: vcc whoami exited {p.returncode}", file=sys.stderr)
            return 1
        raw = p.stdout
    try:
        whoami = json.loads(raw)
    except ValueError:
        print("STOP: vcc whoami --json did not return JSON", file=sys.stderr)
        return 1
    rec = check(whoami, account, adapter)
    out = json.dumps(rec, indent=1, ensure_ascii=False)
    print(out)
    if a.record:
        a.record.write_text(out + "\n")
    return 0 if rec["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
