"""H (submission account check) and I (resource isolation audit report)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))

import account_check as acc  # noqa: E402

ACCOUNT = yaml.safe_load((ROOT / "configs" / "submit_account.yaml").read_text())
SECRET_LIKE = ("someone@example.org", "Person Name", "env:VCC_TOKEN")


def whoami(**over):
    ident = dict(email=SECRET_LIKE[0], name=SECRET_LIKE[1], display_name="Toshi", approved=True, identity_verified=True,
                 status="active", team_id=ACCOUNT["expected_team_id"], team_name="Toshi", pending_team_invites=False,
                 can_submit=True, blockers=[])
    ident.update(over)
    return dict(profile="default", token_source=SECRET_LIKE[2], identity=ident)


def test_account_config():
    assert ACCOUNT["expected_team_id"] == "Fw2nY4ZmIxMozDnzFKPC" and ACCOUNT["expected_team_name"] == "Toshi"
    assert ACCOUNT["backup_operator_status"] == "unresolved" and ACCOUNT["backup_operator_deadline"] == "2026-10-21"


@pytest.mark.parametrize("over,adapter,ok", [
    ({}, "validation_abc_adapter", True),
    ({"team_id": "someOtherTeam"}, "validation_abc_adapter", False),
    ({"can_submit": False}, "validation_abc_adapter", False),
    ({"blockers": ["identity not verified"]}, "validation_abc_adapter", False),
    ({}, "official_final_adapter", False),        # formal submit: backup operator unresolved
    ({}, "mock_final_adapter", False),
])
def test_account_check(over, adapter, ok):
    rec = acc.check(whoami(**over), ACCOUNT, adapter)
    assert (rec["verdict"] == "PASS") == ok, rec["problems"]
    text = json.dumps(rec)
    assert not any(s in text for s in SECRET_LIKE)


def test_formal_submit_passes_once_backup_operator_resolved():
    rec = acc.check(whoami(), dict(ACCOUNT, backup_operator_status="resolved"), "official_final_adapter")
    assert rec["verdict"] == "PASS"


def test_account_check_cli_writes_redacted_record(tmp_path):
    w = tmp_path / "whoami.json"
    w.write_text(json.dumps(whoami()))
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({"adapter": {"name": "validation_abc_adapter"}}))
    rec = tmp_path / "rec.json"
    p = subprocess.run([sys.executable, str(ROOT / "scripts/production/account_check.py"), "--spec", str(spec),
                        "--whoami-json", str(w), "--record", str(rec)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert not any(s in rec.read_text() + p.stdout for s in SECRET_LIKE)
    w.write_text(json.dumps(whoami(team_id="x")))
    assert subprocess.run([sys.executable, str(ROOT / "scripts/production/account_check.py"), "--spec", str(spec),
                           "--whoami-json", str(w)], capture_output=True, text=True).returncode == 1


def test_submit_script_checks_account_before_upload():
    s = (ROOT / "scripts/production/prep_and_submit.sh").read_text()
    code = "\n".join(l for l in s.splitlines() if not l.lstrip().startswith("#"))
    assert code.index("account_check.py") < code.index("vcc submit -m")
    assert "vcc submit -d" not in code and " -d " not in code.split("vcc submit", 1)[1].splitlines()[0]


def test_isolation_audit_report():
    p = ROOT / "reports" / "vip_isolation_check.json"
    assert p.exists(), "run scripts/production/vip_isolation_check.py first"
    r = json.loads(p.read_text())
    assert r["verdict"] == "PASS", {k: v for k, v in r["checks"].items() if not v}
