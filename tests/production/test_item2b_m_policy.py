"""Item 2b: m policy calibrate_b_claim and its STOP guards (unit level).

The integration pieces (mock render with calibration, mock unresolved-m STOP before the heavy build, validation
fixed-m rows vs toki315) are run by scripts/production/item2_m_calibration_guard.py; its report is checked here.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from vcc2026.production import m_policy as mpol  # noqa: E402
from vcc2026.production.adapters import mock_final_spec, validation_abc_spec  # noqa: E402

CFG = yaml.safe_load((ROOT / "configs" / "production.yaml").read_text())
RC = CFG["render"]
MP = mpol.check_policy_config(RC)
VAL = validation_abc_spec(ROOT)


def mock(profile_over=None):
    genes = VAL.genes[:50]
    cs = [dict(context_id=c, control_file=f"nonexistent/{c}.h5ad", control_sha256="0" * 64, targets=genes[:3],
               output_cells=400) for c in ("D", "E", "F")]
    from vcc2026.production.adapters.mock_final import FINAL_PROFILE
    return mock_final_spec(ROOT, genes, cs, profile=dict(FINAL_PROFILE, **(profile_over or {})), hash_controls=False)


def body(ctx="D", **over):
    b = dict(context_id=ctx, spec_sha256="spec", control_sha256="ctrl", cpm_d_sha256="cpm", pb_d_sha256="pb",
             params={k: MP[k] for k in ("calibration_m", "target_ratio", "accepted_min", "accepted_max", "m_cap")},
             B_at_calibration_m=0.10, claim_at_calibration_m=0.25)
    b["derived_m"] = mpol.derive_m(b["B_at_calibration_m"], b["claim_at_calibration_m"], MP)[1]
    b.update(over)
    return b


def verify(path, **over):
    kw = dict(context_id="D", spec_sha256="spec", control_sha256="ctrl", cpm_d_sha256="cpm", pb_d_sha256="pb", mp=MP)
    kw.update(over)
    return mpol.load_and_verify(path, **kw)


def test_config_m_default_removed_and_policy_as_specified():
    assert "m_default" not in RC and "m_rule" not in RC
    assert RC["m_initial_guess_for_mock_only"] == 1.6
    assert {k: MP[k] for k in ("mode", "target_ratio", "accepted_min", "accepted_max")} == dict(
        mode="calibrate_b_claim", target_ratio=0.95, accepted_min=0.94, accepted_max=0.96)


def test_resolve_mode():
    assert mpol.resolve_mode(VAL, RC, True) == mpol.FIXED_VALIDATION        # frozen explicit m: baseline only
    assert mpol.resolve_mode(mock(), RC, True) == mpol.CALIBRATE
    assert mpol.resolve_mode(mock(), RC, False) == mpol.MOCK_GUESS          # first-n only
    bad_cfgs = [dict(RC, m_default=1.6), {k: v for k, v in RC.items() if k != "m_policy"},
                dict(RC, m_policy=dict(MP, mode="fixed")), dict(RC, m_policy=dict(MP, accepted_min=0.96, accepted_max=0.94)),
                dict(RC, m_policy=dict(MP, target_ratio=float("nan"))), dict(RC, m_policy=dict(MP, calibration_m=0))]
    for cfg in bad_cfgs:
        with pytest.raises(mpol.MPolicyStop):
            mpol.resolve_mode(mock(), cfg, True)
    with pytest.raises(mpol.MPolicyStop):                                     # A/B/C m never carried to a final spec
        mpol.resolve_mode(mock(dict(m_initial={"D": 1.54, "E": 1.595, "F": 1.6607})), RC, True)
    with pytest.raises(mpol.MPolicyStop):                                     # the mock guess never reaches a full panel
        mpol.resolve_mode(mock(), {k: v for k, v in RC.items() if k != "m_policy"}, True)


@pytest.mark.parametrize("B,claim", [(float("nan"), 0.2), (0.2, float("nan")), (float("inf"), 0.2), (0.2, 0.0),
                                     (-0.1, 0.2), (0.0, 0.2), (None, 0.2)])
def test_derive_m_unresolved_stops(B, claim):
    with pytest.raises(mpol.MPolicyStop):
        mpol.derive_m(B, claim, MP)


def test_derive_m_rule_and_cap():
    ratio, m = mpol.derive_m(0.10, 0.25, MP)
    assert ratio == 0.4 and m == pytest.approx(math.sqrt(0.95 / 0.4))
    with pytest.raises(mpol.MPolicyStop):          # above m_cap: STOP, never clamped
        mpol.derive_m(0.01, 0.25, MP)


def test_calibration_artifact_roundtrip_and_stops(tmp_path):
    p = tmp_path / "calibration_D.json"
    sha = mpol.write_artifact(p, body())
    m, sha2, b = verify(p)
    assert sha2 == sha and m == b["derived_m"] and b["m_source"] == mpol.CALIBRATE
    with pytest.raises(mpol.MPolicyStop):                                     # missing
        verify(tmp_path / "calibration_E.json")
    for over in (dict(context_id="E"), dict(control_sha256="other"), dict(cpm_d_sha256="other"), dict(pb_d_sha256="other"),
                 dict(spec_sha256="other")):
        with pytest.raises(mpol.MPolicyStop):                                 # another run / context / input
            verify(p, **over)
    with pytest.raises(mpol.MPolicyStop):                                     # cross-context artifact
        verify(p, context_id="E")
    with pytest.raises(mpol.MPolicyStop):                                     # params differ from the policy
        verify(p, mp=dict(MP, target_ratio=0.9))
    # edited without updating the SHA
    d = json.loads(p.read_text())
    d["body"]["derived_m"] = 1.6
    t = tmp_path / "tampered.json"
    t.write_text(json.dumps(d))
    with pytest.raises(mpol.MPolicyStop):
        verify(t)
    # consistent SHA but an m that is not the calibration result (fallback / mock guess)
    for over in (dict(derived_m=RC["m_initial_guess_for_mock_only"]), dict(derived_m=float("nan"))):
        q = tmp_path / "fallback.json"
        mpol.write_artifact(q, body(**over))
        with pytest.raises(mpol.MPolicyStop):
            verify(q)
    r = tmp_path / "source.json"
    b2 = dict(body(), schema=mpol.ARTIFACT_SCHEMA, m_source="mock_initial_guess")
    r.write_text(json.dumps(dict(body=b2, calibration_artifact_sha256=mpol.artifact_sha(b2))))
    with pytest.raises(mpol.MPolicyStop):
        verify(r)


@pytest.mark.parametrize("ratio,ok", [(0.94, True), (0.95, True), (0.96, True), (0.9399, False), (0.9601, False),
                                      (float("nan"), False), (float("inf"), False)])
def test_final_window(ratio, ok):
    if ok:
        mpol.check_rendered(ratio, MP)
    else:
        with pytest.raises(mpol.MPolicyStop):
            mpol.check_rendered(ratio, MP)


def test_render_key_needs_calibration_sha():
    mpol.check_render_key({"calibration_artifact_sha256": "abc"}, mpol.CALIBRATE, "abc")
    for comp in ({}, {"calibration_artifact_sha256": None}, {"calibration_artifact_sha256": "other"}):
        with pytest.raises(mpol.MPolicyStop):
            mpol.check_render_key(comp, mpol.CALIBRATE, "abc")
    mpol.check_render_key({}, mpol.FIXED_VALIDATION, None)


def test_item2b_guard_report():
    p = ROOT / "reports" / "item2_m_calibration_guard.json"
    assert p.exists(), "run scripts/production/item2_m_calibration_guard.py first"
    r = json.loads(p.read_text())
    assert r["verdict"] == "PASS", {k: v for k, v in r["checks"].items() if not v}
