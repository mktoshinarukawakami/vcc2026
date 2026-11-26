"""Render amplitude m: how it is resolved and every condition under which rendering STOPs.

Modes (resolve_mode):
  calibrate_b_claim               final adapters, full panel. Per context, independently: render at
                                  m_policy.calibration_m (= 1), take B and claim with the existing formulas,
                                  derive m = calibration_m * sqrt(target_ratio / (B / claim)) (the existing m update
                                  rule), write a calibration artifact, re-read and verify it, render at that m, and
                                  accept only accepted_min <= B/claim <= accepted_max. Nothing is clamped, nothing
                                  falls back.
  fixed_explicit_validation_only  the validation adapter's frozen explicit m (toki315 reproduction); never valid
                                  for a final adapter.
  mock_initial_guess_first_n_only render.m_initial_guess_for_mock_only, only for first-n compatibility / mock
                                  renders, which never produce a prediction file.

STOP (MPolicyStop): render.m_default present; a final adapter carrying explicit m; m_policy missing or
inconsistent; m unresolved / NaN / Inf / <= 0 or above m_cap (no clamping); calibration artifact missing,
unreadable or its SHA wrong; a control / D / spec hash in the artifact that differs from the run's; an artifact of
another context; an m from anything but calibration (fallback or mock guess) in a final render; final B/claim
outside [accepted_min, accepted_max]; a render key without the calibration artifact SHA.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from .neighbor_policy import FINAL_ADAPTERS, LEGACY_ADAPTERS
from .spec import canonical_json, sha256_bytes

CALIBRATE = "calibrate_b_claim"
FIXED_VALIDATION = "fixed_explicit_validation_only"
MOCK_GUESS = "mock_initial_guess_first_n_only"
ARTIFACT_SCHEMA = "m_calibration/1"


class MPolicyStop(RuntimeError):
    pass


def _finite_pos(x) -> bool:
    try:
        return math.isfinite(float(x)) and float(x) > 0
    except (TypeError, ValueError):
        return False


def check_policy_config(render_cfg: dict) -> dict:
    if "m_default" in render_cfg:
        raise MPolicyStop("STOP: config render.m_default exists; a final m never comes from a default")
    mp = render_cfg.get("m_policy")
    if not isinstance(mp, dict) or mp.get("mode") != CALIBRATE:
        raise MPolicyStop(f"STOP: render.m_policy.mode must be {CALIBRATE!r} (got {mp!r})")
    for k in ("target_ratio", "accepted_min", "accepted_max", "calibration_m", "m_cap"):
        if not _finite_pos(mp.get(k)):
            raise MPolicyStop(f"STOP: render.m_policy.{k} = {mp.get(k)!r} is not a finite positive number")
    if not mp["accepted_min"] <= mp["target_ratio"] <= mp["accepted_max"]:
        raise MPolicyStop(f"STOP: target_ratio {mp['target_ratio']} outside [{mp['accepted_min']}, {mp['accepted_max']}]")
    return mp


def resolve_mode(spec, render_cfg: dict, full_panel: bool) -> str:
    """How m is obtained for this spec / render; MPolicyStop when it cannot be resolved without a fallback."""
    adapter = spec.adapter.get("name", "")
    explicit = spec.profile.get("m_initial") or {}
    if "m_default" in render_cfg:
        raise MPolicyStop("STOP: config render.m_default exists; a final m never comes from a default")
    if explicit:
        if adapter not in LEGACY_ADAPTERS:
            raise MPolicyStop(f"STOP: {adapter} carries explicit m values {explicit}; only {LEGACY_ADAPTERS} may "
                              "(baseline reproduction)")
        missing = [c for c in spec.context_ids if not _finite_pos(explicit.get(c))]
        if missing:
            raise MPolicyStop(f"STOP: explicit m missing or invalid for {missing}")
        return FIXED_VALIDATION
    if not full_panel:
        if not _finite_pos(render_cfg.get("m_initial_guess_for_mock_only")):
            raise MPolicyStop("STOP: first-n render without render.m_initial_guess_for_mock_only")
        return MOCK_GUESS
    if adapter not in FINAL_ADAPTERS:
        raise MPolicyStop(f"STOP: {adapter} has no explicit m and is not a final adapter")
    check_policy_config(render_cfg)
    return CALIBRATE


def derive_m(B: float, claim: float, mp: dict) -> tuple[float, float]:
    """(ratio at calibration_m, derived m) by the existing update rule; STOP when not resolvable."""
    if not (_finite_pos(B) and _finite_pos(claim)):
        raise MPolicyStop(f"STOP: calibration B={B!r} claim={claim!r} not finite positive -> m unresolved")
    ratio = float(B) / float(claim)
    m = float(mp["calibration_m"]) * math.sqrt(float(mp["target_ratio"]) / ratio)
    if not _finite_pos(m):
        raise MPolicyStop(f"STOP: derived m {m!r} is not finite positive")
    if m > float(mp["m_cap"]):
        raise MPolicyStop(f"STOP: derived m {m:.4f} > m_cap {mp['m_cap']} (no clamping)")
    return ratio, m


def artifact_sha(body: dict) -> str:
    return sha256_bytes(canonical_json(body))


def write_artifact(path: Path, body: dict) -> str:
    body = dict(body, schema=ARTIFACT_SCHEMA, m_source=CALIBRATE)
    sha = artifact_sha(body)
    Path(path).write_text(json.dumps(dict(body=body, calibration_artifact_sha256=sha), indent=1, sort_keys=True))
    return sha


def load_and_verify(path: Path, context_id: str, spec_sha256: str, control_sha256: str, cpm_d_sha256: str,
                    pb_d_sha256: str, mp: dict) -> tuple[float, str, dict]:
    """(m, artifact sha, body) from a calibration artifact, after every identity check."""
    p = Path(path)
    if not p.exists():
        raise MPolicyStop(f"STOP: calibration artifact missing for context {context_id} ({p})")
    try:
        d = json.loads(p.read_text())
        body, sha = d["body"], d["calibration_artifact_sha256"]
    except (ValueError, KeyError) as e:
        raise MPolicyStop(f"STOP: calibration artifact {p.name} unreadable ({e})") from None
    if artifact_sha(body) != sha:
        raise MPolicyStop(f"STOP: calibration artifact {p.name} SHA mismatch (edited or corrupt)")
    want = dict(schema=ARTIFACT_SCHEMA, m_source=CALIBRATE, context_id=context_id, spec_sha256=spec_sha256,
                control_sha256=control_sha256, cpm_d_sha256=cpm_d_sha256, pb_d_sha256=pb_d_sha256)
    bad = {k: (body.get(k), v) for k, v in want.items() if body.get(k) != v}
    if bad:
        raise MPolicyStop(f"STOP: calibration artifact {p.name} does not belong to this run/context: {bad}")
    for k in ("calibration_m", "target_ratio", "accepted_min", "accepted_max", "m_cap"):
        if body["params"].get(k) != mp[k]:
            raise MPolicyStop(f"STOP: calibration artifact param {k}={body['params'].get(k)!r} != m_policy {mp[k]!r}")
    ratio, m = derive_m(body["B_at_calibration_m"], body["claim_at_calibration_m"], mp)
    if m != body["derived_m"]:
        raise MPolicyStop(f"STOP: artifact derived_m {body['derived_m']!r} != {m!r} recomputed from its B and claim")
    return m, sha, body


def check_rendered(b_over_claim: float, mp: dict) -> None:
    r = float(b_over_claim)
    if not math.isfinite(r) or not mp["accepted_min"] <= r <= mp["accepted_max"]:
        raise MPolicyStop(f"STOP: final B/claim {r!r} outside [{mp['accepted_min']}, {mp['accepted_max']}]")


def check_render_key(components: dict, mode: str, calibration_sha: str | None) -> None:
    if mode != CALIBRATE:
        return
    got = components.get("calibration_artifact_sha256")
    if not got or got != calibration_sha:
        raise MPolicyStop(f"STOP: render key lacks the calibration artifact SHA (has {got!r}, need {calibration_sha!r})")
