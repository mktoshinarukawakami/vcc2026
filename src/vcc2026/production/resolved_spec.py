"""Resolved submission spec: the sealed NormalizedSubmissionSpec plus, per context, the m it is rendered with and
the evidence for it (calibration artifact SHA, D / control hashes, expected final B/claim).

Written once, after every context's calibration artifact verifies (stage `resolve`), and immutable afterwards:
an existing file whose content differs from what the artifacts imply is a STOP, never overwritten. The render
stage of a calibrate_b_claim run takes m only from this file, after re-verifying every artifact it names.
The base spec (and so every cache key built from it) is unchanged; the resolved spec references it by SHA.
"""
from __future__ import annotations

import json
from pathlib import Path

from .m_policy import MPolicyStop
from .spec import canonical_json, sha256_bytes

SCHEMA = "resolved_submission_spec/1"


def build(spec, m_mode: str, m_policy: dict | None, contexts: dict) -> dict:
    """contexts: {context_id: {m, m_source, calibration_artifact, calibration_artifact_sha256, cpm_d_sha256,
    pb_d_sha256, control_sha256, expected_b_over_claim}} in spec context order."""
    if list(contexts) != spec.context_ids:
        raise MPolicyStop(f"STOP: resolved contexts {list(contexts)} != spec contexts {spec.context_ids}")
    base = spec.body()
    return dict(schema=SCHEMA, base_spec_sha256=spec.spec_sha256, base_spec=base, m_mode=m_mode, m_policy=m_policy,
                mock_only=bool(spec.extra.get("mock_only", False)),
                submit_allowed=bool(spec.extra.get("submit_allowed", True)), contexts=contexts)


def body_sha(body: dict) -> str:
    return sha256_bytes(canonical_json(body))


def write_once(path: Path, body: dict) -> tuple[str, bool]:
    """(sha, written). An existing file must hold exactly this body; otherwise STOP."""
    sha = body_sha(body)
    p = Path(path)
    if p.exists():
        old = json.loads(p.read_text())
        if old.get("resolved_spec_sha256") != sha or body_sha(old.get("resolved_spec", {})) != sha:
            raise MPolicyStop(f"STOP: {p.name} exists with different content (sha {old.get('resolved_spec_sha256')}, "
                              f"now {sha}); resolved specs are immutable")
        return sha, False
    p.write_text(json.dumps(dict(resolved_spec=body, resolved_spec_sha256=sha), indent=1, sort_keys=True))
    return sha, True


def load_and_verify(path: Path, spec) -> tuple[dict, str]:
    p = Path(path)
    if not p.exists():
        raise MPolicyStop(f"STOP: resolved spec missing ({p})")
    d = json.loads(p.read_text())
    body, sha = d.get("resolved_spec"), d.get("resolved_spec_sha256")
    if not body or body_sha(body) != sha:
        raise MPolicyStop(f"STOP: resolved spec {p.name} SHA mismatch (edited or corrupt)")
    if body.get("schema") != SCHEMA or body.get("base_spec_sha256") != spec.spec_sha256:
        raise MPolicyStop(f"STOP: resolved spec {p.name} belongs to spec {body.get('base_spec_sha256')}, "
                          f"not {spec.spec_sha256}")
    if list(body["contexts"]) != spec.context_ids:
        raise MPolicyStop(f"STOP: resolved spec contexts {list(body['contexts'])} != {spec.context_ids}")
    return body, sha
