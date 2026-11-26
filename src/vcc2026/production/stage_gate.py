"""Stage states of a production run (item 2c). Which stage may run next is decided only from what exists on
disk and verifies; nothing here builds anything.

  FAIL                   an input or policy problem: preflight FAIL, neighbor policy not allowed, m policy
                         configuration unusable (render.m_default present, m_policy missing / inconsistent,
                         explicit m in a final spec), or an existing calibration / resolved spec that does not
                         verify (never overwritten, never redone silently)
  READY_FOR_DMAT         inputs valid; render D (nb50: CPM + PB) not built for every context yet. An unresolved m
                         is expected here and does not block D building.
  READY_FOR_CALIBRATION  every context's CPM and PB render D built and verified (hashes recorded); m not resolved
  READY_FOR_RENDER       every context has a verified calibration artifact (m finite > 0, D / control / spec
                         hashes equal, expected final B/claim inside the accepted window) and the resolved spec
                         verifies. Fixed-explicit-m (validation) runs reach this state without calibration.
  READY_FOR_PREP         prediction complete and the output validation PASSed for exactly this prediction file
  COMPLETE               prep artifact exists and matches its record

Stages allowed per state (monotone: a later state allows everything an earlier one does):
  READY_FOR_DMAT: pairs, dmat_cpm, dmat_pb, prom, nb50 / READY_FOR_CALIBRATION: + calibrate, resolve /
  READY_FOR_RENDER: + render, validate / READY_FOR_PREP: + prep_dry_run, prep.  `submit` is never allowed here: it needs a
  separate explicit approval outside the pipeline, and COMPLETE never triggers it.
"""
from __future__ import annotations

FAIL = "FAIL"
READY_FOR_DMAT = "READY_FOR_DMAT"
READY_FOR_CALIBRATION = "READY_FOR_CALIBRATION"
READY_FOR_RENDER = "READY_FOR_RENDER"
READY_FOR_PREP = "READY_FOR_PREP"
COMPLETE = "COMPLETE"
ORDER = [FAIL, READY_FOR_DMAT, READY_FOR_CALIBRATION, READY_FOR_RENDER, READY_FOR_PREP, COMPLETE]
STAGE_NEEDS = {"pairs": READY_FOR_DMAT, "dmat_cpm": READY_FOR_DMAT, "dmat_pb": READY_FOR_DMAT, "prom": READY_FOR_DMAT,
               "nb50": READY_FOR_DMAT, "calibrate": READY_FOR_CALIBRATION, "resolve": READY_FOR_CALIBRATION,
               "render": READY_FOR_RENDER, "validate": READY_FOR_RENDER, "prep_dry_run": READY_FOR_PREP,
               "prep": READY_FOR_PREP}
NEVER = ("submit", "upload")


class StageGateStop(RuntimeError):
    pass


def allowed(state: str, stage: str) -> bool:
    if stage in NEVER or stage not in STAGE_NEEDS or state == FAIL:
        return False
    return ORDER.index(state) >= ORDER.index(STAGE_NEEDS[stage])


def require(gate: dict, stage: str) -> None:
    if not allowed(gate["state"], stage):
        raise StageGateStop(f"STOP: stage {stage!r} not allowed in state {gate['state']} "
                            f"(needs {STAGE_NEEDS.get(stage, 'explicit approval outside the pipeline')}); "
                            f"reasons: {gate['reasons']}")


def evaluate(*, inputs_ok: bool, input_problems: list, m_policy_error: str | None, m_mode: str | None,
             d_status: dict, calibration: dict | None = None, resolved: dict | None = None,
             render: dict | None = None, validation: dict | None = None, prep: dict | None = None) -> dict:
    """Facts -> state. d_status / calibration: {context: {ok: bool, reason: str, ...}}; resolved / render /
    validation / prep: {ok: bool, reason: str, ...} or None when absent. A fact that is present but invalid
    (calibration, resolved spec) is a FAIL, not a reason to redo it."""
    reasons = []

    def out(state):
        return dict(state=state, reasons=reasons, allowed=[s for s in STAGE_NEEDS if allowed(state, s)])

    if not inputs_ok:
        reasons += [f"input: {p}" for p in input_problems] or ["input: preflight has not passed"]
        return out(FAIL)
    if m_policy_error:
        reasons.append(f"m policy: {m_policy_error}")
        return out(FAIL)
    missing_d = [c for c, d in d_status.items() if not d.get("ok")]
    if missing_d or not d_status:
        reasons += [f"D not built / not verified for {c}: {d_status[c].get('reason')}" for c in missing_d] or ["no contexts"]
        reasons.append("m unresolved (expected before calibration)")
        return out(READY_FOR_DMAT)
    if m_mode == "calibrate_b_claim":
        calibration = calibration or {}
        bad = {c: v["reason"] for c, v in calibration.items() if v.get("present") and not v.get("ok")}
        if bad:
            reasons += [f"calibration artifact invalid for {c}: {r}" for c, r in bad.items()]
            return out(FAIL)
        todo = [c for c in d_status if not calibration.get(c, {}).get("ok")]
        if todo:
            reasons.append(f"m unresolved: no calibration artifact for {todo}")
            return out(READY_FOR_CALIBRATION)
        if resolved is None:
            reasons.append("calibrated; resolved spec not written yet")
            return out(READY_FOR_CALIBRATION)
        if not resolved.get("ok"):
            reasons.append(f"resolved spec invalid: {resolved.get('reason')}")
            return out(FAIL)
    if not render or not render.get("ok"):
        reasons.append(f"render not complete: {(render or {}).get('reason', 'no prediction')}")
        return out(READY_FOR_RENDER)
    if not validation or not validation.get("ok"):
        reasons.append(f"output validation not PASS for this prediction: {(validation or {}).get('reason', 'not run')}")
        return out(READY_FOR_RENDER)
    if not prep or not prep.get("ok"):
        reasons.append(f"prep not done: {(prep or {}).get('reason', 'no artifact')}")
        return out(READY_FOR_PREP)
    reasons.append("prep artifact present; submit requires a separate explicit approval")
    return out(COMPLETE)
