"""J full prep only, attempt j-full-prep-attempt3 (user decision 2026-10-16). Untracked run record.

The dry-run of the previous J attempt is accepted (identity audit PASS); only the full prep runs. It uses the tracked
driver's own `pipeline()` (scripts/production/mock_def_rehearsal.py, unchanged) so the run_pipeline command is the
driver's J_prep command (`--stages prep`) byte for byte; only the label differs (J_prep_attempt2-3: attempt 3; it keeps the unchanged attempt-2 watchdog's outer-scope stop pattern vcc-mockdef-J-prep-attempt2-* matching), which names the
outer scope and the driver-side log and keeps the previous attempt's pipeline_J_prep.log intact. The J bookkeeping
after the call mirrors the driver's step_prep. Never submits, never uploads.
"""
import sys
from pathlib import Path

ROOT = Path("/home/user/vcc_mock_rehearsal")
sys.path.insert(0, str(ROOT / "scripts" / "production"))
import mock_def_rehearsal as drv  # noqa: E402

ATTEMPT = "j-full-prep-attempt3"


def main() -> int:
    st = drv.load_state()
    j = st["steps"].get("J", {})
    if j.get("status") != "FULL_PREP_ATTEMPT3_APPROVED" or j.get("attempt_id") != ATTEMPT:
        print(f"refused: state J is {j.get('status')} / {j.get('attempt_id')}", flush=True)
        return 4
    head, dirty = drv.git_head()
    if head != st["head"] or dirty:
        drv.stop(st, "J", f"HEAD changed or dirty ({st['head']} -> {head}, dirty {dirty})")
    print(f"[{drv.now()}] {ATTEMPT}: full prep only (dry-run accepted from the previous J attempt)", flush=True)
    rc, rec = drv.pipeline(st, "J_prep_attempt2-3", ["prep"])
    r, g = drv.gate()
    out_dir, vcc = r.prep_paths()
    prep_log = Path(f"{vcc}.prep.log")
    st["prep"] = dict(rc=rc, state=g["state"], vcc=str(vcc), log=str(prep_log), attempt_id=ATTEMPT,
                      text_tail=prep_log.read_text().strip().splitlines()[-40:] if prep_log.exists() else None)
    drv.save_state(st)
    if rc != 0 or g["state"] != drv.sg.COMPLETE:
        drv.stop(st, "J", f"{ATTEMPT}: prep rc {rc}, state {g['state']} (see {prep_log})")
    st["steps"]["J"] = dict(status="PASS", at=drv.now(), state=g["state"], attempt_id=ATTEMPT,
                            dry_run_status="accepted_from_previous_j_attempt",
                            vcc_sha256=Path(f"{vcc}.sha256").read_text().strip(), previous=j)
    drv.save_state(st)
    print(f"[{drv.now()}] {ATTEMPT}: prep PASS, state {g['state']}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
