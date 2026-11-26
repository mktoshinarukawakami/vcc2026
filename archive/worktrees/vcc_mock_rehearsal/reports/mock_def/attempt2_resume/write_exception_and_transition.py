"""Step 3 (exception record) + step 4 (state transition) for mock rehearsal attempt 2 (user decision 2026-10-15).
Refuses to run unless both read-only audits PASSed and the saved state is still the original H1 STOP."""
import datetime as dt
import hashlib
import json
from pathlib import Path

ROOT = Path("/home/user/vcc_mock_rehearsal")
REP = ROOT / "reports/mock_def"
AUD = REP / "attempt2_resume"
STATE = REP / "rehearsal_state.json"
EXC = REP / "attempt2_h1_swap_exception.json"
ORIG_STATE_SHA = "92dce1d700ec321f01362a8d744111068a5b2f78b5d9fd91e0ceea55e68bee70"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


ident = json.loads((AUD / "identity_audit.json").read_text())
cpm = json.loads((AUD / "cpm_d_audit.json").read_text())
assert ident["verdict"] == "PASS" and cpm["verdict"] == "PASS", "audits did not PASS; no exception, no transition"
assert sha(STATE) == ORIG_STATE_SHA, "saved state is not the original H1 STOP state; refusing"
assert not EXC.exists(), f"{EXC} already exists; never overwritten"
st = json.loads(STATE.read_text())
assert st["verdict"] == "FAIL" and st["first_failing_step"] == "H1" and st["steps"]["H1"]["status"] == "FAIL"
rec_cpm = next(r for r in st["resources"] if r["label"] == "H1_dmat_cpm")
sub = rec_cpm["steps"][0]["subprocess_steps"][0]
assert sub["rc"] == 0 and sub["oom"] is False and rec_cpm["rc"] == 0 and rec_cpm["oom"] is False
git_sha = ident["cache_metadata_git_sha"][0]
cpm_hashes = {c: a["D_sha256"] for c, a in cpm["contexts"].items()}
rows = {a["rows_sha256"] for a in cpm["contexts"].values()}
assert len(rows) == 1
rows_hash = rows.pop()
backup = AUD / "at_stop"

exc = dict(
    schema="mock_def_rehearsal_stage_exception/1",
    stage="dmat_cpm",
    original_verdict="STOP_RESOURCE_GATE_SWAP",
    original_stop_reason=st["steps"]["H1"]["reason"],
    original_stop_at=st["steps"]["H1"]["at"],
    operator_review_verdict="ACCEPTED_YELLOW",
    exception_scope="completed_dmat_cpm_only",
    exit_code=sub["rc"],
    signal="none",
    oom=0,
    oom_kill=0,
    oom_evidence=dict(scope_journal_oom_match=sub["oom"], outer_scope_journal_oom_match=rec_cpm["oom"],
                      system_and_user_journal_oom_lines_1225_1610=0),
    peak_rss_gib=sub["memory_peak_gib"],
    peak_swap_gib=sub["swap_peak_gib"],
    peak_measure="systemd scope 'memory peak' / 'memory swap peak' (cgroup memory.peak / memory.swap.peak)",
    scope_unit=sub["unit"] + ".scope",
    scope_journal=sub["journal"],
    outputs_validated=True,
    output_validation=dict(cpm_d_audit=str((AUD / "cpm_d_audit.json").relative_to(ROOT)),
                           cpm_d_audit_sha256=sha(AUD / "cpm_d_audit.json"),
                           identity_audit=str((AUD / "identity_audit.json").relative_to(ROOT)),
                           identity_audit_sha256=sha(AUD / "identity_audit.json")),
    rerun_required=False,
    rule_for_future_stages_unchanged=True,
    future_stage_rule="swap <= 2 GiB GREEN; 2 < swap <= 4 GiB YELLOW (continue); swap > 4 GiB STOP; "
                      "OOM / oom_kill / signal kill / nonzero exit FAIL (dmat_pb, prom, nb50, calibrate, render, prep)",
    approved_next_stage="dmat_pb",
    approval_date="2026-10-15",
    approved_by="operator (user decision 2026-10-15, option (a))",
    spec_sha=ident["spec_sha256"],
    git_sha=git_sha,
    cpm_d_hashes=cpm_hashes,
    rows_hash=rows_hash,
    host_sleep_note="5 forward time jumps (chronyd) during the build; host sleep is NOT asserted as the cause of the "
                    "swap. Sleep prevention before resume is a measure to stabilise observation conditions.",
    original_records_preserved=dict(state_file=str((backup / "rehearsal_state.json").relative_to(ROOT)),
                                    state_file_sha256=ORIG_STATE_SHA,
                                    backup_dir=str(backup.relative_to(ROOT)),
                                    backup_sha256sums_sha256=sha(backup / "SHA256SUMS")),
    created=now())
EXC.write_text(json.dumps(exc, indent=1))
exc_sha = sha(EXC)

# ---- state transition: FAIL_H1_SWAP -> H1_CPM_ACCEPTED_YELLOW_READY_FOR_PB (original kept, nothing reset)
orig = dict(verdict=st["verdict"], first_failing_step=st["first_failing_step"], H1=st["steps"]["H1"])
trans = dict(at=now(), **{"from": "FAIL_H1_SWAP", "to": "H1_CPM_ACCEPTED_YELLOW_READY_FOR_PB"},
             exception_record=str(EXC.relative_to(ROOT)), exception_record_sha256=exc_sha,
             cpm_d_hashes=cpm_hashes, rows_hash=rows_hash, cache_git_sha=git_sha, spec_sha=ident["spec_sha256"],
             state_file_sha256_before=ORIG_STATE_SHA, original=orig)
st.setdefault("state_history", []).append(trans)
st["state_label"] = "H1_CPM_ACCEPTED_YELLOW_READY_FOR_PB"
st["rehearsal_status"] = "in_progress"
st["verdict"] = "in_progress"                 # original "FAIL" kept in state_history[-1].original and the backup
st.pop("first_failing_step", None)            # likewise kept in state_history[-1].original
st["steps"]["H1"] = dict(status="H1_CPM_ACCEPTED_YELLOW_READY_FOR_PB", at=trans["at"], original=orig["H1"],
                         exception_record_sha256=exc_sha)
st["stage_status"] = dict(pairs="done_reusable", dmat_cpm="accepted_yellow_reusable", dmat_pb="pending",
                          prom="pending", nb50="pending")
st["exceptions"] = [dict(stage="dmat_cpm", record=str(EXC.relative_to(ROOT)), sha256=exc_sha,
                         scope="completed_dmat_cpm_only")]
STATE.write_text(json.dumps(st, indent=1, default=str))
print("exception", exc_sha)
print("state", sha(STATE))
