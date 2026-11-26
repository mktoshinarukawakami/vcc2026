# Candidate render launcher readiness

**VERIFIED: 23 synthetic/mock tests PASS; independent static/synthetic cross-review PASS. Operational status: NOT_DONE.** No actual Windows setting change, systemd scope, render, prep, credential operation, network request or Safe change was performed to develop or test these files.

This new report directory contains a candidate-only launcher and same-scope resource guard. Existing production sources, frozen plan and existing evidence were not edited.

- `render_launcher.py` defaults to a metadata/input check and requires `--execute` for any power change or scope launch. Even check-only mode requires an immutable explicit resource authorization record. It never creates or infers user approval.
- `scope_guard.py` executes inside the candidate's actual systemd scope. It checks that its own scope name matches, computes effective numeric memory/swap limits across every non-root ancestor, requires exactly 23 GiB / 8 GiB, and refuses a tighter/unknown memory.high before executing the sealed render argv. The unified cgroup hierarchy root has no controller limit files and is excluded; a missing controller file on any non-root ancestor remains a STOP.
- `test_render_readiness.py` uses fake power objects, fake cgroup directories and mocked process/unit calls. These are not production or power-operation tests.

The launcher verifies the fixed plan SHA `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`, its bound metadata, input/coordinate audit hashes, 18 source/config hashes, clean worktree HEAD `5b780a8ce50bda5f1c1053a88082d9d73ce1b00c`, frozen m/seeds and new private output directories. It freshly streams SHA-256 for all six CPM/PB matrices, three controls and both additional leaf input references. It refuses old part/prediction/seed output. The render command retains `--fixed-m`; no calibration, D build or PB reconstruction is added.

An actual execute attempt requires fresh AC online, AC lid action 0, AC sleep 0, AC hibernate 0, both Windows reboot flags explicitly false, at least 80 GiB free disk, and no unrelated process above 1 GiB RSS. Process inspection uses `/proc/*/status`; command lines and process environments are not inspected. Unreadable/unknown required checks fail closed.

The approved launcher envelope is the previously accepted 23G memory / 8G swap / OOMPolicy=continue. This code does not resolve or bypass the generic 6G/2G policy conflict: explicit user authorization remains mandatory. No actual execute attempt has been made.

## Required authorization

Root must create a new read-only authorization JSON only after obtaining explicit user approval. Required values are:

```json
{
  "schema": "uniform_cap_render_authorization/1",
  "candidate": "uniform-cap-only-v1",
  "plan_sha256": "68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162",
  "explicit_user_approval": true,
  "approved_actions": ["candidate_render", "temporary_ac_sleep_change_restore"],
  "render": {"MemoryMax": "23G", "MemorySwapMax": "8G", "OOMPolicy": "continue"},
  "power": {"ac_sleep_minutes": 0, "restore_original_ac_sleep": true, "dc_changes": false, "lid_changes": false},
  "approval_evidence": "Reference to the actual user's approval record"
}
```

This example is documentation, not an approval record. Extra explicitly approved actions/fields for prep are permitted, but do not authorize prep through this renderer.

## Reusable temporary power helper

The module exports `WindowsPower`, `require_authorization(document, required_actions=...)`, `temporary_ac_sleep(power, document, event_sink)`, and `StopRequested`.

For prep, the caller must independently verify the `candidate_prep` action and its approved prep envelope/watchdog, then surround its own watched job with `temporary_ac_sleep`. The shared context verifies the temporary-power action, captures the active scheme GUID and all AC/DC sleep/hibernate/lid values, and requires the captured AC sleep to equal the approved original 180 seconds. It persists the original snapshot through `event_sink` **before mutation**, changes only that GUID's AC STANDBYIDLE to 0, and restores the captured value in `finally`.

SIGINT/SIGTERM raise `StopRequested` through the same cleanup path. During rendering, the inner cleanup stops and verifies only the candidate's own scope before leaving the power context. An exited systemd-run client is not accepted as proof that its scope is empty. Loaded scopes are stopped and verified inactive/empty; already collected scopes require an explicit not-found/inactive/empty-ControlGroup result. Repeat signals are blocked/deferred while stopping the scope and restoring power. No broad process matching or kills are used.

The helper does not alter DC, lid or hibernate settings. If another operator switches the active power scheme, it restores the captured old scheme's AC sleep value without switching the operator's new active scheme. Any discrepancy in observed untouched settings is reported as restoration failure, rather than repaired without approval.

SIGKILL, host shutdown and loss of WSL cannot run Python finally blocks. The persisted original power snapshot and manual restore argv provide recovery evidence; automatic restoration under those events is **NOT_VERIFIED**. Prep orchestration must stop its own child scope before the shared context restores power.

## Receipts and limitations

- Current synthetic receipt: `SYNTHETIC_TEST_RECEIPT_V2.json`, 23 tests PASS, 0.132747072 seconds invocation, 27,988 KiB child peak RSS.
- Independent review: `../prep_readiness/RENDER_LAUNCHER_CROSS_REVIEW.json`.
- Old attempt logs and the first synthetic receipt are preserved. The cross-review found two concrete draft bugs (root cgroup files and exited-client scope cleanup); both were corrected with regression tests. Earlier passing tests did not prove operational readiness.
- Future actual attempts create a new direct child directory, preserve combined render stdout/stderr, guard evidence, whitelisted power events, per-scope samples, final receipt and scoped journal. Cgroup memory peak is labelled charged memory; sampled process RSS/swap sums are lower bounds, not asserted exact peak RSS.
- The live parent monitor implements AC-offline >60 seconds and stops only its own unit. Unknown AC readings stop immediately. This is not a replacement for the complete successful prep watchdog.
- Render process exit 0 is labelled `RENDER_PROCESS_EXITED_0_PENDING_OUTPUT_AUDIT`. It does not assert 900-block equality, full semantic correctness, successful prep, submission eligibility or any leaderboard result. Those independent gates remain required.
- Build account/quota remain UNKNOWN and are not prerequisites here. Human ephemeral account/quota/identity verification is still required immediately before any future submit.
