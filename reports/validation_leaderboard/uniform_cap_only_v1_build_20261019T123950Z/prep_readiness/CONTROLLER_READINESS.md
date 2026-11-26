# Candidate prep controller integration

VERIFIED: `prep_controller.py` adds the missing outer power lifecycle and final journal receipt around the existing candidate-only prep helper.18 new mocked/stdlb tests PASS; no real power change, scope launch, render, prep, credential read, authentication, submission, or upload was performed by this implementation task. This document supersedes the earlier README's missing-controller integration item; **real execution remains unverified**.

The controller verifies immutable resource authorization SHA256 `08aeeb87da6b417fde0d5af126de6081dbbf3761866b438be91ddea1ed721183`, its user-approval evidence hash, immutable plan SHA `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`, original prep helper SHA `1fee296ba5fc3824679779d7a3057dc2831b41762e4f35a0f0cfd320f8384df3`, and shared power helper SHA `e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003`. Prep memory/swap remain uncapped with OOMPolicy=continue and the original watchdog SHA/thresholds. No old source/report was edited.

Before changing power it requires raw output/render/input audit receipts PASS, matching prediction identity, explicit candidate_prep plus temporary_ac_sleep_change_restore approval, no prior prep attempt for this mode, AC online, no reboot pending, and no other heavy process. Account/quota stay UNKNOWN and are not gates.

The shared `temporary_ac_sleep` context captures/persists original power values, changes only captured-scheme AC standby180 seconds to0, and restores180 on normal completion/errors/signals while preserving DC/lid/hibernate. Inside that context the controller freshly observes AC continuously for60 seconds, then rechecks AC, sleep0, hibernate0, lid0, both reboot flags false, no other process above1GiB RSS (conservative no-other-heavy guard), SwapFree>=45GiB, disk free>=100GiB, and readable app.slice PSI. It records the existing200GB disk boundary with the explicit candidate-build approval reference. The private scope child still measures actual uncapped memory/swap limits and every ancestor before exec'ing real prep.

Fresh `RESOURCE_PREFLIGHT.json` and `PREP_REQUEST.json` are created exclusively and chmod444. The existing helper creates its own single-use `prep_watch/<mode>/` directory. No automatic retry or artifact overwrite is enabled. A full invocation also requires the same-prediction, plan, and watchdog dry-run RESULT PASS with its strict64GiB/2.52e9 entries resource gate PASS.

The controller runs own-scope cleanup in an inner finally **before** the shared power context restores180. It handles the shared SIGINT/SIGTERM exception path, blocks repeat signals during cleanup, checks/stops the actual exact candidate prep unit even if its client has exited, and requires an inactive/empty cgroup or explicit verified collected absence. It never targets Safe or broad patterns. Unreadable scope state or failed cleanup becomes STOP/manual review. SIGKILL, host shutdown, or power loss cannot be handled by Python finally; no claim is made that those cases restore settings automatically.

After restoration, `scope_journal.log` and `JOURNAL_RESOURCES.json` separately preserve the exact owned unit's final `Consumed ...` resource line. Memory/swap journal peaks are rounded displayed values. Missing journal/memory/swap values remain UNKNOWN; missing swap never becomes0. RSS remains the original watchdog's sampled lower bound. Existing helper RESULT is not modified.

## Root execution interface

All paths and SHA values must be real audited results. The following is a command template, not a record of execution:

```text
/home/user/vcc/.venv/bin/python <prep_readiness>/prep_controller.py
  --mode dryrun
  --prediction <candidate prediction.h5ad>
  --prediction-sha256 <actual prediction file SHA256>
  --render-audit <fresh render completion binding JSON>
  --render-audit-sha256 <binding SHA256>
  --one-variable-audit <raw OUTPUT_AUDIT.json>
  --one-variable-audit-sha256 <output audit SHA256>
  --input-audit <INPUT_HASH_AUDIT.json>
  --input-audit-sha256 <input audit SHA256>
  --attempt-dir <prep_readiness>/<new unique direct child>
  --execute
```

Both render and one-variable receipts require top-level `status` or `verdict` exactly PASS plus the actual `prediction_sha256`. Input audit requires PASS. For full change mode to full, select another new outer attempt directory, and add `--dryrun-receipt <candidate-root>/prep_watch/dryrun/RESULT.json --dryrun-receipt-sha256 <actual SHA256>`.

Without `--execute`, the controller only validates pinned source/authorization/input audit identities and creates a new check-only receipt. It does not change power, run live60s preflight, scan the prediction, start scopes, or call prep. Real `--execute` must run only after render and independent output audit PASS and after the prior heavy job has exited; root controls serial operation.

## Outputs and next gate

- `<outer attempt>/CONTROLLER_RESULT.json`: final lifecycle status, source/authorization/plan/prediction hashes, helper RESULT path/hash, journal evidence, submit/upload0.
- `<outer attempt>/events.jsonl`: persisted ORIGINAL snapshot before mutation, temporary0 verification, own-scope cleanup, restoration verification.
- `<outer attempt>/RESOURCE_PREFLIGHT.json` and `PREP_REQUEST.json`: immutable fresh gate/request records.
- `<candidate root>/prep_watch/<mode>/RESULT.json`: existing helper's PASS or STOP; full PASS includes vcc_sha256/vcc_bytes and top-level watchdog_sha256.
- `<candidate root>/uniform_cap_only_v1.vcc.record.json`: existing helper record with ABC/400/18533, prediction/plan/vcc hashes and independent_artifact_audit=PENDING.
- `<outer attempt>/JOURNAL_RESOURCES.json` and scope_journal.log: separate final scope evidence.

Dry-run success is reported as prep PASS with independent audit still pending; it does not claim a full artifact exists. Full prep success still requires the independent `.vcc` decoder/metadata/semantic/block audit. Only after that audit may artifact status become `READY_FOR_HUMAN_AUTH_AND_SUBMIT`, with execution stopped at `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. This controller never submits and never labels an artifact SUBMISSION_READY.

Validation: `CONTROLLER_TEST_ATTEMPT_01.log` and `.resources`;18 tests include precise resource boundaries,60s AC sampling, AC loss, permission/hash refusal before power, actual-unit cleanup isolation, collected units, remaining processes, missing/rounded journal peaks, exclusive evidence, and normal/error/SIGTERM-exception cleanup-before-restore ordering. Source-only validation does not prove real successful prep.
