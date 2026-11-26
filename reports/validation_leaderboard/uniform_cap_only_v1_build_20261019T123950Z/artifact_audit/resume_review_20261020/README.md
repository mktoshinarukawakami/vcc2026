# Independent artifact audit: resume review

VERIFIED, 2026-10-20 JST: the existing auditor's **28 synthetic tests passed**. GNU time recorded 0.70 seconds and maximum RSS 59,640 KiB. Logs and source snapshots are in this directory. No real prediction or `.vcc` was read, decompressed, scanned or frozen. Actual artifact status is **NOT_EVALUATED**.

The review found two reproducible gaps, so the original auditor is **CHANGES_NEEDED_BEFORE_INDEPENDENT_REAL_AUDIT**:

- `strictness_probe_01.log`: `tarfile` hides a GNU LongLink extension. The old parser accepts an archive with this extra physical header even though it promises only two direct regular entries. Rejecting noncontiguous offsets and any `offset_data != offset + 512` would detect the hidden extension.
- `metadata_probe_01.log`: an additional root attribute `final_contexts=D,E,F` and an extra `obs/final_context_label` dataset pass the old checks. Actual scoring contexts are still required to be A/B/C. An exact allowed H5AD dataset/attribute contract is needed to support the stronger claim that no final metadata exists.

No existing auditor, test, log, frozen plan, Safe file or production file was edited. `SOURCE_MANIFEST_PROPOSAL.json` is a source snapshot for review only. It deliberately cannot satisfy the real invocation's `FROZEN_SOURCE_SNAPSHOT` gate. At inspection, the required runtime `artifact_audit/SOURCE_MANIFEST.json` did not exist.

The installed CLI source, read without importing `vcc`, confirms its actual output uses two tar entries, a `copy_stream` zstd frame, float32 integer-valued counts, and numeric string observation indices. Tiny tests prove semantic/block identity survives those documented packaging transformations. The raw prediction scanner's integer dtype and context-prefixed index defaults remain intact.

Static review confirms real execution requires the immutable plan and candidate metadata, pinned one-variable output audit, 360,000 × 18,533 dimensions, 900 blocks, at most 2.52e9 stored entries, pinned full-prep/controller receipts, successful accepted watchdog, the uncapped actual prep scope, matching `.vcc` byte size and SHA sidecars, unchanged production source/spec, and zero submit/upload evidence. Exact source snapshots must include the chosen auditor, scanner, prep controller/helper, power helper and CLI prep source. The existing code compares controller/result paths and their independent SHA arguments but does not explicitly compare the controller's internal `prep_result_sha256` field with the full-result SHA argument; a revised auditor can make that binding explicit.

The following default invocation is safe and reads no real artifact:

```bash
PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv-ce/bin/python \
  /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/artifact_audit/audit_vcc.py
```

The future real invocation below is a command template, **not an execution receipt**. Root must first resolve the two gaps in a new source revision, freeze the matching runtime source manifest, obtain successful real render/output/dry-run/full-prep/controller receipts, and supply their exact hashes and paths. The output directory must be a new direct child of `artifact_audit`. Decoded temporary data goes into the candidate's private large-disk run directory, with a header-derived byte ceiling and 8 GiB reserve. A failing decode is retained and must not be called an audit PASS.

```bash
PYTHONDONTWRITEBYTECODE=1 systemd-run --user --scope --quiet \
  -p MemoryMax=6G -p MemorySwapMax=2G -- \
  /home/user/vcc/.venv-ce/bin/python "$CHOSEN_REVISED_AUDITOR" \
  --execute-real-audit \
  --vcc /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/uniform_cap_only_v1.vcc \
  --output-audit "$PASS_OUTPUT_AUDIT_PATH" \
  --output-audit-sha256 "$PASS_OUTPUT_AUDIT_SHA256" \
  --full-prep-result /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/prep_watch/full/RESULT.json \
  --full-prep-result-sha256 "$PASS_FULL_PREP_RESULT_SHA256" \
  --prep-controller-receipt "$PASS_FULL_PREP_CONTROLLER_RESULT_PATH" \
  --prep-controller-receipt-sha256 "$PASS_FULL_PREP_CONTROLLER_RESULT_SHA256" \
  --source-manifest-sha256 "$FROZEN_SOURCE_MANIFEST_SHA256" \
  --output-dir /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/artifact_audit/NEW_REAL_AUDIT_ATTEMPT
```

Only after independent real PASS may new `validation_metadata.json`, `ARTIFACT_AUDIT.json`, `COMPLETE.json` and `COMPLETE` evidence be written and artifact bytes frozen. The historical prep record's `PENDING` value is retained. Resulting artifact status must be `READY_FOR_HUMAN_AUTH_AND_SUBMIT`, with operator status `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. No audit receipt authorizes login, token reads or submission.
