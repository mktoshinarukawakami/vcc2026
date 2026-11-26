# Support-aware operator-exception artifact audit

Implementation status: **7 focused synthetic tests PASS; actual `.vcc` audit NOT_EVALUATED**. This adapter does not run render, prep, authentication or submission.

`audit_support_artifact.py` imports the original frozen artifact V2 only after SHA verification. It replaces exactly two statements in `validate_proofs`, identified by their unique original assertion messages: admission of the original output auditor and the original 185/715 changed-block assertion. The replacement admits only a new, immutable, source-bound support-aware PASS under the explicit operator exception. It preserves the original failure receipt and requires the original strict replay still to be FAIL. Actual changed/unchanged counts are recomputed from all 900 candidate/parent block hashes; there is no replacement fixed target count. A must retain 300 equal blocks.

All remaining original V2 statements and all payload functions are reused. The tests compare bytecode for archive/header/zstd/decode, metadata, full 900-block semantic comparison, prep controller/source/lifecycle/root-driver verification, execution and freeze. The same actual full-prep/controller/safety/execution receipts are required. The separate prep operator binding must match the new support audit, operator YAML, original FAIL, frozen frontend/driver sources, directive, actual full-prep request SHA, and exact driver argv. It cannot substitute for actual prep PASS.

The new `SOURCE_MANIFEST.json` belongs in this directory and must preserve every original frozen manifest source hash and all seven original runtime role paths. It adds this adapter/test, original FAIL, operator directive, new support-audit source and result, operator YAML and prep frontend. `operator_bindings` has exactly `support_audit_source` and `prep_frontend`. The template is intentionally non-runnable pending final source/result/YAML pins; root must create and freeze a new runtime manifest after the support-aware audit is complete. No prior manifest is changed.

Default execution is check-only:

```bash
PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv/bin/python -B \
  /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_support_aware_review/artifact_review/audit_support_artifact.py
```

Future real invocation, **not executed here**. Root supplies all pinned actual PASS receipts and launches it serially within the authorized audit scope/power lifecycle:

```bash
/home/user/vcc/.venv/bin/python -B \
  /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_support_aware_review/artifact_review/audit_support_artifact.py \
  --execute-real-audit \
  --vcc /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/uniform_cap_only_v1.vcc \
  --output-audit /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_support_aware_review/SUPPORT_AWARE_AUDIT.json \
  --output-audit-sha256 "$SUPPORT_AUDIT_SHA256" \
  --full-prep-result /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/prep_watch/full/RESULT.json \
  --full-prep-result-sha256 "$FULL_PREP_RESULT_SHA256" \
  --prep-controller-receipt "$FULL_PREP_CONTROLLER_RESULT" \
  --prep-controller-receipt-sha256 "$FULL_PREP_CONTROLLER_SHA256" \
  --prep-safety-receipt "$FULL_PREP_SAFETY_RESULT" \
  --prep-safety-receipt-sha256 "$FULL_PREP_SAFETY_SHA256" \
  --prep-execution-binding "$FULL_PREP_EXECUTION_BINDING" \
  --prep-execution-binding-sha256 "$FULL_PREP_EXECUTION_BINDING_SHA256" \
  --prep-operator-binding "$FULL_PREP_OPERATOR_EXCEPTION_BINDING" \
  --prep-operator-binding-sha256 "$FULL_PREP_OPERATOR_EXCEPTION_BINDING_SHA256" \
  --source-manifest-sha256 "$SUPPORT_ARTIFACT_SOURCE_MANIFEST_SHA256" \
  --output-dir /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_support_aware_review/artifact_review/NEW_REAL_ATTEMPT
```

The original V2 independently streams/decompresses the full `.vcc`, validates strict archive and metadata, verifies every decoded block and complete semantic hash against the fixed prediction evidence, checks SHA/size/sidecars, then creates new `COMPLETE` evidence and freezes artifact bytes. Successful status is `READY_FOR_HUMAN_AUTH_AND_SUBMIT` with `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. Account/quota remain UNKNOWN; identity verification is still required immediately before any human submission. The original preregistered verdict remains FAIL.
