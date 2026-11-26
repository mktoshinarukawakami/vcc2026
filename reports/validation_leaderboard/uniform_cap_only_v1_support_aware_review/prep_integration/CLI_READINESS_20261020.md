# Support-aware prep CLI readiness — 2026-10-20 JST

VERIFIED: small saved files/source hashes/modes only. These commands have **not** been executed by this preparation task. The single support-aware audit is running; its result and future prep/artifact results are UNKNOWN. Run the dry-run command only after the actual immutable support-aware result is PASS and independently reviewed. Original strict FAIL remains FAIL.

The frozen frontend is `launch_support_prep.py` SHA `97b8be5def3cfc8139f7eae83a21310194617ba1eb394bb116988a40955ecb6e` (mode444). It validates the new PASS/operator exception and then execs the unchanged corrected driver SHA `c6449f3287f5439b3ef1bf767aa8f77eafcd5cf620074b792d047d7eb5b6edc0` (mode444). This uses the original successful watchdog SHA `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5`, uncapped prep memory/swap with OOMPolicy=continue, approved AC180→0→180 lifecycle and exact owned-scope cleanup. Do not wrap prep in a6G/2G scope.

## Frozen admission evidence checked

| File | SHA256 | Current state |
|---|---|---|
| New review `SOURCE_MANIFEST.json` | `123c77e0313e6b9bedb08fd394cfc1d8d80ba95a0e35233d28420cbfc371f129` | mode444; audit/prep frontend source pins frozen |
| `OPERATOR_EXCEPTION_RECORD.yaml` | `5776c8e85b62d74464d2d81424a86776b78da00e1c99e98dbe14a281b2ab5de9` | mode444; pending authorization history remains immutable |
| Original render completion | `14f256257f0cdc7c7d31adfa91c6d6a1fa4b846978f4594c31c60a673bc1c59a` | execution/completion PASS, same prediction |
| Original input audit | `ebe755d5592946b98dec07eef07efeef58be2e11133e830365b08b218254b596` | saved input audit; original bytes retained |
| Original strict output FAIL | `005bed007f1b57775e82bbbae92d85bb83156719bb329e662a84566ea91e025e` | remains FAIL, never passed as the new audit |

The new `SUPPORT_AWARE_AUDIT.json` must have schema `support_aware_output_audit/1`, statusPASS, eligible_for_prep=true, candidate_status=`ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION`, original_preregistered_verdict=FAIL, original strict replayFAIL, post_hoc_rule_correction=true, score_seen=false and model_or_prediction_changed=false. Its originalFAIL/operatorYAML references must match the table. Freeze its actual SHA after PASS; do not insert a diagnostic or failed receipt in its place.

All `<...>` SHA strings below are intentional future placeholders. They must be replaced with the measured SHA of the actual immutable PASS receipt. Copying them literally causes a pre-exec refusal. No outcome/count/hash is predicted here.

## Paths for this command sheet

Use new attempt/binding directory names. The proposed names below have not been used by this task; the frontend and controller refuse existing directories. Do not rename an existing failed attempt and retry it.

```bash
vcc_support_build='/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z'
vcc_support_review='/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_support_aware_review'
vcc_support_run='/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1'
```

Run attached, serially, from the real host process namespace. Keep the actual long-running root tool session available for monitoring. The corrected driver performs its whitelist-only clean-environment reexec, fresh AC/resources checks and exact classified heavy-process check. No token/login/account/quota check is required for prep.

## Dry-run: support-aware PASS is required first

```bash
/usr/bin/python3 -B "$vcc_support_review/prep_integration/launch_support_prep.py" \
  --support-audit-sha256 '<SUPPORT_AWARE_AUDIT_SHA256_AFTER_PASS>' \
  --operator-exception-sha256 5776c8e85b62d74464d2d81424a86776b78da00e1c99e98dbe14a281b2ab5de9 \
  --binding-dir "$vcc_support_review/prep_integration/binding_dryrun_20261020_01" \
  --mode dryrun \
  --prediction "$vcc_support_run/prediction.h5ad" \
  --prediction-sha256 bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8 \
  --render-audit "$vcc_support_build/render_readiness/attempt_real_03/RENDER_COMPLETION.json" \
  --render-audit-sha256 14f256257f0cdc7c7d31adfa91c6d6a1fa4b846978f4594c31c60a673bc1c59a \
  --one-variable-audit "$vcc_support_review/SUPPORT_AWARE_AUDIT.json" \
  --one-variable-audit-sha256 '<SUPPORT_AWARE_AUDIT_SHA256_AFTER_PASS>' \
  --input-audit "$vcc_support_build/INPUT_HASH_AUDIT.json" \
  --input-audit-sha256 ebe755d5592946b98dec07eef07efeef58be2e11133e830365b08b218254b596 \
  --attempt-dir "$vcc_support_build/prep_readiness/support_aware_dryrun_20261020_01" \
  --execute
```

Inspect actual outputs before full prep:

- New binding: `prep_integration/binding_dryrun_20261020_01/PREP_OPERATOR_EXCEPTION_BINDING.json`. This proves admission before the driver; it does not prove prep success.
- Actual dry-run: candidate `prep_watch/dryrun/RESULT.json`, plus outer controller `CONTROLLER_RESULT.json`, `SAFETY_V2_RESULT.json`, `EXECUTION_BINDING.json`, power events and final journal receipt in the dry-run attempt directory.
- Require actual dry-run PASS, resource_gate.status=PASS, estimated_ram_gib<=64, stored_entries<=2520000000, matching candidate/prediction/plan/watchdog, wrapper/scope rc0, no watchdog stops/OOM, effective uncapped scope, and verified empty scope before restored AC180. Measure and freeze the actual dry-run RESULT SHA for the next command.

## Full prep: requires the actual same-prediction dry-run PASS

Before full prep, the original controller freshly requires continuous AC60seconds, sleep0/hibernate0/lid0, no reboot pending, no other heavy job, SwapFree>=45GiB, diskfree>=100GiB, PSI availability and an empty candidate private TMPDIR. Unknown/FAIL stops execution. The same original watchdog thresholds and retry rules apply.

```bash
/usr/bin/python3 -B "$vcc_support_review/prep_integration/launch_support_prep.py" \
  --support-audit-sha256 '<SUPPORT_AWARE_AUDIT_SHA256_AFTER_PASS>' \
  --operator-exception-sha256 5776c8e85b62d74464d2d81424a86776b78da00e1c99e98dbe14a281b2ab5de9 \
  --binding-dir "$vcc_support_review/prep_integration/binding_full_20261020_01" \
  --mode full \
  --prediction "$vcc_support_run/prediction.h5ad" \
  --prediction-sha256 bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8 \
  --render-audit "$vcc_support_build/render_readiness/attempt_real_03/RENDER_COMPLETION.json" \
  --render-audit-sha256 14f256257f0cdc7c7d31adfa91c6d6a1fa4b846978f4594c31c60a673bc1c59a \
  --one-variable-audit "$vcc_support_review/SUPPORT_AWARE_AUDIT.json" \
  --one-variable-audit-sha256 '<SUPPORT_AWARE_AUDIT_SHA256_AFTER_PASS>' \
  --input-audit "$vcc_support_build/INPUT_HASH_AUDIT.json" \
  --input-audit-sha256 ebe755d5592946b98dec07eef07efeef58be2e11133e830365b08b218254b596 \
  --dryrun-receipt "$vcc_support_run/prep_watch/dryrun/RESULT.json" \
  --dryrun-receipt-sha256 '<DRYRUN_RESULT_SHA256_AFTER_PASS>' \
  --attempt-dir "$vcc_support_build/prep_readiness/support_aware_full_20261020_01" \
  --execute
```

The `.vcc` path remains the private candidate file `$vcc_support_run/uniform_cap_only_v1.vcc`. Existing output/sidecar/record or consumed prep mode causes refusal. A stopped prep preserves partials; this sheet does not authorize a retry. The watchdog is unchanged. If exact owned-scope cleanup cannot be verified, V2 reports restoration deferred with AC0 retained for review; never claim normal restoration in that case.

## Evidence for the future independent artifact audit

After actual full prep PASS, supply measured SHA values for these paths; all are UNKNOWN until produced:

| Artifact/proof | Actual path | Future SHA |
|---|---|---|
| Full prep result | candidate `prep_watch/full/RESULT.json` | `<FULL_PREP_RESULT_SHA256_AFTER_PASS>` |
| Controller result | old build `prep_readiness/support_aware_full_20261020_01/CONTROLLER_RESULT.json` | `<FULL_CONTROLLER_SHA256>` |
| Lifecycle safety | same full attempt `SAFETY_V2_RESULT.json` | `<FULL_SAFETY_SHA256>` |
| Original driver binding | same full attempt `EXECUTION_BINDING.json` | `<FULL_EXECUTION_BINDING_SHA256>` |
| New exception admission binding | new review `prep_integration/binding_full_20261020_01/PREP_OPERATOR_EXCEPTION_BINDING.json` | `<FULL_OPERATOR_BINDING_SHA256>` |
| Candidate `.vcc` | candidate `uniform_cap_only_v1.vcc` | `<VCC_SHA256_AFTER_FULL_PREP>` |
| Final artifact source manifest | new review `artifact_review/SOURCE_MANIFEST.json` | `<FINAL_ARTIFACT_SOURCE_MANIFEST_SHA256>` |

The artifact manifest is **not yet frozen**: `artifact_review/SOURCE_MANIFEST_TEMPLATE.json` is explicitly pending/nonrunnable. Its saved support-audit source entry predates the final audit environment update; finalization must rehash actual final sources/result and create a new immutable `SOURCE_MANIFEST.json`. The currently frozen main manifest binds `support_aware_audit.py` to `c7d56713bbae8864769c5d53dc358b183bf89b4829bed197816dea849621fa73`. Do not edit the old template or old manifests to conceal history.

Only the separate support-aware artifact adapter may admit the new PASS while preserving original FAIL. All original tar/zstd/metadata/semantic/900-block/resource/lifecycle checks remain required. Full prep PASS alone is not artifact readiness.

After independent artifact PASS, stop at `READY_FOR_HUMAN_AUTH_AND_SUBMIT` / `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. Account/quota remainUNKNOWN until the human-only fresh ephemeral check passes. No auth, token, submit/upload, rerender, Safe change, or second audit is part of this sheet.
