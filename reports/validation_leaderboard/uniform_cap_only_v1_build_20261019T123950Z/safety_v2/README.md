# Uniform-cap-only-v1 lifecycle safety V2

VERIFIED: this new directory fixes the cleanup-failure power-restoration path in the original render launcher and prep controller. Original files remain byte-identical. Only lifecycle functions are overridden; model argv, candidate science, resource limits, watchdog source/thresholds and the heavy-process guard are unchanged.

The wrapper imports original source only after verifying its SHA. `load_original_render()` and `load_original_prep()` expose these modules to the root operator, who may separately inject a reviewed process classifier. This directory adds no process exemption. The prep operator can inject the classifier into the helper returned by the original controller's `load_power_helper()`; the source helper itself remains unchanged.

The exact candidate scope is marked potentially active before render Popen or prep executor can launch. Cleanup first checks for verified inactive/empty state, then attempts exact-unit `systemctl stop`, `systemctl kill --kill-whom=all --signal=SIGTERM`, and `SIGKILL` as necessary. Each attempt has a bounded timeout and fresh state/cgroup verification. The installed systemctl help confirms `--kill-whom` support. No PID search or broad pattern is used. Driver cleanup acts only on the returned Popen object, after the actual scope is verified empty; client exit alone is never proof of scope cleanup. Repeat SIGINT/SIGTERM are blocked during cleanup and delivered after its safe-state record is set.

AC sleep180→0 remains temporary when the scope is successfully cleaned. The original scheme/DC/lid/hibernate snapshot is retained and original values verified. If exact scope stop/state verification is impossible, the wrapper emits `POWER_RESTORE_DEFERRED_OWNED_SCOPE_NOT_VERIFIED_EMPTY`, leaves AC sleep0 in place, returns a failure, and requires manual review. It does not report successful restoration. The operator must stop the exact scope and prove inactive/empty before restoring captured180seconds. A prelaunch permission failure/check-only operation makes no power change. An execution failure before any prep launch config exists restores180 normally because the pinned original helper writes that config before launching any scope.

Synthetic validation: **25 tests PASS**, elapsed0.29s, maxRSS30,628KiB. Tests use fake power/systemd/model execution, real process-local signal delivery, and small temporary files. They cover original render main normal/cleanup-failure/SIGTERM-before-Popen-return integration, prep normal/executor/SIGTERM/cleanup failure, all termination methods failing, unknown scope state, still-populated cgroups, exact-unit isolation, driver exit uncertainty, repeated signals, immutable original science helpers, and check-only permission behavior. No actual power/scope/render/prep/auth/network/submit/upload was executed by this implementation.

`TEST_ATTEMPT_01` passed18 tests; attempt02 added integration tests and exposed a missing `STDOUT` constant in the fake subprocess fixture. That fixture-only issue was corrected; attempt03 passed24 tests and attempt04 passed25 after adding the original render-main SIGTERM regression. Previous logs are preserved. Synthetic success does not establish real resource readiness or successful full prep.

CLI preserves the original flags, preceded by `render` or `prep`:

```text
/home/user/vcc/.venv/bin/python -B <safety_v2>/launch_v2.py render
  --authorization <build-report>/RESOURCE_AUTHORIZATION.json
  --attempt-dir <render_readiness>/<new unique direct child>
  --execute

/home/user/vcc/.venv/bin/python -B <safety_v2>/launch_v2.py prep
  --mode dryrun
  --prediction <candidate prediction.h5ad>
  --prediction-sha256 <actual prediction SHA256>
  --render-audit <fresh PASS completion binding>
  --render-audit-sha256 <binding SHA256>
  --one-variable-audit <actual OUTPUT_AUDIT.json>
  --one-variable-audit-sha256 <audit SHA256>
  --input-audit <INPUT_HASH_AUDIT.json>
  --input-audit-sha256 <input audit SHA256>
  --attempt-dir <prep_readiness>/<new unique direct child>
  --execute
```

Without `--execute`, the underlying original launcher runs check-only. For full prep, use `--mode full` plus the same-prediction dry-run result/hash flags. Root maintains serial heavy work and all existing render/output/prep/artifact gates. The wrapper adds `SAFETY_V2_RESULT.json` in the new outer attempt directory, preserving original receipts and reporting cleanup evidence/source hashes/restoration deferral. It never labels an artifact SUBMISSION_READY and never authenticates or submits.

Submission remains stopped for human ephemeral authentication after all artifact gates PASS. Successful artifact status must be `READY_FOR_HUMAN_AUTH_AND_SUBMIT`, execution status `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. Missing auth/quota does not invalidate completed render/prep. Host shutdown, SIGKILL, or catastrophic process death cannot execute Python finally blocks; this implementation makes no automatic restoration guarantee for those events.

Operational hashes:

- `launch_v2.py`: `f6b30a28720f8a648e9d681f39501f0fa7ff2608ec1020b8776ae79248a77226`
- `lifecycle_safety.py`: `3ef36d1de74cfa1080344f580a83130e0bd397b88b333c5b649cd3b76f2d0e8c`
- `test_lifecycle_safety.py`: `449f109bdfac32930eb15b2fee320fb5df2cd42f9cc024750c06b743abf990d7`
