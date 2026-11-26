# uniform-cap-only-v1 candidate-local prep readiness

**VERIFIED: code and33 synthetic/stdlb tests PASS. REAL_PREP_NOT_RUN; operational integration remains NOT_DONE.** No scope, prep, authentication, network, or power-setting change was executed by this task. These files are new candidate support files; Safe is unchanged.

`candidate_prep.py` is a prep-only launcher. Account/quota remain UNKNOWN and are not build gates. It never submits and does not produce `SUBMISSION_READY`. Full prep PASS still requires a separate independent artifact audit. After that audit the allowed artifact status is `READY_FOR_HUMAN_AUTH_AND_SUBMIT`, with execution stopped at `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`.

## Original watchdog and paths

The original source is read byte-for-byte from `/home/user/vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py`, verified against SHA256 `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5`, compiled with `dont_inherit=True`, and executed as a module. The `a2_watch` function, nested code, constants, and thresholds remain unchanged. Tests compare its bytecode and constants with the original compilation.

All original Safe Path globals are relocated. `R` is the new worktree, `RUN` the candidate output root, and records/logs live under its `prep_watch/<mode>/`. Exactly two filesystem observer bindings are replaced: the original temp-file walker algorithm observes private `prep_tmp/`, and the original size/progress-marker algorithm observes the candidate `.vcc` and logs. Their monitoring algorithms are unchanged. A path-only scope view exposes the single candidate unit to the original watchdog's glob, preventing observation/stopping of other scopes. No original phase/identity/approval-consumption functions are invoked.

Candidate root: `/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1`.

Output: `uniform_cap_only_v1.vcc`; private temp: `prep_tmp/`. No hardlinks or Safe cache writes are used.

## Preconditions and request interface

The input JSON must contain `candidate`, `mode` (`dryrun` or `full`), `prediction_path`, `prediction_sha256`, `plan_path`, `plan_sha256`, and these pinned receipt objects, each exactly `{path, sha256}`:

- `input_audit`: top-level status/verdict PASS.
- `render_audit` and `one_variable_audit`: top-level status/verdict PASS and the exact `prediction_sha256`.
- `resource_authorization`: the shared `uniform_cap_render_authorization/1` document, matching candidate and plan; `explicit_user_approval=true`, `candidate_prep` in approved_actions, nonempty approval_evidence; prep MemoryMax/MemorySwapMax=`uncapped`, OOMPolicy=`continue`, original watchdog SHA.
- `resource_preflight`: status/verdict PASS, for_mode matching mode and prediction SHA. Requires measured `ac_online_60s`, `sleep_on_ac_never` (standby AND hibernate), `lid_close_on_ac_do_nothing`, `no_reboot_pending`, `no_other_heavy_process`, `sufficient_disk`, `cgroup_psi_available`, and `fresh_live_check`, all exactly true; `swap_free_bytes >=45*2^30`, `disk_free_bytes >=100*2^30`, `disk_over_200gb_boundary_recorded=true`.
- For full only, `dryrun_receipt`: PASS from this wrapper, same prediction/plan/watchdog hashes, mode dryrun and resource_gate.status PASS.

The immutable plan must remain SHA256 `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`, with no write bits. Official genes/perts are independently hash-checked. Prediction content is streaming-hashed before execution and again in the actual scope before prep. Existing `.vcc`, sidecars, nonempty private temp, or an existing prep attempt directory prevent automatic retries. Partial outputs remain preserved.

The100GiB pre-start disk gate is from the successful Safe `reports/validation_leaderboard/scripts/valcheck_prep.py` preflight. The original watchdog's separate mock identity audit uses80GiB; it is not invoked here, and its source remains unchanged. Runtime watchdog thresholds are source-pinned without relaxation.

`python3 candidate_prep.py <pinned_request.json>` validates/prints the command without launching. It deliberately does not rehash the large prediction in inspection mode and labels this `EXECUTE_ONLY`. `--execute` is only for the parent operator after real resource approval and fresh live gates; no executable request or approval record has been fabricated here.

## Power lifecycle integration still required

The wrapper never changes power settings. The parent must hold the shared `render_readiness/render_launcher.py` `temporary_ac_sleep(WindowsPower(), authorization_dict, event_sink)` context around fresh preflight creation and `execute()`, first requiring `candidate_prep` and `temporary_ac_sleep_change_restore`. Persist ORIGINAL power state before mutation. On failure/cancellation, the wrapper stops its one candidate scope before its caller exits the power context and restores the original AC sleep value. Do not run prep outside that lifecycle.

This wiring and a current live preflight have **NOT been executed or verified end-to-end**. Resource approval is still required; this document does not grant it.

## Concrete launch shape and resource limits

The unchanged watchdog starts the candidate's `prep_watch/<mode>/j_prep_only.py`. That wrapper launches:

```text
systemd-run --user --scope --quiet --unit=vcc-mock-def-full-prep-uco-<mode>-<UTC> -p OOMPolicy=continue -- /home/user/vcc/.venv/bin/python <new-report>/candidate_prep.py --scope-child <candidate-local-config>
```

No MemoryMax, MemorySwapMax, or MemoryHigh property is supplied, matching successful Safe validation prep's uncapped route. The small scope child checks actual membership and every cgroup ancestor's memory.max/memory.swap.max; anything unreadable or other than `max` stops **before** exec'ing prep. It then execs the ordinary local command, with a constant minimal environment containing private TMPDIR and no token/profile:

```text
/home/user/.local/bin/vcc prep <candidate prediction.h5ad> -g /home/user/vcc/data/external/vcc_2026_controls/gene_names.csv --perts /home/user/vcc/data/external/vcc_2026_controls/pert_counts.csv --dry-run
```

Full replaces `--dry-run` with `-o <candidate-root>/uniform_cap_only_v1.vcc`. A/B/C,400 cells/target,18533 genes, raw-count checks, target verification, and official density limits use unchanged CLI defaults; no force/skip flags are added. The dry-run resource parser requires exactly one unambiguous RAM estimate and stored-entry count and checks A/B/C shape, verified targets, and completion. Exactly64GiB and2,520,000,000 entries pass; any excess stops for review. Missing/unparseable values stop, with no defaults.

## Authentication-free local CLI evidence

Installed CLI source was inspected, never its credential state. Group callback `cli.py:73` only stores command options; `cli.py:152` prep imports `vcc.prep` and calls run_prep without `_auth_context`. Auth-aware commands call `_auth_context` separately (`cli.py:352`). `prep.py`, `sizing.py`, and `vccfile.py` do not import auth/api/network clients. A test executes the installed group/prep function ASTs with a restrictive importer and stub local run_prep, confirming no auth/network imports on the exercised path. No real CLI prep was run. This is source and synthetic path evidence, not a real large-file prep success.

## Validation and limitations

Final receipt: `TEST_RESULT.json`. Test log: `TEST_ATTEMPT_03.log`; resource receipt: `TEST_ATTEMPT_03.resources`.33 tests passed. Attempt1 had one original-compilation future-flag mismatch and one test-import harness error; both were fixed, preserved in `TEST_ATTEMPT_01.json`. Attempt2's30-test PASS remains recorded; attempt3 adds three before-exec refusal regressions.

Tests cover hash/mode identity, missing audits, changed plans, foreign/symlink output escapes, explicit resource approval,6G/2G refusal, unknown/low resource values, existing outputs/temp, same-prediction dry-run provenance, strict resource boundaries, scope isolation and inherited caps, candidate-only progress observers, exclusive writes, no ambient environment access, unauthenticated CLI route, and refusal before any prep exec.

Not yet proven: shared power lifecycle end-to-end integration, actual uncapped scope, live watchdog sampling/stop with candidate, real dry-run/full prep, independent `.vcc` validation, and human ephemeral pre-submit authentication/quota. No artifact is ready yet.
