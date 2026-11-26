**VERIFIED — STOP_ONE_VARIABLE_OUTPUT_AUDIT_FAIL**  
UTC: 2026-10-20T00:23:33.507865+00:00  
JST: 2026-10-20T09:23:33.507865+09:00

The fresh render completed successfully. The preregistered one-variable output gate **FAILed**: `changed block target set differs from preregistered D changed-target set`. The pipeline stopped before prep. **Submit/upload: 0/0. Safe changes: 0.**

The failure establishes target-set inequality. Whether expected output changes are missing, unexpected targets changed, or both remains **UNKNOWN**. The auditor did not save its comparison rows before raising; A equality, actual target sets and full semantic SHA therefore remain UNKNOWN. The FAIL verdict is retained. No rescan, rerender, gate change or second candidate was executed after STOP.

1. **Live account/quota:** UNKNOWN; authentication NOT_PERFORMED. Build proceeded under the explicit authentication override and operator-accepted build-waste risk. UTC day rolled to2026-10-20; no old quota was carried forward.

2. **Plan SHA:** `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`. Frozen plan unchanged: [plan](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_plan.yaml).

3. **Worktree/HEAD:** `/home/user/vcc/worktrees/uniform-cap-only-v1` at `5b780a8ce50bda5f1c1053a88082d9d73ce1b00c`. Main, candidate and Safe tracked diffs are empty; candidate18 source/config hashes remain exact.

4. **Input hashes:** baseline lock31/31 and8 extra provenance checks PASS; coordinate audit PASS (A0/B135/C135 changed D coordinates; B91/C94 target sets). Full D/PB/axis/coverage/m/seed hashes are in [CANDIDATE_METADATA.json](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/CANDIDATE_METADATA.json), [INPUT_HASH_AUDIT.json](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/INPUT_HASH_AUDIT.json) and [this result JSON](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_result.json). No D rebuild.

5. **Render preflight:** PASS. ValidationABC,300 targets/context,400 cells/target,18533 genes, explicit legacy m/seed; AC1, sleep0, lid0, no reboot pending. Actual guard verified23GiB RAM/8GiB swap and all ancestors. The one resident VS Code sibling was classified by exact PID/starttime/UID/executable/common ancestry and fresh low-activity checks; no other scientific job ran.

6. **A equality:** UNKNOWN_NOT_PERSISTED_ON_FAILURE. A render gates PASS; the exact300-block equality verdict is unavailable because the aggregate set gate raised first. No A equality PASS is claimed.

7. **B/C scope audit:** FAIL at exact changed-target-set equality. Preregistered expected sets: B91/C94; actual sets and missing/extra counts UNKNOWN. No assertion of confirmed out-of-scope changes is made. [Failed output audit](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/output_audit/attempt_real_01/OUTPUT_AUDIT.json).

8. **Render resources:** process wall2086.218s (34m46s); launcher2093.999s. GNU-time peak RSS18,189,008KiB (17.35GiB); cgroup charged-memory peak22,274,314,240bytes (20.74GiB); cgroup swap peak1,472,942,080bytes (1.37GiB). Output19,202,912,128bytes. Charged memory and sampled RSS are separately labelled. [Render receipt](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/render_readiness/attempt_real_03/RENDER_RECEIPT.json).

9. **Prediction SHA / semantic SHA:** prediction `bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8`; fresh bounded checksum PASS,122.098s, maxRSS34592KiB. Full semantic SHA /900 block hashes /context-target UMI totals: UNKNOWN_NOT_PERSISTED_ON_FAILURE. [Completion binding](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/render_readiness/attempt_real_03/RENDER_COMPLETION.json).

10. **B/claim:** A0.952387528233; B0.950551030434; C0.950071716789. Frozen m1.54/1.595/1.6607. All three render gates PASS; negative counts0 and collapse PB-column-sum difference0. Actual seed-map SHA equals frozen legacy SHA `42e029b827f82782ed00b60d04575d9a4b4c9b86ffb951eb726aa9d722ad9ced`. Input PB hashes unchanged; no realised-PB isolation claim beyond completed audit evidence.

11. **Prep dry-run:** NOT_RUN; prohibited after the failed output gate.

12. **Full prep resources:** NOT_RUN. Existing prep watchdog thresholds were not changed or exercised.

13. **.vcc SHA:** NOT_BUILT. No .vcc, COMPLETE marker or ready-artifact status exists.

14. **Entry ID:** NOT_CREATED.

15. **Overall/rank:** NOT_SUBMITTED.

16. **Raw/scaled metrics:** NOT_EVALUATED; no numerical leaderboard result is invented.

17. **Versus toki315:** leaderboard comparison NOT_EVALUATED. Local required output-scope gate FAIL; detailed changed-target attribution UNKNOWN.

18. **Versus production-valcheck-v1:** leaderboard comparison NOT_EVALUATED. Safe remains frozen at historical Overall0.149434; no adoption/profile change.

19. **Preregistered classification:** NOT_EVALUATED_WITHOUT_LEADERBOARD_RESULT. Prediction ranges and all thresholds remain unchanged; the build STOP is not a measured negative leaderboard result.

20. **Remaining quota:** UNKNOWN; actual UTC-day team usage and live validationABC acceptance UNKNOWN. No login, credential lookup, token read, quota API call or test submission.

21. **Submit/upload counts:** **0/0** for this candidate/session. Real render1; real output audit1; prep0; post-failure raw-data rescans0; commit/tag/push0; large download0; Safe changes0. PB route stays `closed_rejected_by_preregistered_gates`; seed-only remains prohibited.

The output audit ran177.059s with peak RSS246132KiB under verified6GiB/2GiB limits. Both owned scopes are verified inactive/empty, and AC sleep is restored to180 seconds. Fresh run files were preserved read-only; no failed evidence was overwritten. [Audit execution receipt](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/audit_execution_v1/attempt_output_01/AUDIT_EXECUTION_RESULT.json), [post-STOP preservation](/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/resume_20261020_01/POST_STOP_PRESERVATION.json).

Work record: read AGENTS.md, the full handover and CLAUDE.md; frozen plan/input receipts; model launch/output/prep/auditor sources; current scopes/power/resource observations. Root independently reran25 lifecycle,29 classifier,61 artifact and9 audit-launcher synthetic tests, all PASS. New helpers/reviews/records are confined to the build report directory; model code/config stayed fixed. Detailed source/command/time/resource receipts are linked in the companion JSON. The raw checksum was not repeated after STOP; large Safe artifacts were not rehashed during failure reporting.

Per the user's STOP condition and frozen plan, wait for human judgement. No automatic diagnostic rescan, gate relaxation, prep, submit or new candidate is scheduled.
