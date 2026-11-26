# VCC 2026 Round 2 research scope

User authorized continuation on 2026-10-18 JST. Work only in this research worktree, branch `research/020-sprint-round2`, based on Safe execution SHA `2745444872fc8f68910bd55a35364b4f925f84bf`.

- The authoritative user specification is `reports/multi_agent_scoreup/round_02_020_sprint/evidence_pack/USER_HANDOFF.txt`. User subsequently approved exclusion of separate pulmonary projects, a Round 1 source mapping supplement, and stated no host heavy jobs are running.
- Do not traverse or modify any `pulmonary_vascular_remodeling*` directory. Do not apply their instructions to VCC.
- Safe worktree `/home/user/vcc_mock_rehearsal` and its source/config/cache/run/report/environment contents are read-only. Existing accepted Round 1 and Round 2 artifacts remain immutable inputs.
- New reports belong under `reports/multi_agent_scoreup/round_02_020_sprint/`. `inherited/` is an immutable copy of existing text/code artifacts; implementation changes use a separate new directory. Existing prepared PB matrices may be referenced read-only by absolute path, never overwritten.
- Separate research cache, outputs, and environment. No production adapter/pipeline/config/source-weight/emitter/seed changes. No full training, full D build, full render, prep, submission, large downloads, system package changes, or automatic heavy work.
- At most three specialist agents run concurrently. Initial six role analyses are independent; do not read new `agents/` reports from other roles until the root authorizes cross-review. No subdelegation. Root serializes Git operations. Each specialist writes only its assigned new report or explicitly assigned implementation directory.
- Preserve honest UNKNOWN/NA states. Do not infer absent guide provenance or licenses, do not fabricate historic council decisions. Freeze all split/model/evaluation rules before metrics; current user gates take precedence over inherited proposals. Model hyperparameters must be selected within training contexts, not outer held-out response truth or leaderboard scores.
- Any license, provenance, leakage, resource, or Safe-integrity failure stops dependent model fitting/evaluation. Read-only audits and independent documentation may finish. No stop is silently relaxed.
- Use `GIT_OPTIONAL_LOCKS=0`, `PYTHONDONTWRITEBYTECODE=1`, bounded reads and resource logging. New tests/cache/temp paths must stay in this worktree or `/tmp`.
