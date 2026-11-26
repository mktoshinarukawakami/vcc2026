# AGENTS.md — VCC2026 (Arc Virtual Cell Challenge) — read before doing anything

1. Read `CODEX_HANDOVER_2026-10-19.md` (current state, worktrees, Safe baseline, Round 2 tracks, next actions,
   open questions) and `CLAUDE.md` (project rules R1–R7, schema, human-judgement stop conditions). Both bind you.
2. Never run `vcc submit` / upload without the user's explicit approval and their model message; `-m` only, never `-d`.
3. Never write the VCC token anywhere (pass `VCC_TOKEN=... ` inline per command; the stored `vcc login` is revoked).
4. The Safe production worktree `/home/user/vcc_mock_rehearsal` (git 2745444, production-valcheck-v1, Overall 0.149434)
   is frozen: no code/config/D/seed/m/cache/artifact changes; challengers use their own worktree, cache and outputs.
5. No commits/tags/pushes, full D build, render, `vcc prep`, STATE training, large downloads, or Safe changes without the
   user's explicit approval. Heavy jobs are serial on 25 GB RAM / no GPU; wrap big jobs in
   `systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G`.
6. One variable per leaderboard submission, with a pre-registered prediction + decision rule frozen before the result.
7. Do not touch `pulmonary_vascular_remodeling*` (separate project). `worktrees/020-sprint-round2/` has its own AGENTS.md.
8. Label claims VERIFIED / UNVERIFIED / ESTIMATE; keep UNKNOWN as UNKNOWN; never invent numbers; report failures honestly.
