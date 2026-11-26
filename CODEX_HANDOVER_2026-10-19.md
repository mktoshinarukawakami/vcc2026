# VCC2026 — handover to ChatGPT Codex (from Claude Code, 2026-10-19 JST)

Read this file completely, then `/home/user/vcc/CLAUDE.md` (project rules R1–R7; they apply to you too), then act.
Everything below is labelled VERIFIED (checked on disk / in code) unless marked ESTIMATE or UNKNOWN.

## 0. 日本語サマリ（ユーザー向け）

- **本番の安全版(Safe)は production-valcheck-v1（validation Overall 0.149434、自己ベスト）で凍結。** 一切変更しない。
- **本番日程**: 10/21 backup operator 期限 → **10/22 本番データ公開(D/E/F・新300標的)** → safety-net 提出 → 11/2 凍結 →
  11/4 最終提出 → **11/5 23:59 UTC 締切**。本番用 adapter (`official_final.py`) は未実装（10/22 のデータ待ち）。
- **0.2 sprint（目標 validation >0.20）**は Round 2 の途中。2 系統ある:
  (A) この Claude セッションの Round 2（`vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/`）:
  データ・sealed split（凍結）・linear 選択（凍結）まで完了、**test での gate 判定(decide)を実行中**。
  (B) 10/18 の別系統（`/home/user/vcc/worktrees/020-sprint-round2`）: guide 重複・ledger 欠如などで **STOP**。
- 提出・upload・prep・render・full D build・STATE 本学習・大容量 DL は**人間の明示承認なしに禁止**。
- VCC token はファイルに書かない（ユーザーが都度渡す）。保存済み `vcc login` は revoked。

## 1. Project, goal, deadlines

- Arc Institute Virtual Cell Challenge 2026: predict single-cell CRISPRi knockdown responses (300 targets × 400 cells ×
  3 contexts = 360,000 cells × 18,533 genes, raw integer counts) for held-out cell contexts. Overall = mean of six
  normalised components (PDS, MSE, NMAE, FID, REACH, JAC); inferred linear baselines ≈ PDS 0.383, MSE 0.991,
  NMAE 1.034, FID ≈0.513–0.518, REACH 0.076, JAC 0.029 (reproduced to 4 decimals, Round 1).
- Validation leaderboard = contexts A/B/C (A≈Jurkat, B≈RPE-1, C≈unidentified basal/squamous — ESTIMATE). Validation does
  NOT count for the final. Final = contexts **D/E/F, 300 NEW targets, new cells**, released **2026-10-22**.
- Deadline **2026-11-05 23:59 UTC** (11/6 08:59 JST). Plan (docs/production_schedule.md): 10/22 preflight → first
  final-panel submission (safety net) → 10/24–11/1 single-variable experiments → 11/2 freeze → 11/3 clean rebuild →
  11/4 final → 11/5 spare. Whether final D/E/F scores are visible before the deadline is UNKNOWN (docs conflict) —
  ask the organisers / the user.
- Current user goal (2026-10-17): **validation Overall > 0.20** via a new cross-context response-direction model
  ("0.2 sprint"), without touching Safe. The final-submission critical path (§8) still has priority.

## 2. Absolute rules (violating any = task failure)

1. **Never run `vcc submit` / upload without the user's explicit approval and the user-given model name/message.**
   Use `vcc submit <file> -m "<message>"` only — **never `-d`**. One approved submission = one entry; never resubmit
   the same candidate; on interrupted upload use `--resume <entry_id>`, never a new entry. 2 submissions/day (UTC).
2. **Token**: env var is `VCC_TOKEN` (not VCC_API_KEY). Pass it inline per command (`VCC_TOKEN=... vcc whoami --json`);
   **never write it to any file, log, commit, or echo it**. The stored `vcc login` credential is **revoked**
   (`token_revoked`). The user holds the working token (team "Toshi", team_id `Fw2nY4ZmIxMozDnzFKPC`). Redact
   email/name/token_source from any whoami output you save.
3. **Safe is frozen** (§4): no code/config/D/seed/m/artifact/cache change in `/home/user/vcc_mock_rehearsal`; no
   challenger dependency on its cache. Challengers use a separate worktree, cache root, run id and output dir.
4. **No commits / tags / pushes without the user's approval.** Note: production cache keys include the git SHA — any
   commit in a production worktree invalidates its caches.
5. Heavy jobs are **serial** on this 25 GB-RAM machine (no GPU). Wrap anything > ~1 GB RSS in
   `systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- <cmd>`. To stop a job, stop its scope
   (`systemctl --user stop <unit>.scope`); never use pkill/pgrep patterns that can match your own command line.
6. Forbidden without new human approval: full D build, full render, `vcc prep`, submit/upload, full STATE training,
   large external downloads (incl. STATE checkpoints, KOLF data), Safe changes, CD4 (Marson GSE314342) / VIP K562 /
   KOLF data use, any hidden VCC truth, and using the validation leaderboard as a training/tuning signal.
7. Every real-leaderboard submission changes **exactly one variable** and has a **pre-registered prediction + decision
   rule** frozen (file + SHA-256, chmod 444) before the result. Local evaluations have repeatedly disagreed with the
   leaderboard: "local PDS-only improvement" is not evidence; local PDS drop = reject; local NMAE improvement may justify.
8. CLAUDE.md R1 (inspect data before writing adapters), R2 (never fill missing silently), R3 (KD sanity check),
   R4 (explicit seeds), R5 (never full-load big h5ad/parquet; backed/chunked), R6 (uv envs; no ad-hoc pip in project
   envs), R7 (phase gates). Human-judgement stop conditions in CLAUDE.md include **disk > 200 GB** — `data/` is already
   ~400 GB: do not add large data without approval.
9. Do not touch `pulmonary_vascular_remodeling*` directories (separate project).
10. Report honestly: failures with evidence, UNKNOWN stays UNKNOWN, never invent numbers.

## 3. Repository / worktree map (`git -C /home/user/vcc worktree list`)

| path | branch @ SHA | role | write? |
|---|---|---|---|
| `/home/user/vcc` | master @ 9a6defb | main repo: data/ (symlink target for worktrees), reports, docs, ledgers | docs/reports only, no commits w/o approval |
| `/home/user/vcc_mock_rehearsal` | production/mock-def-rehearsal @ **2745444** | **SAFE production worktree** (final pipeline, mock D/E/F rehearsal, valcheck, Round 1/2 reports). Untracked reports only since 2745444 | **read-only** (except agreed new report dirs) |
| `/home/user/vcc_final` | production/final-spec-preflight @ e34e75d (tag `production-item1-full-compat-pass`) | Item 1 full-compat (bit-identical to toki315) | read-only |
| `/home/user/vcc_item2` | production/uniform-neighbor-cap @ 5b780a8 | Item 2a/2b + account check + VIP audit (ancestor of 2745444) | read-only |
| `/home/user/vcc/worktrees/020-sprint-round2` | research/020-sprint-round2 @ 2745444 | **10/18 parallel Round 2 (track B)**, own AGENTS.md, own .venv | its own rules |
| `/home/user/vcc_exp` | exp/vcc-next-20261013 @ 694c011 | VIP K562 investigation (closed/rejected) | read-only |
| `/home/user/vcc_rehearsal` | detached @ a4cf82b | rehearsal1 (10/10) | read-only |

Data: `/home/user/vcc/data/{raw,interim,processed,external}` (worktrees symlink `data/` here). Validation bundle:
`data/external/vcc_2026_controls/{context_A,B,C.h5ad, gene_names.csv, pert_counts.csv, manifest.json}` (hashes match the
toki315 lock `baselines/toki315/baseline_artifacts.lock.json` in the production worktrees).

## 4. Safe (frozen baseline) — production-valcheck-v1

- Validation entry **`hJ6rKdMfhVja1qIBo3zH`**, published 2026-10-16, rank 503. **Overall 0.149434** (self-best;
  previous best キムライプ 0.148704; toki315 0.148632). Raw: PDS 0.818242, MSE 0.919140, NMAE 0.953395, FID 0.504858,
  REACH 0.136674, JAC 0.030873. Classification self_best + production_sanity_pass, not strong_pass.
- Versus toki315: 68.6 % of the gain is REACH (FID 18.3 %, PDS 14.2 %); MSE ~unchanged. **No attribution** — uniform
  neighbor cap + calibrated per-context m + stable keyed seeds changed together.
- Identity: git 2745444872fc8f68910bd55a35364b4f925f84bf; mock spec 5eb3d5b4…; resolved spec b99746de6238a81f…;
  mock D/E/F prediction e5dbf21fc0c4f2df…, semantic 13d1a6ae88c2383952d3…; validation .vcc fd75b979074719ec….
  Derived m D/E/F 1.5354/1.5910/1.6597 (m_cap 1.7; F has only 2.4 % m headroom = 4.7 % PB-energy headroom).
- **Frozen Evidence Pack** (read-only, MANIFEST 41537e38…):
  `/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/evidence_pack/production-valcheck-v1/` (BASELINE_FACTS.yaml,
  result + raw status JSON, relabel audit 30/30, block mapping 900/900, prep report, spec/resolved spec, calibration
  artifacts, D/PB hashes). Result files also in `reports/validation_leaderboard/` of the Safe worktree; pre-registered
  plan SHA 633e07af….
- How valcheck was built (template for any future validation candidate): mock D/E/F prediction (contexts generated from
  validation A/B/C controls) → copy → relabel only `obs/context/categories` (D,E,F→A,B,C positional) and `obs/_index`
  prefixes → full audit → `vcc prep` with the official bundle `-g gene_names.csv --perts pert_counts.csv` under the
  watchdog → one approved `vcc submit -m ... --wait`. Scripts: `/home/user/vcc_mock_rehearsal/reports/validation_leaderboard/scripts/`.

## 5. Production pipeline state (final D/E/F)

- Pipeline: `/home/user/vcc_mock_rehearsal/scripts/production/run_pipeline.py` (stages preflight → pairs → dmat_cpm →
  dmat_pb → prom → nb50 → calibrate → resolve → render → validate → prep_dry_run → prep; stage gate
  `src/vcc2026/production/stage_gate.py`; submit is never a pipeline stage). Cache keys include git SHA, spec, source
  registry, stage code. Full clean run ≈ 7–10 h (D ≈ 4.3–5.7 h, render ≈ 1 h, prep 22–27 min with ~35 GiB swap).
- Mock D/E/F full rehearsal: **passed_yellow** (H1 dmat_cpm 5.0 GiB swap accepted once as YELLOW; J prep needed three
  attempts: reboot-pending stop, an over-strict MemAvailable rule, AC-loss stop; attempt 3 PASS). Records:
  `reports/mock_def/` + `reports/mock_def/attempt2_resume/` in the Safe worktree. Local prep attempts are exhausted
  for the mock (a 4th is forbidden); the final prep will need its own approval.
- **Prep watchdog** that worked: `reports/mock_def/attempt2_resume/orchestrate.py` (SHA 3fb2b3f7…), rules: OOM, swap
  ≥ 90 %, SwapFree < 8 GiB, prep-cgroup PSI full avg60 ≥ 50 % for 300 s, no-progress 30 min with growing swap, AC off
  > 60 s, clock jump, monitor gap > 30 s; MemAvailable < 1 GiB is OBSERVED only. `vcc prep` itself estimates ~61 GiB
  RAM; with 25 GB RAM it needs ≥ 45 GiB free swap. `vcc prep` needs `TMPDIR` on the big disk
  (`data/interim/_preptmp`; /tmp is a 13 GB tmpfs). The production script `scripts/production/prep_and_submit.sh` does
  NOT include this watchdog (gap).
- Host: Windows laptop + WSL2; AC sleep/lid set to never/do-nothing for the runs (restore commands in
  `reports/mock_def/attempt2_resume/host_power.json`, `host_power_restore2.json`). Past disruptions: AC unplug, host
  sleep, user shutdown, Windows Update reboot-pending.
- **Critical-path blockers for the final** (Round 1 synthesis §7):
  1. `scripts/production/account_check.py` blocks the final submit while `backup_operator_status` is unresolved
     (deadline 10/21; config `configs/submit_account.yaml` exists only in the Safe worktree).
  2. `src/vcc2026/production/adapters/official_final.py` is a placeholder — implement after the 10/22 release from the
     real files (R1: inspect first); never guess the format.
  3. m_cap 1.7: if a D/E/F context's derived m exceeds it the safety-net build STOPs — fallback needs a human decision.
  4. Final-entry selection rule, final-phase submission limit and score visibility are unconfirmed (ask organisers).

## 6. Multi-agent Round 1 (2026-10-16/17) — KOLF2.1J / reliability weighting / context gain

`/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/` (ROUND1_INDEX.md, COORDINATOR_SYNTHESIS.md,
candidate_scorecard.yaml, next_experiment_draft.yaml). Verdicts: **A KOLF2.1J GO_METADATA_ONLY_PREFLIGHT (zero-download
only)**, B reliability weights HOLD, C context gain POST_FINAL. Key KOLF facts: CC BY 4.0, preprint only, ~5k UMI/cell,
282/300 validation coverage (22/29 of the targets K562 lacks); the 46.7 GB strong subset covers only 55/300; the GitHub
viewer matrix is NTC z-scores (sign-only). A stale **0-byte `data/raw/KOLF/KOLF_data.h5ad`** exists (would fool
skip-if-exists downloaders). Pending human decisions are listed in next_experiment_draft.yaml (route, kill date, disk).

## 7. 0.2 sprint — Round 2 (two tracks)

User spec (2026-10-17): Stage 1 changes ONLY the PB direction generator (state_pb_v1 primary, linear_tensor_pb_v1
mandatory baseline; STATE chosen only if it clearly beats linear on the same sealed evaluation); blend
D_pb = (1−α) D_safe + α D_new, α ∈ {0.25, 0.5, 0.75, 1.0} chosen on sealed folds only; hard gates vs Safe (≥ 3/4 folds):
centered cosine ≥ +0.15, strong-quartile cosine ≥ +0.20, top-100 sign ≥ +0.05, PB MSE proxy ≥ 20 % lower, same-target
retrieval not worse, PDS-like not worse by > 0.01, NaN/Inf 0, axis/mask exact, leakage 0. Both STATE and linear FAIL →
the PB route stops. Stage-1 validation thresholds: PROCEED Overall ≥ 0.175 & MSE ≤ 0.80 & PDS ≥ 0.81; STOP < 0.165 or
MSE > 0.86 or PDS < 0.80 or FID < 0.49; between → human. Stage 2 (CPM direction) only after PROCEED.

### 7A. Track A — this session (`/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/`)
- `ROUND2_BRIEF.md` (contract), `hardware_preflight.{md,json}`: **no NVIDIA GPU/CUDA** (Intel iGPU), 16 cores, 25 GB RAM,
  48 GB swap → no local STATE training; cloud/Colab/HPC availability UNKNOWN (ask the user).
- **A1_state/** STATE_AUDIT.md: official ArcInstitute/state, arc-state 0.11.1 (tag v0.11.1 cc22e694…), CPU smoke PASS
  on synthetic data (determinism bit-identical; infer needs `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` for own checkpoints);
  CPU training infeasible (tutorial-size 30 steps = 315 s). Licence: code CC BY-NC-SA 4.0 + noncommercial model
  licence/AUP — compatibility with this team's use UNKNOWN → STATE is HOLD. Sandbox venv `/home/user/vcc_state_sandbox/`.
- **A3_data/** 8 PB contexts (`pb/*.npz`, 5.6 GB, SHA256SUMS verified): K562_essential 2,057 targets, K562_gwps 9,853,
  HCT116 18,293, HEK293T 18,311, RPE1 2,390, Jurkat 2,393, HepG2 2,393, H1 300; all R3 PASS (HEK293T weak: median
  −0.60). Contract: targets, genes (18,533 VCC axis), lfc = log2((CPM_t+1)/(CPM_ntc+1)), dcpm, ctrl_cpm, detected,
  n_cells, total_umi, ctrl_total_umi, ctrl_n_cells. 4-way shared targets ≈ 2,000–2,300 essential genes, **0 on the VCC
  panel**. **Upstream bug** (not fixed in production): `data/processed/nadig/pseudobulk.parquet` stores the union of
  the Jurkat/HepG2 panels as every row's detected mask (`src/vcc2026/io/adapters/nadig.py` ~L264); A3 rebuilt masks.
- **A4_sealed/** protocol + harness (`a4sealed/`, 34 tests). **Split FROZEN**: `split_manifest.json` (chmod 444)
  SHA-256 **22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60**: F1 K562_essential (all K562 removed from
  training), F2 HCT116, F3 HEK293T, F4 RPE1; targets train 10,940 / val 3,606 / test 3,832 by sha256(symbol); gene mask
  6,721. Coordinator patch to `freeze_split.py` (`_get` reads nested `output.npz`) before freezing:
  `COORDINATOR_PATCH_freeze_split.diff`. Reference `safe_analog_v0` reproduces the production vote/donor-SVD/
  agreement-shrink/anti-share/pb_final pieces; 13 known fidelity gaps (no control-covariance deflation, z-ramp,
  NTC clip, promoter override, 2–50 kb cap). Guide leakage cannot be checked (no guide ids in the npz) → NOT_CHECKED.
- **A5_integration/** INTEGRATION_PLAN.md + plan_template.yaml: PB enters only via nb50 `D_pb_render.npy`; calibrated m
  pins PB energy (B ≈ 0.95·claim), so a PB-only challenger changes direction / energy distribution only; ΔOverall ≈
  −0.19·ΔMSE → PROCEED needs MSE ≲ 0.785 (A6: ≲ 0.767–0.773); m_cap risk in F; emitter errors if bulk-projection error
  > 0.03; challenger must be a new branch/worktree from 2745444 with its own cache/run id; full re-run ≈ 7.5–10 h
  (or ≈ 2–2.5 h with SHA-pinned read-only copies of Safe nb50 — needs approval).
- **A6_redteam/** RED_TEAM.md — CRITICAL: (C1) the frozen gates are likely unattainable (past cross-line centered cosine
  0.015–0.05; same-line K562 replicate 0.162; a real MSE-0.785 candidate would show only 1.5–14 % proxy reduction);
  (C2) the sealed evaluation was never calibrated against the leaderboard; (C3) the user's scenario is worth ~0.195–0.197
  and Stage 1 alone tops out ~0.176; (C4) STATE's one-hot perturbation encoding conflicts with the "test targets are
  never labels" rule; (C5) guide leakage unverifiable, effectively ~2 independent folds. Schedule advice: at most one
  Stage-1 validation submission by 10/21 morning and only if gates pass; no sprint heavy job after 10/21 12:00 JST.
- **A2_linear/** models (mean / ridge_stack / rrr / tensor; numpy/scipy), tests 27/27. **Nested selection** (inner
  hold-out of a training context, val targets only; 12 inner tasks) finished; **selection frozen**:
  `selection_frozen.json` SHA-256 **ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4**. Inner winners:
  F1 tensor (MSE proxy 0.994, centered cos 0.058), F2 ridge_stack (0.952, 0.161), F3 ridge_stack (0.953, 0.160),
  F4 tensor (0.998, 0.049) — i.e. ≤ 5 % proxy reduction vs zero in the inner tasks.
  **Sealed decision on TEST started 2026-10-19 14:10 JST** by the Coordinator: `work/run_decide.sh` (serial, 6G scopes)
  for candidates best, mean_of_other_contexts, zero, ridge_stack, tensor, rrr, mean → outputs
  `work/decide/<candidate>.json`, logs `work/logs/decide*.log` ("DECIDE DONE" marks the end). **Not yet summarised**:
  write `A2_linear/SEALED_RESULTS.md` + `sealed_results.json` from those JSONs (per-fold metrics vs safe_analog_v0,
  gate PASS/FAIL ≥ 3/4, alpha on val, NaN/axis/leakage, guide leakage NOT_CHECKED), then delete the temporary cache
  `A2_linear/_tmp_uncompressed/` (7.8 GB, reproducible via `a2_sealed.py prep-cache`).
  Note: `grid_v1a.json` was created after the split freeze but before any real-data metric; A2 was asked to document why.
- Not done in track A: cross-review, Coordinator synthesis, STATE-vs-linear decision, plan.yaml, the 21-item report.

### 7B. Track B — 10/18 parallel run (`/home/user/vcc/worktrees/020-sprint-round2`)
- Its `AGENTS.md` and `reports/multi_agent_scoreup/round_02_020_sprint/evidence_pack/USER_HANDOFF.txt` (the user's own
  specification for that run) govern it. It inherited track A's artifacts read-only and **STOPPED** at data
  admissibility (`STOP_RECORD.json`, `ROUND2_REPORT.md`): PB npz lack guide/cell ledgers; strict guide-disjointness fails
  (K562_essential↔RPE1 2,171 shared guide pairs, HCT116↔HEK293T 19,812); Orion cell ledger not local; H1 controls reuse
  the same 38,176 (cell,batch,guide) tuples across partitions; Nadig raw licence UNKNOWN; the original A2 plan selected
  on outer held-out val truth (track A's phase 2 replaced this with nested inner selection). Its split is a
  BLOCKED_DRAFT (accepted=false). Verdicts: state_pb_v1 and linear_tensor_pb_v1 HOLD_NEEDS_DATA. Recommended next:
  "resolve the guide-separation definition and cell/source-specific eligibility before accepting any real sealed manifest".

### 7C. Reconciliation (Coordinator view, for the user to decide)
- Track A's frozen split does not satisfy track B's stricter guide-disjoint rule. Treat track A's decide results as
  **provisional evidence under documented caveats** (guide NOT_CHECKED, shared libraries, HEK293T weak KD, Safe-analog
  fidelity gaps), not as an admission ticket for a submission, until the user rules on the guide definition.
- If track A's gates FAIL (likely per A6 C1 and the inner numbers), the user's own rule says the 0.2-sprint PB route
  stops; the user may then re-register gates (ceiling-relative / KD-verified targets) — only the user may change gates.

## 8. Recommended next actions for Codex (in order; stop at each human decision)

1. Wait for `work/logs/decide.log` → "DECIDE DONE"; summarise into `A2_linear/SEALED_RESULTS.md/json` exactly as in 7A;
   do not change any frozen file. Delete `_tmp_uncompressed/` afterwards. Report gates per fold honestly.
2. Write the track-A Round 2 report (the user's 21 items: hardware, STATE licence/commit/smoke/projection, datasets,
   split hash, linear design, STATE/linear/Safe held-out metrics (STATE: NOT_EVALUATED), gates, winner, alpha, score
   projection, chance of 0.175, path to 0.20, blockers, heavy jobs run, Safe changes = 0, submit count = 0) and put the
   reconciliation with track B up front. Then **wait for the user**.
3. In parallel (no heavy work): prepare for the 10/22 release — re-read §5 blockers; draft (do not run) the
   `official_final` adapter plan; prepare organiser questions (score visibility, final-entry selection, final-phase
   limit, external-data rules incl. KOLF/STATE); remind the user about the backup operator (10/21) and the m_cap fallback.
4. On 10/22 after the release (with the user): R1-inspect the new files, implement the adapter, preflight, then the
   safety-net build in a new branch/worktree — only with explicit approval for D build / render / prep / submit.
5. Zero-download KOLF checks on 10/22 (final-panel coverage from `reports/multi_agent/round1/kolf_metadata_audit/raw_metadata/github_gene_ids.txt`,
   whether any D/E/F control looks pluripotent) — per Round 1 next_experiment_draft.yaml.

## 9. Operational notes / gotchas

- Python: project env `/home/user/vcc/.venv/bin/python` (3.11; numpy/scipy/pandas/sklearn/scanpy/anndata/h5py/pyarrow;
  no torch). `/home/user/vcc/.venv-ce` has pdex. Track B has its own `.venv`. System python is 3.14 (stdlib only).
- `vcc` CLI 0.2.0 at `~/.local/bin/vcc`; daily-limit check: `GET /api/cli/submissions/limits` (via the tool's python:
  `~/.local/share/uv/tools/vcc-cli/bin/python`, `vcc.api.get_limits`). `vcc status <entry> --json` for raw scores
  (plain-text "pds" is the derived score, read the JSON).
- Long jobs: launch detached (`setsid nohup ... & disown`), log to files, poll with bounded loops. Measure scope memory
  with `journalctl --user -u <unit>.scope` ("Consumed … memory peak / swap peak").
- Past score ledger: `/home/user/vcc/reports/submissions_since_1005.md`, `reports/self_best_checksums.md`,
  `reports/*_status_raw.json`. Background knowledge (Claude's notes, read-only):
  `/home/user/.claude/projects/-home-user-vcc/memory/*.md` (index MEMORY.md) — e.g. single-variable rule,
  centered-delta evaluation rule, rejected ideas (SVD deflation, fusion, hard cap, asymmetric ridge, REACH ordering,
  mass-concentration, CD4 source parked), amplitude search concluded (CPM 0.6 / pb 0.2 optimum).
- Older general handovers (2026-10-05, outdated): `virtual_cell_challenge_handover.md` in this directory.

## 10. Open questions for the user (consolidated)

1. Backup operator (deadline 10/21) — the final submit is code-blocked until resolved.
2. Organiser questions: final-score visibility before 11/5; which entry counts as final; final-phase daily limit;
   external data / STATE licence acceptability.
3. Guide-separation definition for the sealed split (track B STOP) and whether track A's results may inform decisions.
4. If the gates fail: stop the PB route, or re-register gates (only the user may)?
5. Cloud/Colab/HPC GPU availability for STATE (and the STATE licence/AUP decision).
6. m_cap fallback for D/E/F; prep route for the final (watchdog); disk over 200 GB; removal of the 0-byte KOLF file;
   restoring Windows power settings after the final.
