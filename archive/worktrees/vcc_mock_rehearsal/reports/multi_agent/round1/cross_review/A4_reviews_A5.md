# A4 (Integration Architect) reviews A5 (Risk & Governance Auditor)

Round 1 cross-review, written 2026-10-17. The review was read-only. I wrote only this file. No downloads, no web
access, no git commands.

Reviewed: `agent_outputs/A5_risk_governance_auditor.md`. I checked it against the code, configs and evidence files it
cites, and against my own report `agent_outputs/A4_integration_architect.md`.

Labels: **PASS** means the claim matches the cited evidence. **PARTIAL** means it is correct but over- or
under-states something. **FAIL** means it is contradicted by the evidence.

---

## 1. Spot-checks of A5's VERIFIED claims

| A5 claim | what I checked | result |
|---|---|---|
| **F10** `account_check.py` STOPs a formal submit unless `backup_operator_status == "resolved"`; config says `unresolved`, deadline 2026-10-21 | `scripts/production/account_check.py` L35 (`formal = adapter_name in FINAL_ADAPTERS`) and L43-45 (problem → verdict STOP → exit 1). `neighbor_policy.py` L21: `FINAL_ADAPTERS = ("mock_final_adapter", "official_final_adapter")`. `configs/submit_account.yaml` L7-8: `unresolved` / `"2026-10-21"`. The file exists only in the rehearsal worktree, not `/home/user/vcc/configs/`. | **PASS**, with a nuance (see below) |
| **F11** `official_final_adapter` is a placeholder | `src/vcc2026/production/adapters/official_final.py` L1 ("PLACEHOLDER"), L21 (`version="0-placeholder"`), L30-32 (`raise NotImplementedError`) | **PASS** |
| **F20** `prep_and_submit.sh` runs `nohup vcc prep` with an 80 GB free-disk check, and has no systemd scope, PSI/progress watchdog or resource gate | Script L46-47 (80 GB check), L88-93 (`nohup vcc prep` + `disown` + 30 s poll). It contains no PSI or progress watchdog. The watchdogs that worked live in `reports/validation_leaderboard/scripts/valcheck_prep*.py` (PSI thresholds L29, systemd scope L76-77) and in `reports/mock_def/attempt2_resume/orchestrate.py`. **However**, when the prep stage runs through `run_pipeline.py --scoped`, the script is wrapped in a `systemd-run --user --scope` (run_pipeline.py L66-67, L162-168). That scope has no memory cap (`production_resources.yaml` L11: `memory_max: none`, `OOMPolicy=continue`). | **PARTIAL.** The missing watchdog is confirmed. "No systemd scope" holds only for a direct call, not for the pipeline's `--scoped` route. |
| **F12** m multiplies only the PB side; the CPM amplitude is fixed at 1.0; m > `m_cap` 1.7 is a STOP; F's derived m 1.6597 leaves 2.4 % headroom | `render_contexts.py` L117 (`1.0, pb_ratio * m`), L151. `build_v11_dualmoment_render.py` L131 (`cpm_amplitude=1.0`). `m_policy.py` L93-94 (STOP above m_cap, no clamp). `production.yaml` L44 (`m_cap: 1.7`). `BASELINE_FACTS` F = 1.6596656603695497. 1.7 / 1.6597 = 1.0243. | **PASS** (arithmetic and code). Caveat: "F" here is mock F, i.e. validation context C relabelled. The 2.4 % says nothing about the real F released on 10/22. |
| **C4** a PB-side gain g < ≈0.976 in an F-like context gives 1.6597/g > 1.7, a STOP | Arithmetic: 1.6597/1.7 = 0.9763. The m-cancellation logic (m' ≈ m/g) follows from `derive_m`'s square-root rule and the B ∝ amplitude² assumption, which held to about 0.5 % in the mock (final B/claim 0.948/0.945/0.948). | **PASS**, but redundant: A5's own C1 already vetoes PB-side gains. See §2 for the more important general point. |
| **F14** "measured compute basis: pairs 120 s, dmat_cpm 9596 s, dmat_pb 11075 s, prom 60 s, nb50 120 s, render 3680 s" | `production.yaml` L60 holds these values, but as **estimates** for the preflight projection. The measured rehearsal1 values are pairs 170 s, prom 3 s, nb50 47 s (`rehearsal1_report.md` L51-56). dmat and render match. Upload plus scoring of about 25 min checks out: `submission_record.json` 16:49:45 → 17:15:02. | **PARTIAL.** The labels are wrong but the totals are unaffected (the small stages are negligible). |
| **F13** a commit, registry change or stage-code edit invalidates the D cache, "forcing a ~5.7 h rebuild" | `cache.py` L27-29, L92-96 (correct). 5.7 h is the dmat stages alone. End to end (pairs through render, calibrate, prep, upload) is about 5.8-7.9 h (my report, §7). | **PARTIAL** (understated) |
| **F16** `data/` is 400 GB (interim 308, raw 84, processed 8.2); 475 GB free; `data/interim` is a symlink | `du` and `df` give the same numbers. `data/processed` and `data/raw` are symlinks too (`ls -la`). | **PASS** |

**Nuance on F10.** `account_check.py` is called only on the `prep_and_submit.sh --submit` route (L115-116). The
production-valcheck-v1 submission used a different script, `reports/validation_leaderboard/scripts/valcheck_submit.py`.
That script runs its own account precheck (team, can_submit, blockers) and has no backup-operator check.

So "code-blocks the formal submit" is true for the production route, but the block can be bypassed by another script.
`mock_final_adapter` is also in `FINAL_ADAPTERS`. Combined with the `mock_only` / `submit_allowed:false` refusal at
`prep_and_submit.sh` L50-52, this means **any candidate validation run built on the mock D/E/F spec cannot be
submitted through the production route.** It needs a valcheck-style relabel-and-submit script, approved by the human.
A5 does not say this.

---

## 2. Errors, overclaims, unsupported numbers, missing vetoes and caveats

### Errors and overclaims

1. **F20, prep scope.** Covered in §1: there is a scope on the `--scoped` route, but it has no cap and no watchdog.
   The recommendation is unchanged, because the final prep should use the PSI/progress watchdog that succeeded on
   10/16.
2. **F14 / F13 labels.** Covered in §1.
3. **C2 is overbroad as a hard veto.** It vetoes any CPM-side gain because "cpm1.2, −0.0117 Overall" is a negative
   analogue. The arithmetic is right (0.1245 − 0.1362). But cpm1.2 was a **global 2×** change of the CPM amplitude
   (0.6 → 1.2). A per-context redistribution with the across-context mean fixed (my V-C4) is a different variable.
   The analogue is evidence of risk, not grounds for a veto. This does not change the C verdict.
4. **§6 C, "medium confidence for the PB-scalar no-op (code-based)".** Acceptable, but U-G4 in my report applies: the
   cancellation is derived from the m rule, not observed in a run. It is not code-verified in the sense of a test.
5. **G6 is stricter than the brief, and A5 does not flag the consequence.** G6 bans any candidate heavy job before the
   safety-net entry is published, so before about 10/23. If the validation leaderboard closes or stops scoring at
   10/22 (A5's U3) and final scores stay hidden (A5's U1), then G6 makes every candidate unevaluable before 11/4. That
   amounts to a de facto POST_FINAL for A and B as well. That may be the right policy, but it is a scheduling
   decision for the human, not a risk fact, and it conflicts with my §7.2: I treat 10/17-10/21 as the only certain
   window for validation feedback.

### Missing hard vetoes or caveats (from the integration view)

- **A, silent default weight.** `combine_vote` and `combine_vote_agreement_shrink` give any source missing from
  `weights` a weight of 1.0 (`renderer_pds_topline.py` L297, L343). A 4th source not listed explicitly would get about
  50 % of the vote after normalization (vs 0.6/0.2/0.2). A5's A8 ("weight fixed in advance") covers the intent, but
  not this fail-open code path. It needs an explicit fail-closed veto.
- **A, the registry entry re-keys every cache.** `configs/datasets.yaml` is one of the `SOURCE_REGISTRY_FILES`
  (`cache.py` L49-55). A5's A2 requires a `datasets.yaml` entry before download. If that edit happens in the
  production worktree after the safety-net build, every key changes and the safety net's D cache becomes stale: no
  re-render without a full rebuild. The same applies to any write into the symlinked `data/processed` or
  `data/interim/replogle_*` registry files. A5's G1 covers `data/interim` and cache roots, but not `data/processed`
  or the registry-config edit. The entry must be made only on a candidate branch or worktree.
- **A, extra coupled variable.** Adding a source also changes the unweighted agreement count used by the PB-side
  shrink (`n_agree >= 2`, L361-362) and the PB norms (1.15 × the CPM norm, `neighbors.py` L173-186). "Adding KOLF" is
  therefore not a single mechanism, even with a fixed weight. A5 does not mention this.
- **C, calibration-identity hole.** The calibration artifact `params` have no CPM-amplitude field
  (`render_contexts.py` L351-357). If a CPM-side C is ever built, a stale calibration would still verify. This
  matters only if C2 is relaxed, but it should be listed.
- **Safety net, m_cap risk.** A5's Q9 (derived m above 1.7 on the real D/E/F means a STOP, with no fallback) is
  important and is missing from my report. I endorse it. It is a baseline risk, not a candidate risk. It needs a
  pre-agreed human decision before 10/22, because the m policy forbids clamping.
- **A, 0-byte placeholder.** A 0-byte file exists at `data/raw/KOLF/KOLF_data.h5ad`. It could fool a "skip if exists"
  downloader under R5. A5 does not mention it.
- **Cost of a render-only candidate.** Because the git SHA is part of every key, even a render-only candidate costs a
  full rebuild unless its code is in the commit that built D. A5's §7 row C ("render plus prep ≈ 1.5-2 h per variant")
  holds only after that first rebuild at the new commit.

---

## 3. Agreement or disagreement with A5's verdicts

| cand. | A5 | A4 (mine) | position |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT, sequenced after the safety net, kill date about 10/29 | GO_METADATA_ONLY_PREFLIGHT, time-boxed (≤10/18 for a pre-release validation route, ≤10/24 for the file to be on disk for the final route) | **Agree on the verdict.** We differ on the dates. A5's 10/29 kill date is too late from the integration view. A needs ingestion (~2-3 days) plus **two** full rebuilds: a validation-panel run (only if the validation leaderboard is open) and a final-panel run. Each takes about 6-8 h serially, and the 11/2 freeze plus the 11/3 clean rebuild also consume machine time. I would keep a "file on disk by about 10/24" gate and a "first evaluable entry by about 10/29" gate. The Coordinator should reconcile the two date sets. |
| B | HOLD, plus POST_FINAL if A has not passed R3 by A's kill date | HOLD, plus POST_FINAL if A does not reach R3 PASS | **Agree.** I add one point: reliability features are asymmetric across sources. K562-GWPS has no guide-level data or kd_efficiency, so per-source features would partly encode data availability. |
| C | POST_FINAL (stricter than the ceiling) | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY (equal to the ceiling) | **Compatible.** Both are at or below the ceiling. I accept POST_FINAL as the operative verdict. The only difference is whether the paper-only identifiability and artifact-field design may continue. I would keep that allowance, because it costs no machine time, but I do not object to POST_FINAL. I disagree with C2 as a hard veto (§2, item 3), not with the verdict. |

**Conflicts with my own report.**

- G6 vs my §7.2 (pre-release validation window): see §2, item 5.
- A5's Q9 m_cap risk is absent from my report; I adopt it.
- A5's flag (a), that "control-derived" is the Coordinator's reinterpretation of a "learned" gain, matches my U-C2.
  No conflict.

---

## 4. Items the Coordinator must resolve or ask the human

1. **Feedback-window policy.**
   - Does G6 apply? (G6 = no candidate heavy job before the safety net is published.)
   - Does the validation leaderboard keep scoring after 10/22?
   - Are final scores hidden?

   Together these decide whether any candidate can be evaluated at all before 11/4. Ask the organizers
   (`questions_to_organizers.md`).
2. **m_cap fallback** (A5 Q9). If the derived m on the real D/E/F exceeds 1.7, the pipeline STOPs and has no fallback.
   This needs a pre-agreed human decision before 10/22.
3. **Final prep route.** Choose between `prep_and_submit.sh`, which has an uncapped scope via `--scoped` and no
   watchdog, and the 10/16 watchdog wrapper.
4. **Candidate submission route.** Validation runs built on the mock spec cannot use `prep_and_submit.sh --submit`. A
   relabel-and-submit script per candidate needs approval.
5. **Backup operator** by 10/21. The production submit route is blocked without one. This does not block
   `valcheck_submit.py`-style routes, so the human should state which route the final may use.
6. **KOLF dates.** Reconcile A5's kill date (about 10/29) with mine (file on disk by about 10/24).
7. **Registry edits** (`datasets.yaml`, and the `cell_lines.yaml` p53 entry) happen only on a candidate branch, never
   in the production worktree after the safety-net build.
8. **Disk.** `data/` is at 400 GB, which is over the CLAUDE.md 200 GB trigger (A5 Q4). Was this level approved, and is
   +46.7 GB (or +189 GB) for KOLF acceptable?
