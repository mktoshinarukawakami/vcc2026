# A5 — Risk & Governance Auditor (Multi-agent Round 1)

Written 2026-10-16 ~22:00 JST. Read-only and independent. No edits to existing files, no web access, no git
commands, no submissions, no downloads. Only hashing of files under 100 MB, and `du`/`df`.
Labels: **VERIFIED** (I checked it myself against the cited file or code), **UNVERIFIED** (claimed somewhere and
not checked by me), **ESTIMATE** (my inference or arithmetic from verified numbers).
Section 10 is the Evidence Pack audit the Coordinator asked for. Sections 1–9 follow the brief's contract.

---

## 1. Scope and method

Read in full:
- `reports/multi_agent/round1/ROUND1_BRIEF.md`
- every file in `evidence_pack/production-valcheck-v1/` (37 files plus MANIFEST.json)
- `kolf_metadata_audit/KOLF_METADATA_AUDIT.md`, `coverage_validation_panel.json`, `raw_metadata/*` (the figshare JSON,
  README, repo tree, viewer meta, gene_ids.txt)
- `/home/user/vcc/CLAUDE.md`, `/home/user/vcc/docs/production_schedule.md` (and the rehearsal copy, which differs by
  one line), `/home/user/vcc/docs/chatgpt_consult_2026-10-13.md`, `docs/questions_to_organizers.md`,
  `docs/dataset_notes/kolf2_1j.md`
- Configs: `configs/submit_account.yaml` (exists ONLY in `/home/user/vcc_mock_rehearsal/configs/`),
  `configs/production.yaml`, `configs/production_resources.yaml`, plus greps of `configs/datasets.yaml` and
  `configs/cell_lines.yaml`
- Memory notes: MEMORY.md, `production-final-pipeline-state.md`, `kolf2-1j-blocked-access.md`,
  `single-variable-submissions-required.md`, `vcc-submit-no-description.md`, `cpm-amplitude-nmae-reach-tradeoff.md`,
  and greps of `kaipengm2-repo-review.md` / `k562-gwps-vote-underweighted.md`
- `/home/user/vcc/reports/submissions_since_1005.md` (head), plus `tokis315_status_raw.json` and
  `kimuraipu_status_raw.json`

Code read (read-only), with the lines cited:
- `src/vcc2026/production/spec.py:52` (canonical_json), `:84-93` (spec_sha256)
- `resolved_spec.py:20-45`
- `m_policy.py:85-95` (derive_m, m_cap STOP), `:109-134` (artifact verification)
- `cache.py:27-29` (KEY_FIELDS include `git_sha`, `source_registry_sha256`, `stage_code_sha256`), `:93-96` ("+dirty")
- `neighbor_policy.py:20-21` (FINAL_ADAPTERS)
- `adapters/official_final.py:1` (PLACEHOLDER)
- `scripts/production/account_check.py:35,43-45`
- `scripts/production/render_contexts.py:103,117,151` (m applies to the PB side only)
- `scripts/production/prep_and_submit.sh:11-19,47,88,115-119`

Checks performed:
1. sha256 + byte size of all 37 MANIFEST entries.
2. Float-exact comparison of BASELINE_FACTS against the raw status JSON; the diffs and shares recomputed.
3. The normalized/resolved spec and the calibration-artifact canonical SHAs recomputed with the code's own
   `canonical_json`.
4. block_mapping_audit.tsv parsed (900 rows) and cross-joined with `mock_render/block_hashes.tsv`.
5. All 42 cached D/PB/pairs/rows files named in `d_pb_hashes.json` re-hashed, under
   `data/interim/production_cache/mock_def_full/` (each file under 100 MB).
6. Pack copies compared byte-for-byte with the originals in `data/interim/production_runs/mock_def_full/` and
   `reports/validation_leaderboard/`.
7. Secret/email grep over the pack.
8. `du`/`df`.

Skipped because they are over 100 MB: `prediction.h5ad` and `prediction_ABC.h5ad` (19,204,731,840 B each) and the
`.vcc` (3,924,049,920 B). For these I checked existence and byte size only.

## 2. VERIFIED facts used

| # | fact | evidence |
|---|---|---|
| F1 | Evidence Pack integrity: 37/37 MANIFEST entries match sha256 and bytes. No missing or extra files. MANIFEST.json sha256 = `41537e38a534…cd476`, the same value recorded in the memory note `production-final-pipeline-state.md` (an external anchor) | sha256sum; MANIFEST.json |
| F2 | BASELINE_FACTS agrees float-exactly with the raw status: Overall, the 6 raw metrics, the 6 component scores, entry, rank, date, partition, panel and anchors. Overall = mean of the 6 component scores (difference 2.8e-17). Diffs vs toki315 and キムライプ recompute exactly. REACH share of the gain = 0.68551 | `result/leaderboard_status_raw.json`, `result/production_valcheck_v1_result.json` |
| F3 | The reference values in result.json for toki315 and キムライプ equal the saved status JSONs (same anchor set r4) | `/home/user/vcc/reports/tokis315_status_raw.json`, `kimuraipu_status_raw.json` |
| F4 | Pre-registration: the plan SHA `633e07af…` matches the file. The plan was fixed 15:56:49 JST, before the relabel (15:58), prep (16:12) and submit (16:49:45 JST = 07:49:45Z). The decision flags reproduce from the plan thresholds | `result/production_valcheck_v1_plan.{yaml,sha256}`, relabel audit, submission_record |
| F5 | Spec identity: the recomputed canonical SHAs equal the embedded ones (normalized `5eb3d5b4…`, resolved `b99746de…`), and the resolved `base_spec` equals the normalized body. The calibration-artifact body SHAs equal the resolved spec. `derived_m` recomputes exactly: D 1.535430634510876, E 1.591029519452897, F 1.6596656603695497. Final B/claim: 0.94786, 0.94507, 0.94762, all in [0.94, 0.96] | `spec/*`, `calibration/*`, `m_policy.py:85-95` |
| F6 | D/PB: for each context, the nb50 `D_cpm_render`/`D_pb_render` SHAs equal the resolved-spec `cpm_d_sha256`/`pb_d_sha256`. All 42 cached files re-hashed and matched. The key git SHA is `2745444…` with no "+dirty" suffix, so tracked src/scripts/configs matched HEAD when the keys were made (untracked files are not covered) | `d_matrices/d_pb_hashes.json`, `cache.py:93-96` |
| F7 | Relabel audit: 30/30 checks true, verdict PASS. Block mapping: 900/900 equal. The old SHAs equal `mock_render/block_hashes.tsv` 900/900. Per-context totals and the nnz sum (2,397,716,529) agree across the relabel audit, the block TSV and output_validation | relabel/, block_mapping_audit.* |
| F8 | Prep resources: peak RSS 23.6 GiB on 25.44 GiB RAM, swap peak 35.6 GiB of 48 GiB, min SwapFree 11.86 GiB, prep 1299.9 s, `vcc prep` RAM estimate 61 GiB. Stored entries 2.398e9 against a review threshold of 2.52e9 (4.9 % headroom) | `prep/prep_validation.json`, `prep_full_result.json` |
| F9 | Quota: 1 of 2 validation slots used on 2026-10-16 (`limits.spent 1, limit 2`) | `result/production_valcheck_v1_result.json` account_after |
| F10 | `account_check.py` STOPs a FORMAL submit (adapter in `FINAL_ADAPTERS = mock_final_adapter, official_final_adapter`) unless `backup_operator_status == "resolved"`. The config says `unresolved`, deadline `2026-10-21` | `account_check.py:35,43-45`; `neighbor_policy.py:21`; `configs/submit_account.yaml:7-8` |
| F11 | `official_final_adapter` is a PLACEHOLDER, to be implemented after the 10/22 release is inspected | `src/vcc2026/production/adapters/official_final.py:1` |
| F12 | m multiplies only the pseudobulk side (`pb_ratio * m`). The CPM-side amplitude argument is fixed at 1.0. m is re-derived per context to reach B/claim 0.95, and an m above `m_cap 1.7` is a STOP (no clamping). F's derived m 1.6597 leaves 2.4 % headroom | `render_contexts.py:117,151`; `m_policy.py:85-95`; `production.yaml:40-44` |
| F13 | Cache keys include `git_sha`, `source_registry_sha256` and `stage_code_sha256`. Any commit, source-registry change or stage-code edit invalidates the cached D matrices (forces a ~5.7 h rebuild) | `cache.py:27-29` |
| F14 | Measured compute basis: pairs 120 s, dmat_cpm 9596 s, dmat_pb 11075 s, prom 60 s, nb50 120 s, render 3680 s. Total 24,651 s ≈ 6.85 h. Upload plus scoring took ≈ 25 min (submitted 16:49:45 → finished 17:15:02 JST) | `production.yaml:60`; submission_record |
| F15 | Production vote: `V11_WEIGHTS_RATIO "3:1:1"` (both sides). `V11_VOTE_AGREEMENT_SHRINK 0.5` is on the PB side only | `production.yaml:17,28` |
| F16 | Disk: `/home/user/vcc/data` = 400 GB (interim 308, raw 84, processed 8.2). Filesystem 482 GB used, 475 GB free. `vcc_mock_rehearsal/data/interim` is a symlink into the main repo's `data/interim` | `du`, `df`, `ls -la` |
| F17 | KOLF metadata: CC BY 4.0, `is_public true`, `download_disabled false`. Files: strong subset 46.72 GB, full 189.39 GB (decimal; the 43.5/176 in the 09-16 note are the same sizes in GiB). Authors Doctor, Nourreddine, Mali; DOI 10.25452/figshare.plus.27261219 | `raw_metadata/figshare_article_27261219.json` |
| F18 | KOLF has no entry in `configs/datasets.yaml` (either repo), and KOLF2.1J has no entry in `configs/cell_lines.yaml` (no tp53_status) | grep |
| F19 | `gene_ids.txt` has 11,693 lines: 11,692 genes plus a final `NTC NTC` row. Validation-panel coverage is 282/300 | raw_metadata; coverage json |
| F20 | Production prep path `prep_and_submit.sh` runs `nohup vcc prep` with an 80 GB free-disk check. It has none of the systemd scope, PSI/progress watchdog or resource gate used by the successful valcheck/mock preps | `prep_and_submit.sh:11,47,88`; `prep_validation.json` |
| F21 | Standing rules: one variable per real-LB entry (2026-09-15). Pre-register before submitting. Local NMAE up may justify adoption; local PDS-only up does not; local PDS down means reject (2026-09-11). Never pass `-d` to `vcc submit` (`prep_and_submit.sh:15` agrees) | memory notes; MEMORY.md |
| F22 | Organizer questions (which final entry counts, freeze/select, final-phase limit, whether failed attempts count) are drafted and unanswered. `is_final` is set by the server | `docs/questions_to_organizers.md` |
| F23 | Project history: the CD4 T source (houji-cha, context A only) scored 0.1326 vs mugi-cha 0.1398 (build was confounded). The cpm1.2 CPM-amplitude change scored 0.1245 vs 0.1362 (NMAE worse, REACH better). potato gratin (agreement-weighted amplitude) scored 0.1408. LOCO reached the opposite conclusion to the leaderboard twice | consult doc §5–6; `cpm-amplitude-nmae-reach-tradeoff.md` |

## 3. UNVERIFIED claims, and how each could be verified

| # | claim | source | how to verify |
|---|---|---|---|
| U1 | Final-phase scores are not visible before the deadline | consult §1 ("公式で要確認") | official rules, or the organizers (Q1–Q2) |
| U2 | Quota is 2/day with the reset at 00:00 UTC (09:00 JST). The final-phase limit is unknown | consult l.38 ("未確認"); brief | official rules / organizer Q3 |
| U3 | Whether the validation partition stays open for scoring after 10/22 | — | rules, or `vcc status` after the release |
| U4 | Commit 2745444 exists, is reachable and is clean (it was "not pushed, no tag" as of 10/15) | memory note | human: `git cat-file -t 2745444`, then tag it |
| U5 | KOLF median >5,000 UMI/cell; KD efficiency on our targets; batch/NTC structure; gene axis/reference | 09-16 note; KOLF audit U1–U6 | R1 `inspect_dataset.py` on a downloaded file, backed mode only |
| U6 | What the viewer int8 matrix contains (10,167 × 38,606, scale 0.04) | KOLF audit U3 | the viewer code in `docs/js/main.js` (metadata-only read) |
| U7 | KOLF paper in "Nature Biotechnology 2026" | `kolf2_1j.md` | figshare cites only bioRxiv 10.1101/2024.11.03.621734 |
| U8 | KOLF coverage of the D/E/F targets | — | on 10/22, intersect the released target list with the saved `gene_ids.txt` (minutes, no download) |
| U9 | The WAF block still applies (last tested 2026-09-16) | `kolf2_1j.md` | human browser test only; do not try to get around the challenge |
| U10 | KOLF2.1J p53 status (needed for the R3 p53-module check) | — | literature, then add to `cell_lines.yaml` |
| U11 | License of the viewer files in the MIT-licensed code repo (derived from CC BY 4.0 data) | repo README says MIT | read LICENSE and the repo docs. Until then, treat the files as CC BY 4.0 |
| U12 | Whether the challenge rules require external datasets to be disclosed or attributed | — | official rules |
| U13 | Top-team "learned context-conditioned transfer gain": what it is and whether it explains their score | user-collected leaderboard notes (consult §8.2) | not verifiable; the link between notes and scores is unknown |
| U14 | Whether the user has accepted `data/` going over the 200 GB line (CLAUDE.md human-judgement item 6) | `gse314342_coverage.md` shows ~175 GB earlier | ask the human |

Flags on the Coordinator's reading of the candidates:
- **(a) Candidate C.** The top-team note says the gain is *learned* ("学習したコンテキスト条件付き転移ゲイン"). It does
  not say "control-derived"; that wording is the Coordinator's reinterpretation. Production already has a
  control-derived per-context amplitude, m (F12), so a scalar per-context gain overlaps with it (see the C vetoes).
- **(b) Candidate B.** The agreement shrink is on the PB side only (F15). "Sign vote + agreement shrink" is right for
  PB, not for CPM.
- **(c) KOLF audit consistency.** The audit says "raw copies + SHA-256 in raw_metadata/", but there is no SHA file
  there. The SHA-256 values I computed are in §10. The audit's "11,693 rows" includes the NTC row (F19).

## 4. External data required

| item | size | access | approval needed |
|---|---|---|---|
| `KOLF_Strong_Perturbations.h5ad` | 46.72 GB (VERIFIED) | figshare+, AWS WAF bot-challenge from this machine (UNVERIFIED as of today, last seen 09-16). Only route: a human downloads in a browser and transfers the file, or a presigned URL valid for minutes | heavy_download_allowed (currently false). Disk approval (data/ is already 400 GB, over the 200 GB trigger). Registry entry in `datasets.yaml`. Publisher MD5 check (R5) |
| `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB (VERIFIED) | same | as above. Authors recommend 256 GB–1 TB RAM; this box has 25 GB, so backed/chunked mode only (R5). ESTIMATE: impractical before 11/2 |
| Viewer matrix `docs/data/panel/all/chunk_*.bin` | 392.5 MB (VERIFIED) | GitHub raw | explicitly forbidden in Round 1 ("viewer chunks"). Meaning unverified (U6) |
| VCC final release (controls, target list) | unknown | `vcc` CLI on 10/22 | none (critical path) |
| Official rules / organizer answers | — | team email | team member must send `questions_to_organizers.md` |

## 5. Hard vetoes (any one stops the candidate)

**Global (A, B and C):**
- **G1.** Anything that changes the Safe baseline. That covers:
  - the production profile;
  - `configs/production.yaml`;
  - resolved spec `b99746de…`;
  - the production worktree at 2745444;
  - its caches under `data/interim/production_cache/mock_def_full/`.

  Candidate work needs its own worktree **and** its own cache_root/run directory, because
  `vcc_mock_rehearsal/data/interim` is a symlink into the main repo's `data/interim` (F16).
- **G2.** Using the remaining 2026-10-16 validation slot, or making any submission in Round 1.
- **G3.** Bundling. A+B in one entry, or C together with any m/CPM/weight change, breaks the single-variable rule (F21).
- **G4.** No pre-registration (prediction ranges, a decision rule and a SHA fixed before the result).
- **G5.** Evidence that is local-PDS-only, or a local PDS decrease (F21).
- **G6.** Any candidate heavy job (download, chunked extraction, D rebuild, render, prep) before the first
  final-panel safety-net entry is `published`. The machine runs one heavy job at a time on 25 GB RAM; prep already
  uses 35.6 GiB of 48 GiB swap (F8).
- **G7.** A rationale that credits a single component of production-valcheck-v1 (uniform cap, calibrated m or stable
  seeds). The baseline's no-attribution rule forbids this.
- **G8.** A final-phase candidate submission while organizer Q1 (which entry counts) is unanswered, unless the team
  is willing to have that entry counted as the final one.

**A (KOLF2.1J):**
- A1: Any automated attempt to get past the WAF challenge. Use a human browser only, with explicit approval.
- A2: No `datasets.yaml` entry (URL, DOI, license CC BY 4.0, MD5) before download (F18), or the publisher MD5 does
  not verify.
- A3: R1 — no adapter before `inspect_dataset.py` has been run on the real file and `kolf2_1j.md` records
  `.obs`/`.var`. The viewer matrix must not be used until U6 is resolved.
- A4: R3 — the KD check, the NTC split check and the p53 module check do not pass. The p53 check needs a KOLF2.1J
  tp53_status in `cell_lines.yaml`, which is missing. Also: no pre-registered substitute for the cross-dataset check
  (that check is only defined for K562).
- A5: R5 — full loads; pickle intermediates.
- A6: Disk growth past the human-approved limit (F16).
- A7: D/E/F coverage falls below a pre-registered threshold (U8). Set the threshold before 10/22.
- A8: The new source's vote weight is tuned rather than fixed in advance (that would bundle A with B).
- A9: The CC BY 4.0 attribution (authors, DOI) is not recorded in the repo. The no-`-d` rule means the leaderboard
  entry cannot carry it.

**B (reliability-weighted integration):**
- B1: No new source has passed A4. Without one, B is a re-tune of the 3-source vote, which has already been explored:
  - 2:1:1 and 3:1:1 (the 3:1:1 entry was bundled);
  - fusion (rejected);
  - potato gratin.

  The project rule is no re-proposal without new evidence.
- B2: Per-target weights fitted on validation targets. D/E/F has 300 new targets, so these cannot transfer. Only
  per-source weights, or weights derived from sources or controls, are admissible.
- B3: Support from the harness or LOCO only (F23).
- B4: Shipping B in the same entry as A.

**C (context-conditioned transfer gain):**
- C1: A scalar per-context gain on the PB-side response. ESTIMATE from F12: calibrate_b_claim re-derives m ≈ m/g, so
  the effect cancels (a no-op that wastes a slot). This assumes B scales with amplitude², which the m rule also
  assumes.
- C2: A gain on the CPM side. That is a CPM-amplitude change, with a real-LB negative analogue (cpm1.2, −0.0117
  Overall, F23).
- C3: A gain learned from validation A/B/C labels (validation-tuned).
- C4: Any PB-side gain g < ≈0.976 in an F-like context. ESTIMATE: 1.6597/g > m_cap 1.7, which is a pipeline STOP
  (F12).
- C5: implementation_allowed is false. C also touches the render stage key.

## 6. Estimated transfer value for D/E/F

| cand. | direction | rough Overall magnitude | confidence | assumptions / basis |
|---|---|---|---|---|
| A | unknown | unknown (no number can be justified) | low | Cross-line transfer is weak (K562 vs HCT116 centered cosine ≈ 0.002, consult §7.3). The project's only LB-tested source addition was negative (houji-cha −0.0072, confounded, F23). GSE314342 was parked before LB. Possible upside: targets missing from K562 (29/300 on val) fall back to Orion only. The D/E/F context identities and KOLF coverage are unknown until 10/22 (U8). hiPSC is a distinct lineage |
| B | unknown | unknown | low | Depends on A. Earlier weight and fusion changes gave mixed or negative results, and local evaluation does not predict LB (F23) |
| C | ≈0 (scalar PB gain), negative risk (CPM side), unknown (gene/target-varying) | ESTIMATE ≈0 for the PB scalar; the CPM-side analogue was −0.0117 at 2× | medium for the PB-scalar no-op (code-based); low otherwise | F12 code path; F23 analogue; U13 |

## 7. Deadline risk

Critical path, from VERIFIED items plus ESTIMATEs:

- **10/17–10/21:**
  - backup operator (F10: code-blocks the formal submit);
  - organizer questions (F22);
  - prep-route decision (F20);
  - commit/tag of 2745444 (U4);
  - host power hardening (the memory note records AC loss, sleep and a Windows Update reboot during prep attempts);
  - `submit_account.yaml`, which exists only in the rehearsal configs.
- **10/22–10/23:**
  1. implement `official_final_adapter` (F11);
  2. preflight;
  3. ≈6.85 h compute (F14);
  4. ≈22–26 min prep;
  5. ≈25 min upload and scoring.

  This produces the safety net. ESTIMATE: realistically 10/23 JST if nothing stalls.
- **10/24–11/1:** 9 nights, so at most about 9 full D rebuilds, one per night (ESTIMATE). The quota is 2/day if the
  final-phase limit matches validation (U2).
- **11/2–11/4:**
  - 11/2: freeze;
  - 11/3: clean rebuild (~8 h);
  - 11/4: final;
  - 11/5 23:59 UTC: deadline.

| cand. | vs 10/22 safety net | vs 11/2 freeze | vs 11/4 final | competes with |
|---|---|---|---|---|
| A | **High.** Before 10/22, the human download and transfer (46.72 GB) competes with the backup-operator, organizer and prep-route tasks. Any processing in 10/17–10/21 risks leaving swap and disk in a degraded state at release | **High.** ESTIMATE ≥2–3 operator and machine days before the first evaluable entry: download, MD5, inspect, adapter, R3, chunked extraction, a 5.74 h D rebuild, render, prep. Each variant uses a full night | Low if the kill date holds | operator time 10/17–21; nightly slots 10/24–11/1; disk |
| B | none if HOLD holds | **Medium–high.** Each weight variant is a full D rebuild (F13), possible only after A passes | Low | the same nightly slots as A |
| C | none | Low compute (render plus prep ≈ 1.5–2 h per variant, ESTIMATE), but high model risk and m_cap STOP risk (C4) | Low | render/prep slots |

Cross-cutting: if U1 is true (final scores hidden), 10/24–11/1 final-panel entries give no feedback, and if
"latest entry counts" (Q1), each candidate entry can replace the safety net. Either way, the expected value of
any candidate entry rests on priors alone.

## 8. Verdict recommendation (equal to or stricter than the ceiling)

| cand. | verdict | one-line reason |
|---|---|---|
| A | **GO_METADATA_ONLY_PREFLIGHT** (= ceiling), sequenced after the safety net | Only zero-download steps: D/E/F coverage from the saved `gene_ids.txt`, a pre-registered coverage gate, a registry/attribution draft, and the WAF/disk decisions put to the human. Heavy work comes only after the safety net is published, plus a kill date (ESTIMATE ~10/29) to leave ≥2 nightly slots before the freeze |
| B | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY** (= ceiling), plus a date kill switch: it becomes POST_FINAL if A has not passed R3 by A's kill date | Without a new source, B re-tunes already-explored weights; per-target weights cannot transfer to the new targets |
| C | **POST_FINAL** (stricter than the ceiling) | A scalar PB gain is cancelled by calibrated m (code-verified path). The CPM-side form has a negative LB analogue. A learned form needs validation labels. It also adds m_cap STOP risk |

## 9. Open questions for the human

1. Who is the backup operator, by 10/21? If no one, do you explicitly accept that `account_check.py` blocks the
   formal safety-net submit (F10)?
2. Will a team member send `questions_to_organizers.md` now? Final scores before the deadline, which entry counts,
   and the final-phase limit (U1–U3) decide whether any candidate entry is safe.
3. Which prep route will the final use: `prep_and_submit.sh` (nohup, no watchdog) or the watchdog wrapper that
   succeeded on 10/16 (F20)? Does each final prep need its own approval?
4. `data/` is 400 GB, over the CLAUDE.md 200 GB trigger. Is that level approved? Is +46.72 GB for KOLF acceptable,
   or should old interim directories be cleaned first?
5. KOLF: will you download in a browser and transfer the file? Which file, and when (only after the safety net is
   published)? Do you approve adding the `datasets.yaml` and `cell_lines.yaml` entries?
6. Where should the CC BY 4.0 attribution be recorded, given the no-`-d` rule? Do the challenge rules require
   disclosure of external data (U12)?
7. Should 2745444 be committed, tagged and pushed before 10/22 (U4)?
8. The stored vcc login is revoked and an inline token works (memory note). Should the credential be refreshed
   before 10/22?
9. If a D/E/F context gives derived m > 1.7 (F has 2.4 % headroom today), what is the pre-agreed safety-net
   fallback? By design that is a STOP.

---

## 10. Evidence Pack audit (production-valcheck-v1)

| required item | result | detail |
|---|---|---|
| MANIFEST integrity | **PASS** | 37/37 sha256 and bytes. No extra or missing files. MANIFEST sha `41537e38…` matches the memory-note anchor |
| result md/json | **PASS** | Values identical to the raw status. result.json is byte-identical to the original in `reports/validation_leaderboard/` |
| raw status JSON | **PASS** | All fields match BASELINE_FACTS float-exactly; `is_terminal true`, `published` |
| BASELINE_FACTS vs raw | **PASS** | All metrics, scores, diffs and shares recomputed exactly. REACH share 0.6855 (≈69 %) |
| context relabel audit | **PASS** | 30/30 checks true. Original SHA and mtime unchanged. Totals agree |
| block mapping audit 900/900 | **PASS** | 900 rows all equal. The old SHAs match `mock_render/block_hashes.tsv` 900/900. nnz sum 2,397,716,529 |
| prediction SHA (`e5dbf21f…`) | **PASS (record-level)** | Consistent in 7 places. The file exists at the recorded 19,204,731,840 B. Not re-hashed (>100 MB) |
| semantic SHA (`13d1a6ae…`, `d450f598…`, counts-only `b3824eb2…`) | **PASS (record-level)** | Consistent across relabel, semantic json, block audit, validation_metadata and BASELINE_FACTS. Not recomputed (needs a 19 GB scan) |
| validation .vcc SHA (`fd75b979…`) | **PASS (record-level)** | Consistent across 8 records. The file exists at 3,924,049,920 B. Not re-hashed |
| normalized / resolved spec SHA | **PASS** | Canonical SHAs recomputed: `5eb3d5b4…`, `b99746de…`. Note: these are canonical-body SHAs, not file SHAs (file SHAs are `940dda46…`, `f8c278af…`); the labels in BASELINE_FACTS do not say so (gap N1) |
| D/PB hashes | **PASS** | Equal to the resolved spec for D/E/F. All 42 cached files re-hashed and matched |
| calibration artifacts | **PASS** | Body SHAs, `derived_m` and the B/claim window all verified. Pack copies are byte-identical to the run copies |
| prep resource report | **PASS** | Inputs 5/5, preflights 9/9 ×2, dry-run 12/12, full 17/17, resource gate, both watchdog TSVs |
| pre-registered plan + SHA | **PASS** | `633e07af…` matches. Fixed before the result |
| no secrets | **PASS** | No tokens, keys or emails. Only identifiers are present: team_id `Fw2n…` and the entry IDs |

Gaps and notes. None of them blocks using the pack.
- **N1.** Label the spec and calibration SHAs as canonical-body hashes.
- **N2.** The large artifacts outside the pack are writable (`rw-r--r--`). Consider `chmod 444` (human action; I
  made no change).
- **N3.** Git 2745444 not verified (U4).
- **N4.** The KOLF folder sits outside the pack. It has no SHA file, and its figshare JSON contains a public
  third-party contact email (pmali@ucsd.edu), which is not a project secret. SHA-256 values I computed:

  | file | sha256 |
  |---|---|
  | `raw_metadata/figshare_article_27261219.json` | `e982a1856293c8ed61deb318d774b795ad1108847a33f34726c6126678a8db10` |
  | `raw_metadata/github_README.md` | `659efacf8182e188a05e652e259df0e217e4a62ef3e781b49c077094f422bcc5` |
  | `raw_metadata/github_docs_data_panel_all_meta.json` | `ed4c569933cb62675db09e418290b5866632efcd5627ad8a629c6ca69da13cfe` |
  | `raw_metadata/github_docs_data_perts_index.json` | `450290502b32b8f19f7ec9bc9d7c757370a6bb144c974cb7bd8bff26661048d8` |
  | `raw_metadata/github_gene_ids.txt` | `1ea21e63eebc4cc99159092ee33ce2ea902598dc52babbea695edabb98018bc2` |
  | `raw_metadata/github_psp_notebooks_input_files_k562_strong_perturbations.txt` | `f839251aa8a1adb679cc415bfd37000a48c4abe5e52887f32e1897a3dc5efc11` |
  | `raw_metadata/github_repo_tree.json` | `fe3a45dbd9655d1397e417912bf0a8f70b65192fdd42714b907b1aa1dd85d4d7` |
  | `coverage_validation_panel.json` | `db70dd85701f1a9099056b7e05fa89dd6544af6d3b3aeedfad8eb87c593fb717` |
  | `KOLF_METADATA_AUDIT.md` | `a9a6323872a4a55eca4c4ad7654a2254481dedd6136ec5af17dfed93887d900e` |
