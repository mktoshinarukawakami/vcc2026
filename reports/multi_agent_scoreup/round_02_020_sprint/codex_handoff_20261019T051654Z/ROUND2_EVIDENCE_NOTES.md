# Track A Round 2 report evidence notes

Prepared 2026-10-19 JST by the read-only evidence specialist. **Track A results remain provisional because the guide-separation definition is unresolved.** No real response matrices were decoded, fitted, or evaluated by this specialist. This note is source evidence for the coordinator, not a completed sealed decision.

Labels: **VERIFIED** means checked in the named local artifact; historical measurements remain historical. **ESTIMATE** means an explicitly attributed calculation or projection. **UNKNOWN** remains unverified. Historical reports' own VERIFIED labels do not prove present hardware, licence eligibility, or run status.

## Track A / Track B relationship

- **VERIFIED:** Track A holds frozen split `22a4950e…` and frozen nested linear selection `ed3536db…`. Track B STOP is a separate research worktree's data-admissibility decision, documented in its `STOP_RECORD.json` and `ROUND2_REPORT.md`.
- **VERIFIED:** Track B reports missing guide/cell ledgers in all eight PB NPZ files; strict all-input guide overlap of 2,171 pairs (K562_essential/RPE1) and 19,812 (HCT116/HEK293T); no local complete Orion cell ledger; reuse of the same 38,176 H1 control `(cell,batch,guide)` tuples across three partitions; and Nadig raw-specific licence UNKNOWN. Its split is BLOCKED_DRAFT, accepted=false, frozen=false. Real fit/evaluation was not run in that track.
- **VERIFIED:** Track B explicitly distinguishes shared libraries from proof of cell/response leakage. Its strict guide rule was preserved pending human interpretation. Track A's `guide leakage` must be **NOT_CHECKED**, never inferred as zero.
- **VERIFIED:** Track B flagged the inherited original A2 selection on outer held-out VAL truth. Track A's later DESIGN phase-2 supplement and selection file document replacement by inner context holdout and inner VAL selection; this addresses selection design, not the guide/source blockers.
- **UNKNOWN:** Final Track A test metrics/gates/alpha/winner are pending the coordinator's run observation and completed decision JSONs. The root reported host evidence at 2026-10-19 05:17:48 UTC / 14:17:48 JST that candidate `best` was RUNNING. This specialist did not perform a separate process check and does not conclude STOP/FAIL from missing output.

## Requested 21-item mapping

The current request compresses a 21-item sequence. The earlier Track B `evidence_pack/USER_HANDOFF.txt` §23 instead enumerates 34 items; no separate historic list of exactly 21 was discovered in the files inspected. The following is an explicit expansion of the current request's order, not an invented quotation of a historical enumeration.

| # | Item | Evidence available / correct present reporting |
|---:|---|---|
| 1 | hardware | **VERIFIED historical snapshot:** Track A `hardware_preflight.md`, recorded 2026-10-17 11:30:44 JST: Intel Core Ultra 7 366H / 16 cores, Intel integrated graphics; no NVIDIA/CUDA; 26,047 MiB RAM and 49,152 MiB swap; 467 GiB root free; data ~400 GB. Current free RAM/swap/disk are UNKNOWN to this specialist. No local STATE training. Cloud allocation UNKNOWN. |
| 2 | STATE licence | **VERIFIED saved-source audit:** code CC BY-NC-SA 4.0; separate model Non-Commercial Licence and AUP. A1 called its legal reading CONDITIONAL GO, but participation entity/sponsorship, prize compatibility, external-model rules, and acceptable disclosure route remain UNKNOWN. **Operational decision: HOLD**, as the handover specifies. Do not adopt A1's suggestion of `-d`; the current user forbids it. |
| 3 | STATE repository / commit | **VERIFIED local audit:** official `https://github.com/ArcInstitute/state`; arc-state 0.11.1, tag v0.11.1 `cc22e694f9d16b2a817fc91d115d58650b69c745`; wheel SHA `087a8c12ac4931dd5cb5275cf0eaef8b6d660cf2b422ec769a86859fcd463bf2`. Historical pinned main `9bbfe78a434a55205e4de834e1ea99f85f7a3add` has version 0.11.3. Current upstream HEAD UNKNOWN; no new fetch. No PyPI provenance attestation in saved audit. |
| 4 | STATE smoke | **VERIFIED historical synthetic mechanics:** 2,250 cells × 400 genes, three contexts, 15 targets; tiny 300-step CPU train ~30 s / 0.70 GiB; infer 750 × 400 with zero NaN/Inf; same-seed weights and predictions bit-identical. Checkpoint infer/resume needed `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` for own checkpoints. Direction was not learned (centered cosine ~0); mechanics PASS does not mean biological quality PASS. New STATE runs this Codex task: 0. |
| 5 | STATE full-training resource estimate | **VERIFIED historical probe timing files:** tutorial-sized synthetic 18,533-gene model, 30 steps 315.02 s / 5,640,380 KiB RSS; 20 steps 561.85 s / 5,962,336 KiB RSS. **ESTIMATE:** A1's iteration-speed extrapolation is 32–159 h/run; naive whole-command wall extrapolation is ~117–312 h/run (includes overhead, not a prediction). Official saved T4 tutorial ~1.25 it/s implies ~8.9 h/40k-step run, ~45 T4-h for five runs or ~89 T4-h for ten; proposed ≥16 GB VRAM/64 GB host RAM/100 GB disk is ESTIMATE. Actual cloud allocation, VRAM use, price, and real-data wall time UNKNOWN. |
| 6 | datasets | **VERIFIED from A3 build report/header metadata:** eight PB contexts; table below. Existing NPZ sizes sum **5,746,558,003 bytes = 5.352 GiB**, by stat only at 05:18:11 UTC; no matrix loading. A3's R3 statement means its median self-LFC KD criterion, not complete new proof of every CLAUDE R3 test or source admissibility. |
| 7 | split hash | **VERIFIED fresh SHA-256:** `22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60`; F1 K562_essential (all K562 removed from labels), F2 HCT116, F3 HEK293T, F4 RPE1. Historical manifest counts: train 10,940 / VAL 3,606 / TEST 3,832; common mask 6,721. Source/guide caveats prevent final acceptance under Track B's stricter definition. |
| 8 | linear design | **VERIFIED DESIGN phase 2 / selection JSON:** mean, ridge_stack, RRR, tensor; masked source availability, masked basis projection; training KD gate None or −0.5. Grid_v1a: 332 configs; 12 inner context tasks; max 1,000 inner VAL query targets. Selection ranks four metrics within inner tasks; fold-specific config/family frozen before outer metric. No production integration by this turn. |
| 9 | STATE held-out metrics | **NOT_EVALUATED** on real sealed evaluation. Synthetic smoke is separate. |
| 10 | linear held-out metrics | Final outer TEST metrics **UNKNOWN/pending**; no final JSON received by specialist. Inner selection metrics below are selection evidence, not outer held-out result or gate evidence. |
| 11 | Safe held-out metrics | Final outer `safe_analog_v0` metrics **UNKNOWN/pending**. Safe production validation Overall 0.149434 and its raw metrics are historical official results, not these folds. Safe analog has 13 documented fidelity gaps, including missing control-covariance/z-ramp/NTC clip/promoter/2–50 kb cap pieces. |
| 12 | hard gate | Actual PASS/FAIL **UNKNOWN/pending**, never infer FAIL from A6 forecast or inner metrics. Gate rule remains six efficacy requirements in ≥3/4 folds, integrity in all folds; report each gate and joint passing-fold count separately. Guide NOT_CHECKED prevents a full verified leakage-zero claim. If completed result FAILs, apply the user's stop rule; no relaxation executed. |
| 13 | winner | Final performance winner **UNKNOWN/pending**. F1/F4 inner winners tensor and F2/F3 inner winners ridge_stack do not establish the final winner. STATE cannot be selected from absent real benchmark. |
| 14 | alpha | Final selected global alpha **UNKNOWN/pending**. Allowed {0.25,0.5,0.75,1.0}; selected from outer VAL by A4, then TEST gates; no eligible alpha -> None/FAIL. Do not confuse kappa grid params with blend alpha. |
| 15 | score projection | Candidate-specific projection **UNKNOWN**, since final metrics absent and sealed proxy is not calibrated to leaderboard. **ESTIMATE from A6:** user's MSE .75 / REACH .22 / FID .515 / PDS .81 scenario gives Overall .1950–.1974 with NMAE/JAC fixed; original brief's ~.203 is an unvalidated earlier estimate. |
| 16 | prospect of 0.175 | Quantified probability **UNKNOWN**. **ESTIMATE:** A5's slope approximation suggested MSE ~.785; A6's two maps require ~.767–.773 with other components fixed, or ~.75 if PDS drops to .81. Stage-1-only MSE .75/PDS .81 scenario ~.1756–.1761. These are scenario calculations, not achieved scores. |
| 17 | path to 0.20 | **ESTIMATE/conditional:** accepted source/split definition -> completed qualifying PB model -> all frozen gates -> approved production feasibility -> single-variable Stage 1 validation. Only Stage 1 PROCEED permits Stage 2 CPM direction work. No evidence yet supports an achieved or likely >.20; A6 reports major calibration/ceiling/transfer risks. |
| 18 | blockers | Guide definition/cell ledger/licence admissibility; Safe-analog fidelity and no leaderboard calibration; weak Orion KD and shared-library dependence; STATE one-hot unseen target/label-rule conflict and absent GPU/licence decision; final adapter awaits 10/22 data; backup operator due 10/21; m_cap fallback; final watchdog route and >200 GB disk decision. All need named evidence, no silent waiver. |
| 19 | executed heavy jobs | **VERIFIED own-task count 0**. Historical jobs include A1 synthetic smoke/probes, A3 PB extraction, A2 nested selection/cache build, and coordinator's already running sealed decide. These are not runs launched in this evidence task. Full STATE/D/render/prep runs this evidence task: all 0. See historical details below; exact all-track aggregate count UNKNOWN. |
| 20 | Safe changes | **VERIFIED own-task production/code/config/cache/artifact changes = 0.** This task reads Safe text/metadata only and writes two new notes under main-repo report directory. This is not a fresh exhaustive preservation audit of every other actor's changes. |
| 21 | submit count | **VERIFIED own-task submit/upload = 0**; no CLI/API use, token, entry, or message. Historical Safe validation entry is not counted as a new submission. |

## Dataset facts and qualification caveats

Historical A3 table (A3 report SHA below). Median cells and NTC counts are historical build-derived; GWPS NTC is an estimate.

| context | targets | detected / 18,533 | median cells/target | NTC cells | median self-LFC | A3 KD criterion |
|---|---:|---:|---:|---:|---:|---|
| K562_essential | 2,057 | 7,795 | 121 | 10,691 | −2.37 | PASS |
| K562_gwps | 9,853 | 7,541 | 183 | 77,484 ESTIMATE | −2.37 | PASS |
| HCT116 | 18,293 | 18,102 | 150 | 165,777 | −0.83 | PASS |
| HEK293T | 18,311 | 18,102 | 200 | 218,838 | −0.60 | weak PASS |
| RPE1 | 2,390 | 8,116 | 72 | 11,485 | −3.11 | PASS |
| Jurkat | 2,393 | 8,125 | 83 | 12,013 | −2.65 | PASS |
| HepG2 | 2,393 | 8,866 | 45 | 4,976 | −2.80 | PASS |
| H1 | 300 | 17,681 | 1,071 | 114,528 pooled, duplicated controls flagged by B | −3.79 | PASS |

**VERIFIED historical report facts:** PB `lfc = log2((CPM_t+1)/(CPM_ntc+1))`; `dcpm`, pooled `ctrl_cpm`, detected mask, cell/depth keys supplied; undetected entries NaN. The 431 unresolved symbols are undetected everywhere. A3 repaired Nadig per-context masks in its new NPZs because upstream parquet records a union mask; production source was not repaired. Four-way essential shared targets are 2,002 with K562_essential (1,689 with all n≥20) or 2,326 with GWPS (1,987 n≥20); **zero are on the current VCC panel**. Panel coverage: HCT116/HEK293T 300 each, GWPS 271, H1 25, essential/RPE1/Jurkat/HepG2 0.

**VERIFIED local discrepancy:** A3's 10/17 report left H1 licence unverified; Track B's 10/18 report states its A3 audit found official CC0 1.0. This specialist did not inspect that underlying licence receipt; treat the later claim as an attributed report, not a new legal determination. Nadig raw-specific licence remains UNKNOWN. Replogle CC BY 4 and human-approved Orion CC BY-NC-SA are historical source-audit statements.

## Selection evidence, not test results

Fresh SHA of `selection_frozen.json`: **ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4**. JSON created_utc 2026-10-19T05:09:58Z.

| outer fold | selected inner family | inner median centered cosine | inner median MSE proxy |
|---|---|---:|---:|
| F1 | tensor | 0.05812225140847607 | 0.993607779383463 |
| F2 | ridge_stack | 0.1605278310156038 | 0.9518157901807358 |
| F3 | ridge_stack | 0.16043597010753918 | 0.9527929836087956 |
| F4 | tensor | 0.04919715422708697 | 0.9977599636550274 |

**VERIFIED documentary sequence in DESIGN phase-2 supplement:** split frozen 10/19 07:46:07 JST; grid_v1a written 07:57:40; cache-only computation began 08:02; first inner real-data metric ~08:21 (log closed 08:21:53). Reason documented: add training-label `kd_gate` {None,−0.5}, masked availability/projection, compressed-NPZ memory handling, and replace outer-VAL model selection with nested inner selection. This specialist did not reconstruct independent original timestamps or prove absence of every earlier metric. Grid SHA freshly checked: **63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576**.

## Gates and production integration facts

**VERIFIED frozen protocol:** centered cosine delta≥+.15, strong-quartile≥+.20, top100 sign≥+.05, MSE proxy relative reduction≥20%, same-target retrieval delta≥0, PDS-like delta≥−.01, each in at least three of four folds; finite raw predictions, axis/mask exact, leakage total zero in every fold. Each gate and all-gates-joint count differ and must both be reported. Guide absence is NOT_CHECKED. `zero` metric defaults (MSE 1/PDS-like .5) are analytic protocol properties, not measured per-fold results.

**VERIFIED historical A5 mechanism:** PB replacement enters `nb50` via `D_pb_render.npy`. Calibrated m targets centered energy B/claim≈.95; a PB challenger primarily changes direction/energy distribution. Safe m D/E/F 1.5354/1.5910/1.6597; F has ~2.43% m headroom or ~4.69% B-energy headroom under A5 assumptions. Emitter projection error >.03 raises an error. R-E versus R-N, production refit policy, read-only SHA-pinned reuse route, disk and watchdog remain human decisions; no choices were adopted by this note.

**ESTIMATE historical costs:** A5 strict full challenger path 7.5–10 h, optional explicitly approved SHA-pinned copy path 2–2.5 h, disk 15–20 GB. A5's historical production stages used 18–24 GiB; these costs describe earlier production work, not permission to rerun under the current 6 GiB boundary.

**VERIFIED historical A6 conclusions:** forecast gate unattainability is a red-team judgment and cannot substitute for measured FAIL. Proxy-to-leaderboard calibration is absent; 13 Safe fidelity gaps and shared libraries may inflate local gains; only ~two independent source families; STATE one-hot labels conflict with test-target exclusion. Advice was no sprint heavy work after 10/21 12:00 JST; user decisions retain precedence.

## Historical heavy work, separate from this task

- A1 synthetic smoke/probes used 6G/2G scopes according to its audit. Tiny smoke up to .78 GiB; tutorial-size probe 5.38/5.69 GiB. No real full STATE training in cited audit. Historical install: 587 MB download, 2.2 GB venv, sandbox ~2.6 GB; no pretrained weights.
- A3 report records streaming parquet extraction under an earlier allowed `MemoryMax=10G` exception, peak RSS ~4.9 GB. This exception is historical and is not applied to any new task; current user requires 6G/2G for >1GB jobs.
- A2 historical work includes reproducible ZIP_STORED temporary cache, 12-task nested selection, and root-observed already running `best` decision. No specialist rerun or monitoring loop.
- No new heavy job, fit, test, installation, download, D build, render, prep, submit, commit/tag/push, or Safe mutation was performed by this specialist. Whole-track historical exact launch counts are UNKNOWN; do not report invented aggregate counts.

## Source locations and fresh text hashes

Track A base: `/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/`.
Track B base: `/home/user/vcc/worktrees/020-sprint-round2/reports/multi_agent_scoreup/round_02_020_sprint/`.
Track B files inspected: own AGENTS.md, relevant evidence_pack/USER_HANDOFF.txt excerpts (initial combined output was truncated, then completion-list/stop/workflow sections were extracted), full STOP_RECORD.json and ROUND2_REPORT.md. No current-turn reports of other agents were read.

Fresh SHA-256 at 2026-10-19 05:18:11 UTC:

```text
ff3d7e048073a53d3764ec1cee58486c60a0aba4482eb2d4c8043370d8b7ea64 hardware_preflight.md
0d8fb50d801b59134715cfe66aaf7f20eb8c2a59c461791f19b97e770cb3f5f1 A1_state/STATE_AUDIT.md
6adf9c80d956973384a6eeaa83da9d95caf5e5918beb41cccf8a02a3a327fe5f A3_data/DATA_REPORT.md
271805c54532897c9e956369cc551349ba98875d6cfc080525ebc8ec2e923c51 A4_sealed/PROTOCOL.md
22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60 A4_sealed/split_manifest.json
504596eda45c3d873c3a7d7fbb8f6c9bd12b80af06596afab390d4255cfe8a47 A2_linear/DESIGN.md
63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576 A2_linear/grid_v1a.json
ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4 A2_linear/selection_frozen.json
9dc981a1f9ee307c928812747713d4702cb253986725766cfea06b38d6656fea A5_integration/INTEGRATION_PLAN.md
56dec3104a8c17f7bdc39900a03553d709b3de30768fbe2763caee12b2def7ee A6_redteam/RED_TEAM.md
```

Work record: `ROUND2_EVIDENCE_WORKLOG.md` alongside this file.
