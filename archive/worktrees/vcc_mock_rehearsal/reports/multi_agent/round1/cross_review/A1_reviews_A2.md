# A1 reviews A2 (Metric & Scoring Analyst) — Round 1 cross-review, 2026-10-17 JST

Reviewer: A1, Data Provenance & Access Auditor. Read-only.

**How the checks were done**
- No downloads, no web access, no git, no edits to existing files.
- The 6 status JSONs on disk were read directly.
- The 8 transcript-only JSONs A2 used were re-extracted from `/home/user/.claude/projects/-home-user-vcc/8866af2e-….jsonl`. I matched on entry_id and kept only objects with the `vcc2026-valA-r4…` anchors; all 8 were found.
- All arithmetic was redone with scripts in the session scratchpad.

Labels: VERIFIED / UNVERIFIED / ESTIMATE, as in the brief.

---

## 1. Spot-checks of A2's VERIFIED claims

| # | A2 claim | my check | result |
|---|---|---|---|
| S1 | **F1 baseline numbers.**<br>• Raw/score values.<br>• vs toki315: ΔOverall +0.000803.<br>• REACH share 68.55 %.<br>• MSE raw +0.000041. | `evidence_pack/.../result/leaderboard_status_raw.json` and `/home/user/vcc/reports/tokis315_status_raw.json`:<br>• ΔOverall = 0.149434 − 0.148632 = +0.000802.<br>• Summed component gain is 0.004816, of which REACH is +0.003302, i.e. 68.6 %.<br>• MSE raw +0.000041.<br>• REACH raw +0.002774. | **PASS** |
| S2 | **F2 / F5.**<br>• Overall is the unweighted mean of the 6 scores.<br>• PDS raw is an integer over 269,100. | All 14 entries: \|avg − mean\| ≤ 6e-17, and pds × 269100 is an integer. | **PASS** |
| S3 | **F4.** 伊賀 and the baseline have identical PDS raw (220189/269100) but different `score_pds`, so normalization happens per context. | `igano_tennensui_status_raw.json`: 0.705489 vs 0.705545 at identical raw. | **PASS** |
| S4 | **F6 inferred component-score maps.** Slopes, leave-one-out ranges, zero points, residuals. | Refit on the same 14 entries (MSE on the 10 with raw < 0.98). Reproduced to 4 decimals: PDS β 2.2132, MSE −1.0528, NMAE −1.8827, FID 3.3490, REACH 1.1299, JAC 2.7913, and the same RMS/max residuals (e.g. FID 2.7e-5 / 4.9e-5). | **PASS (arithmetic)** |
| S5 | **F6 cross-check.** The FID zero point is ≈ the mean per-context FID baseline. | My refit gives 0.5127 vs A2's 0.5128 (rounding). I did not re-read `competition.py` L329. | PASS (fit); source line not rechecked |
| S6 | **F8 "~0.002 Overall detectability floor / REACH drift".** REACH RMS 0.0055 and max 0.0108 across 9 "pb-only" pairs. | The arithmetic reproduces: RMS 0.00548, max 0.01078. **The interpretation does not hold up** (see E1). The two largest moves come from *large designed* pb redesigns:<br>• katsudon→yakisoba: pb amplitude 0.3→0.2, MSE raw −0.122.<br>• yakisoba→initial d: common-response subtraction, PDS +0.0034.<br>Without these two, REACH RMS is **0.00244 raw ≈ 0.00046 Overall** (max 0.0041 ≈ 0.00077 Overall). | **PASS on arithmetic; FAIL as a "drift/noise floor"** |
| S7 | **F9 m_cap margin.** B(m=1) may drop by 18.4 / 12.4 / **4.7 %** before m > 1.7. | `BASELINE_FACTS.yaml` derived_m 1.53543 / 1.59103 / 1.65967, and `m_policy.py` L85-96 (`m = cal_m·sqrt(0.95/ratio)`, STOP above m_cap). (m/1.7)² = 0.8157 / 0.8759 / 0.9532. | **PASS.** Caveat: these m come from the mock D/E/F, i.e. validation controls relabelled; the real D/E/F margins are unknown. |
| S8 | **F10 exact pairs.** | Matches the JSONs:<br>• station hotel −0.0303, PDS −0.0264, FID −0.0445, REACH +0.0543.<br>• houji-cha −0.0072, PDS −0.0194, MSE +0.0076.<br>• キムライプ MSE +0.0032, REACH +0.0027.<br>• masamichi → tempura: 0.1217 − 0.11493 = +0.0068 (`self_best_checksums.md` L644-645).<br>**One error:** ara-jiru MSE raw is **+0.0059** (0.925027 − 0.919099), not +0.0061. The ledger commit says +0.0059 too. | **PASS, with a minor error** |
| S9 | **F7 marginal table** vs the consult doc. | `chatgpt_consult_2026-10-13.md` L134-143: 0.0055 / 0.0046 / 0.0037 / 0.0027 / 0.0019 / 0.0019, as A2 says. | **PASS** |
| S10 | **§6.3 A.** "Orion already covers 300/300; KOLF … mostly matters for the 29 targets K562 does not cover." | Orion pseudobulk targets: HCT116 300/300 and HEK293T 300/300. K562-GWPS bulk delta: 271/300, 29 missing. Of those 29, KOLF covers **22** by manifest, **22** by viewer, and **2** by the strong subset (`mde.json`). | **PASS**, but A2 never quantified it (see E4) |
| S11 | **U8.** "LOCO numbers UNVERIFIED as evidence: a pseudocount bug was later found (ledger L2707)." | `self_best_checksums.md` L2562-2585 says the bug was **found and fixed mid-run**, and the reported numbers are "**Results, post-fix**". `loco_benchmark.md` (mtime 20:23) is newer than `loco_benchmark.py` (19:46). L2707 asks whether the *same bug class* affects production; it says nothing about the LOCO numbers. | **FAIL.** The claim is misleading. The LOCO numbers are post-fix. A valid caveat remains, but it is a different one (see §3, conflict 2). |

---

## 2. Errors, overclaims, unsupported numbers, missing vetoes and caveats

**E1. The "~0.002 Overall detectability floor" is overclaimed as drift.**
- The floor comes from max |ΔREACH| = 0.0108 across pairs that A2 itself describes as having *designed* pb changes. Some of those changes were large:
  - pb amplitude (MSE −0.122)
  - common-response subtraction
  - a new CD4 source (PDS −0.019)
- Those REACH moves are deterministic side effects of the designed change, mixed with any seed noise. Seeds were not "stable keyed" before the baseline (`BASELINE_FACTS.yaml` L66). They are not a measurement of noise.
- Two of the "drift" pairs move REACH in the same direction (キムライプ +0.0027, ara-jiru +0.0041). That is systematic, not zero-mean.
- Without the two large redesigns, the REACH variation is about 0.0024 raw ≈ **0.0005 Overall**.
- So 0.002 Overall is a defensible *conservative heuristic* for "worth a slot". It should be labelled ESTIMATE (side-effect bound), not treated as a measured noise floor, and not as the basis of a hard veto.
- A2 already concedes that PDS and MSE noise is unmeasured (U6).

**E2. KOLF facts are stale or incomplete.** A2's F12, §4 and Q4 inherit the audit's errors:
- **"Figshare is blocked by WAF from this host."**
  - My probe on 2026-10-16 (A1 F19) got an ordinary HTTP 302 to presigned S3 (`X-Amz-Expires=10`) with no `x-amzn-waf-action`.
  - So the claim is stale. Whether the S3 GET then succeeds is untested.
- **"Viewer value semantics unknown (audit U3)."**
  - Resolved at code level (A1 F8). The values are per-perturbation **mean NTC z-scores of log1p data**, int8 at 0.04, clipped to ±5.08, with **no NTC row** (`build_panel_all_perts.py` L22-50, `build_perts_topk.py` L5-8).
  - They are **not log2FC**, so they cannot be used directly as a CPM-delta source.
- **"Fetch the 392.5 MB viewer matrix" (Q4).**
  - Unnecessary. GitHub raw serves `accept-ranges: bytes` (VERIFIED by HEAD).
  - The rows needed are the 273 validation-panel targets plus the 275 H1 targets in the viewer: **≤ 548 rows × 38,606 B ≈ 21 MB** (ESTIMATE, upper bound; arithmetic).

**E3. The A band (−0.007 to +0.007) and its upside tail ignore KOLF-specific properties.** All of the following are VERIFIED in A1 F10, F12, F13 and F8:
- The 46.7 GB strong subset covers only **55/300** of the validation panel.
- The **preprint pipeline filters cells by response**: it keeps sgRNAs with ≥30 % KD and only cells more deviant than 75 % of core NTCs. Any filtered product (the strong file, and possibly the viewer z) is likely **effect-inflated**.
- Depth is about **5k UMI/cell**, the shallowest of any source.
- The cheap route (viewer) gives **sign only**.

These matter for A2's own mechanism chain:
- **MSE alignment** needs amplitude-correct pb deltas from unfiltered counts. Only the **189 GB** full file gives those.
- **An inflated-amplitude source would steer the magnitude-weighted vote** (A2's own F11 / ledger L2707: `combine_vote` is magnitude-weighted). That is a risk A2 does not list.

The band is assembled from two non-analogous moves: the CD4 pb-only simplified build (−0.0072) and a *re-weighting* of existing sources (+0.0068). It should be framed as "unknown, |Δ| plausibly up to ~0.007". It is not a symmetric band, and its upside depends on the full-file route.

**E4. The coverage statement is unquantified.** KOLF can only add a third vote for **22 of the 29** K562-missing targets (S10); the strong file covers 2. For the other 271 targets it would be a fourth vote, and its influence is set by the weight scheme (B).

**E5. Missing hard vetoes for A.** These are from the data and provenance side; A2's veto 6 lists only R1, R3, disk and licence.
- **(a) Representation:** no amplitude use of the viewer z-matrix.
- **(b) Selection bias:** no mixing of a response-filtered product with unfiltered sources without a pre-registered correction.
- **(c) R3:** the NTC-split check is **impossible** on the viewer route (no NTC row).
- **(d) R5:** the stale **0-byte** `data/raw/KOLF/KOLF_data.h5ad` must be cleared, and downloads must be MD5-verified against the publisher.
- **(e) Rules:** the VCC 2026 rules on external data are unverified.
- **(f) Licence:** the preprint text is **CC BY-NC-ND** (the data are CC BY 4.0). Attribution duties apply to the data.

**E6. The m_cap veto (A2 veto 3) is especially likely to bite for A (ESTIMATE).**
- Adding a fourth source that agrees poorly with the others lowers pb energy under the vote agreement shrink (0.5, `configs/production.yaml`). Cross-line agreement is about 0 (LOCO cosine 0.015–0.05; F11).
- A lower pb energy pushes the derived m up, and context F(C) has only 4.7 % headroom.
- A2 states the veto generically; it should be flagged as a *primary* risk for A.

**E7. Minor.**
- ara-jiru ΔMSE is +0.0059, not +0.0061 (S8).
- The U8 wording (S11).
- §7 omits **download time**. The project's measured *upload* rate was 5.6 MiB/s (`self_best_checksums.md` L642). If download ran at a similar rate (assumption, unmeasured), it would take **≈2.2 h for 46.7 GB** and **≈9.0 h for 189 GB** (ESTIMATE). That comes on top of A2's ~8 h per test.

---

## 3. Agreement with A2's verdicts, and conflicts with my report

| cand. | A2 verdict | A1 position | comment |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT (= ceiling) | **Agree on the verdict; disagree on part of the rationale.** | A2's reason, "adds information toward the largest headroom (MSE alignment, FID/REACH sign)", holds only for the **189 GB full file**. The strong file serves 55/300 and is filtered. The viewer is sign-only z with no NTC. A2's estimate does not account for strong-subset coverage, z-vs-log2FC, response filtering or the ~5k depth (E3). A2's proposed reliability preflight (H1 vs KOLF agreement, Q4) is **feasible and useful**: H1's 300 targets are 294/300 in the KOLF manifest, 275 in the viewer and 91 in the strong set (VERIFIED). It must use a **scale-free metric** (sign agreement or rank), because z is per-gene SD-scaled, and it fetches only the ~21 MB of needed rows. It needs human approval. |
| B | HOLD (= ceiling) | **Agree.** | No source has passed R1/R3. From the provenance side, KOLF's `mde.json` holds per-target n_DEGs and energy distance, a possible *source-internal* reliability signal. It exists only for 1,655 strong perts (55 panel). |
| C | **POST_FINAL (stricter)** | **No objection.** | C needs no external data and carries no provenance risk. A stricter verdict is allowed. I kept the ceiling in my report because C is outside my focus. I would accept A2's stricter call; its U10 desk check is a cheap read-only follow-up. |

**Conflicts with my report (`A1_provenance_auditor.md`) and how to resolve them**

1. **WAF status.** A2 says blocked; I found no WAF challenge on 2026-10-16. **Resolve in favour of A1 F19.** That probe is more recent; the "blocked" claim dates from 2026-09-16. The S3 leg is still untested.
2. **LOCO evidence.**
   - A2 says the numbers are UNVERIFIED because of the bug; I cited them as VERIFIED (A1 F25).
   - Resolution: the numbers are **post-fix and valid as recorded** (S11). A2's U8 is wrong on that point.
   - But I accept a different caveat to my own F25. The ledger notes that **"H1's 300-target coverage barely registers against the others' 18K+"** (`self_best_checksums.md` ~L2590). So +H1's ≤0.0015 cosine change is a **weak analog** for an ~11.7K-target KOLF source.
   - Both reports should treat LOCO as a low-weight prior.
3. **Viewer route.** A2: 392.5 MB, semantics unknown. A1: ~10.5–21 MB via Range, NTC z-scores. **Resolve in favour of A1 F8** (code-level evidence).
4. **Verdict A.** Same label in both reports. I additionally recommend dropping the 46.7 GB strong file as a path. A2 does not address this.

---

## 4. Items for the Coordinator to resolve or ask the human

1. **Adopt corrected KOLF facts** in any synthesis:
   - access is not WAF-blocked as of 10/16 (S3 untested)
   - the viewer holds NTC z-scores with no NTC row
   - the strong subset covers 55/300
   - cells are response-filtered
   - depth is ~5k UMI
   Then **retire A2's F12 and Q4 wording**.
2. **Detectability threshold.** If the 0.002 Overall rule from A2 is adopted, record it as a **conservative heuristic (ESTIMATE)**, not a measured noise floor. Ask the human whether to adopt it, knowing that variation excluding large redesigns is about 0.0005 Overall.
3. **Route choice for A after 10/22.** Present three routes as one human decision:
   - (a) the full 189 GB file: the only amplitude-capable, unfiltered route; ~9 h download ESTIMATE; disk gate
   - (b) an approved ~21 MB Range fetch of viewer rows, for the H1 sign-agreement preflight and the R3 KD look
   - (c) none
   The strong file should not be offered.
4. **m_cap risk for any source addition.** Ask whether m_cap = 1.7 stays fixed for D/E/F (A2 Q6). Any fourth source would probably lower pb energy (E6).
5. **Minor ledger correction** for synthesis tables: ara-jiru ΔMSE is +0.0059.
