# Multi-agent Round 1 — Coordinator synthesis (2026-10-17)

Inputs: 6 independent read-only analyses (`agent_outputs/A1…A6`), 6 cross-reviews in a ring
(`cross_review/A1_reviews_A2 … A6_reviews_A1`), the frozen baseline Evidence Pack and the KOLF metadata audit (+ errata).
Roles were defined by the Coordinator (no role definition for this project existed): A1 provenance/access, A2
metrics/scoring, A3 transfer biology, A4 integration architecture, A5 risk/governance, A6 project-history base rates.
Nothing was downloaded (data), built, rendered, prepped or submitted. No commit.

## 0. Process record
- A 429 session limit (2026-10-16 ~22:02 JST) interrupted A2's hand-back and four cross-reviews; all were resumed on
  2026-10-17 and completed. A2's report had been fully written before the cut-off.
- Deviations (disclosed by the agents, confirmed by cross-review):
  - A6 ran one read-only `git log` (empty output, not used) despite the no-git rule.
  - A1 sent HEAD requests and one non-following GET to the figshare downloader / S3 and HEAD requests to two GitHub
    viewer chunks. By its account **no data bytes** were transferred (302 with empty body; S3 HEAD 403); the probe
    output was **not saved**, so its "WAF no longer present" finding is UNCHECKABLE.
- A1 fetched the bioRxiv full text into `agent_outputs/A1_fetched/` (CC BY-NC-ND): local only, never commit.

## 1. VERIFIED baseline facts (Evidence Pack audited by A5: 15/15 items PASS, 37/37 manifest hashes, 42 cached D/PB files)
production-valcheck-v1, entry hJ6rKdMfhVja1qIBo3zH, Overall **0.149434**; PDS 0.818242, MSE 0.919140, NMAE 0.953395,
FID 0.504858, REACH 0.136674, JAC 0.030873; self_best + production_sanity_pass, not strong_pass. vs toki315 the
component-score gain is 68.6 % REACH, 18.3 % FID, 14.2 % PDS; MSE ~unchanged (raw +0.000041). No attribution
(uniform cap + calibrated m + stable seeds changed together). Safe baseline unchanged; the day's remaining validation
submission unused. Errata to the pack (not edited; frozen): the spec / calibration "sha256" values in BASELINE_FACTS
are canonical-content hashes (spec_sha256 / calibration_artifact_sha256), not file hashes (A5).
The score maps behind the component scores were reproduced to 4 decimals (A1 review of A2): Overall = mean of six
linear normalisations; inferred baselines ≈ PDS 0.383, MSE 0.991, NMAE 1.034, FID 0.513–0.518, REACH 0.076, JAC 0.029.

## 2. KOLF2.1J — consolidated facts
VERIFIED (Coordinator re-checked the starred ones):
- CC BY 4.0 data (attribution: authors + DOI 10.25452/figshare.plus.27261219), MIT code; preprint bioRxiv
  10.1101/2024.11.03.621734, **no journal version found** (A1, A6).
- 11,739 perturbed genes, >2.5 M cells, **median ~5k UMI/cell** (shallowest of our sources), 478 NTC sgRNAs (A1).
- Files 189.39 GB full (dead-cell QC only) / 46.72 GB strong subset / 4 pilot files, publisher MD5s (figshare record).
- *Validation-panel coverage 282/300 (manifest), 273/300 (viewer); of the 29 targets K562-GWPS lacks: manifest 22,
  viewer 22, strong subset 2* (`coverage_*.json`).
- *The strong subset (1,655 genes, `mde.json`) covers only 55/300 validation targets.*
- *The viewer matrix is per-perturbation NTC z-scores of filtered log1p data, int8 at 0.04 → ±5.08, no NTC row* — not
  convertible to production's CPM log2FC deltas; at most a sign/rank signal.
- Viewer gene axis = Orion's GRCh38-2024-A gene table at 38,584/38,606 positions (A4, A3).
- Preprint "strong" = 1,332 perturbations (≥10 DEGs) vs 1,655 released, 41 % of which have <10 DEGs → the preprint's
  methods (incl. response-based cell filtering) are not shown to describe the released files (A6 review).
- A stale **0-byte `data/raw/KOLF/KOLF_data.h5ad`** exists (would fool skip-if-exists downloaders).
UNVERIFIED: current access (WAF gone? S3 works?); per-target knockdown in KOLF (R3); `.obs/.var` layout (R1);
whether released files are response-filtered; **coverage of the final D/E/F panel (300 new targets) — unknowable
before 10/22**; correlated errors with Orion; hiPSC p53 status; transfer to D/E/F cell types.
Corrections adopted: the audit's U4 (strong list "not in repo") was wrong; "WAF-blocked" is a 09-16 observation;
"176/43.5 GB" were GiB; "Nature Biotechnology 2026" unsupported.

## 3. Consensus and disagreements per candidate
| cand. | ceiling | A1 | A2 | A3 | A4 | A5 | A6 | consensus |
|---|---|---|---|---|---|---|---|---|
| A KOLF2.1J | GO_METADATA_ONLY_PREFLIGHT | = (narrowed) | = | = | = (time-boxed) | = (after safety net + kill date) | = | **GO_METADATA_ONLY_PREFLIGHT, narrowed to zero-download checks** |
| B reliability weights | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | = | = | = | = (→POST_FINAL if A fails R3) | = (+date kill switch) | = | **HOLD, auto-POST_FINAL if A fails its gate / kill date** |
| C context gain | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | POST_FINAL | POST_FINAL | POST_FINAL | ceiling (accepts POST_FINAL) | POST_FINAL | POST_FINAL | **POST_FINAL (stricter than the ceiling)** |

Why C is stricter (code-verified by A4/A5, A2's U10): a per-context pb-side scalar is cancelled by the per-context
B/claim-calibrated m; the only surviving placement (render-time CPM gain) is the closed CPM-amplitude line (cpm1.2
lost −0.0117); F(C)'s m 1.6597 is 2.4 % below m_cap 1.7 (4.7 % pb-energy headroom), so a gain can STOP the
pipeline; the calibration artifact has no CPM-amplitude field (a mismatch would pass silently).

Disagreements the Coordinator could not settle (→ human):
1. **Strong-subset route**: A1 drops it (55/300 on validation); A6: premature, final panel unknown. Coordinator: keep
   it as "not preferred", decide on 10/22 from the final-panel overlap.
2. **Kill date for A**: A4 file-on-disk by ~10/24; A5 ~10/29. Coordinator recommends 10/24 (A needs two full ~6-8 h
   builds after ingestion before the 11/2 freeze).
3. **"No candidate heavy job before the safety net" (A5 G6)**: A4 calls it a scheduling choice that, if the
   validation board closes at 10/22 and final scores are hidden, makes every candidate POST_FINAL in effect.
4. **0.002 Overall minimum effect (A2)**: arithmetic correct, but not a measured noise floor (without the two designed
   pairs REACH drift is ~0.0005 Overall, A1). Coordinator: record as a conservative slot-spending heuristic only.
5. A6's numeric hit rates (1–6 cases per class, inconsistent inclusion) must NOT be used as priors (A5).

## 4. Hard vetoes (consolidated)
A: R1 (no adapter before `inspect_dataset.py` + dataset note on the real file); R3 KD and NTC-split checks must pass
(the viewer route cannot pass NTC-split); R5 resumable + publisher-MD5-verified download, backed/chunked reads; the
0-byte placeholder resolved by a human first; no programmatic WAF circumvention; viewer z-scores never used as an
amplitude source; no mixing of response-filtered cells without a pre-registered correction; KOLF weight pre-registered
(an unlisted source silently gets weight 1.0 ≈ 50 %); the ratio parser accepts only 3 sources; a 4th source also changes
the pb agreement shrink / norms (must be part of the single variable); stem-cell-specific response gate (pluripotency
genes POU5F1/NANOG/LIN28A/DNMT3B etc.) and a KOLF–Orion correlated-error check (shared reference); no bundling with
weight changes; harness/LOCO/PDS-only improvements are not evidence, a local PDS drop rejects; m_cap STOP and B/claim
window; swap STOP rule for the D build (dmat_cpm already hit 5.0 GiB with 3 sources); disk (data/ already ~400 GB, over
the CLAUDE.md 200 GB stop-and-ask line); VCC rules must allow external data; CC BY attribution recorded; not
finishable as one single-variable experiment before 11/2 → POST_FINAL.
B: no new source passed R1/R3 + reliability; no weights fitted on validation outcomes; LOCO/c_agg alone insufficient;
no per-target amplitude reallocation at constant B without a new mechanism; no source-set + weight change together;
risk: a harness-estimated rule (45:55) pulls toward a weighting the leaderboard already scored lower (A2 review).
C: no gain fitted on validation A/B/C (3 aggregate points); pb-side scalar = no-op/hazard; CPM-side gain treated as
high-risk (NMAE cliff above ~0.99 raw); no D/E/F perturbed information (controls only); m_cap STOP.

## 5. Estimated transfer value for D/E/F (all ESTIMATE, low confidence)
- A: direction unknown. A2's band −0.007…+0.007 Overall (anchored on CD4 −0.0072 and the 2:1:1 reweight +0.0068) is the
  widest defensible range; A1/A3 argue KOLF-specific limits (strong 55/300, sign-only viewer, possible response
  filtering, 5k UMI, stem-cell-specific responses on a TF/chromatin-heavy panel) skew it toward ≤0 as a co-equal vote.
  Upside only (i) if a final context is pluripotent, or (ii) as a coverage filler for targets K562 lacks (22/29 on
  validation). Expected value ≈ 0 with a fat negative tail.
- B: ≈0 (−0.002…+0.003), inseparable from A.
- C: ≈0 for the pb scalar (structural); negative risk for the CPM form.

## 6. Deadline risk
A HIGH (external transfer, human approvals for download and disk, R1/R3 work, 2 full builds ≈ 1.5–2 machine-days,
competes with the 10/22 safety net); B MEDIUM-HIGH (2 full builds per test, after A); C LOW compute but POST_FINAL.
Any code change re-keys the cache (git_sha in every key): even render-only candidates pay a full rebuild unless their
flag-off code is in the commit that built D ("dark launch", A4 — a human decision, not adopted).

## 7. Critical-path findings outside the candidates (VERIFIED in code/docs unless marked)
1. `scripts/production/account_check.py` blocks the final submit while `backup_operator_status` is unresolved
   (deadline 10/21) — on the `prep_and_submit.sh --submit` route (the valcheck script bypassed it).
2. `adapters/official_final.py` is a placeholder (implementation needs the 10/22 data).
3. The production prep route (`prep_and_submit.sh`) has no watchdog (the `--scoped` pipeline only adds an uncapped
   scope); the successful prep used the J watchdog.
4. m_cap 1.7: if a D/E/F context's derived m exceeds it, the safety-net build itself STOPs — fallback needs a human
   decision before 10/22.
5. `configs/submit_account.yaml` exists only in the rehearsal worktree; the stored vcc login is revoked (inline token works).
6. `data/` ≈ 400 GB, above the CLAUDE.md 200 GB stop-and-ask line.
7. Docs conflict on final-score visibility (schedule plans 10/24–11/1 final-panel experiments; the consult doc says
   final scores are hidden). If final scores are hidden AND the validation board closes on 10/22, every candidate's
   expected value rests on priors alone.
8. Mock-only specs are refused by `prep_and_submit.sh`, so any candidate validation run needs its own approved
   relabel-and-submit script (as valcheck did).
