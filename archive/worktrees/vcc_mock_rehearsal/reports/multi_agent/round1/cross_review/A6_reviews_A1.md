# A6 reviews A1 (Provenance & Access Auditor) — Round 1 cross-review

Reviewer: A6 (historical-evidence analyst). Date 2026-10-17 JST. Read-only.

- I read `agent_outputs/A1_provenance_auditor.md` in full.
- I checked its evidence in `agent_outputs/A1_fetched/` with plain text tools and `python3 -I`. I also read the
  project Orion parquet with the venv python `-I`, read-only.
- I did no downloads, used no web and ran no git.
- `sha256sum -c A1_fetched/SHA256SUMS.txt` gives all 21 files **OK**. The one "improperly formatted" line is the
  trailing timestamp. So the fetched evidence is what A1 hashed.

Labels: **PASS** = I reproduced it from the cited file; **FAIL** = I could not reproduce it, or the file
contradicts it; **UNCHECKABLE** = needs web, data, or evidence that was not saved.

---

## 1. Spot-checks of A1's VERIFIED claims (12 checked)

| # | A1 claim | my check | result |
|---|---|---|---|
| S1 | F10/E5: `mde.json` holds 1,655 "strong" perts; **55/300** validation targets are in it; `n` median 14, min 2; panel median 17 | `python3 -I` over `gh_docs_data_mde.json`: 1,655 unique genes; overlap with `vcc_2026_controls/pert_counts.csv` is **55**; `n` median 14, min 2, max 2,463; panel-55 median 17. `gh_docs_index.html` itself says "2D embedding of the **1,655 strong perturbations**", which is better support for the label than A1's count match, and A1 did not cite it. | **PASS** (it agrees with the Coordinator's own check) |
| S2 | F8/E4: viewer values = `zscore_filt_log1p.parquet` → `int8 = clip(round(z/0.04), −127, 127)`, NTC excluded, range ±5.08 | `gh_..._build_panel_all_perts.py` l.23-25, 41-42, 50: exactly that. 127 × 0.04 = 5.08. The `build_perts_topk.py` docstring says "mean NTC z". | **PASS** for code-level semantics. *Still open:* how the parquet was built (which cells, per-batch or global z). A1 lists this as U-A3. |
| S3 | F4: manifest coverage **282/300**, with the same 18 genes missing | `raw_metadata/github_gene_ids.txt` vs `pert_counts.csv` by symbol: 282 covered; missing CHKB, DTNBP1, EPHB2, IFNGR2, IL10RB, LENG1, MTM1, PBLD, PSMB9, RSRC1, SNRK, STK3, TBC1D19, TBCK, TESK2, TRIP4, TTBK2, ZC2HC1A | **PASS** (symbol route; I did not redo routes b and c) |
| S4 | F6: 11,693 rows = 11,691 ENSG + 2 control rows | Same file: 11,693 rows, 2 columns; the non-ENSG rows are `Non-Targeting` and `NTC` | **PASS** |
| S5 | F19: "figshare no longer returns a WAF challenge" (302 to a presigned S3 URL with `X-Amz-Expires=10`, no `x-amzn-waf-action`) | **No probe output (headers or log) was saved** in `A1_fetched/`, and I may not repeat the probe (no web). | **UNCHECKABLE.** Not reproducible from the evidence pack. |
| S6 | F12: median >5,000 UMI/cell; 478 NTC sgRNAs; GRCh38-2024-A; exactly 1 sgRNA per cell; 88 % >100 cells; 81 % >30 % KD; chromatin pilot >20,000 UMI/cell | All found in `biorxiv_v2_source.xml` (tags stripped). | **PASS** (as author statements) |
| S7 | F13: filter keeps cells more deviant than 75 % of core NTC cells, then ≥25 cells | Found verbatim. | **PASS** (see caveat R2 below) |
| S8 | F15/F16: no journal version; preprint licence CC BY-NC-ND | `biorxiv_api_details.json` v1/v2: `license: cc_by_nc_nd`, `published: NA`. `biorxiv_api_pubs.json`: "no articles found". Crossref `relation: {}`. | **PASS** |
| S9 | F18: viewer gene axis is positionally identical to Orion `gene_metadata.parquet` (38,584/38,606 exact); all 12,962 ENSG-named viewer genes are Orion IDs | Read-only check: 38,584/38,606 positional `gene_name` matches; 12,962/12,962 ENSG names found in `ensembl_id` | **PASS** |
| S10 | F20/F21: 0-byte `data/raw/KOLF/KOLF_data.h5ad` (09-16 16:06); `wget-log` shows a 400 on file 64650852 (strong); KOLF absent from `datasets.yaml` and `cell_lines.yaml` | `ls`: 0 B, 2026-09-16 16:06. The log, read with signatures redacted, shows `/64650852/KOLF_Strong_Perturbations.h5ad` → `400 Bad Request`. A grep of both registries finds no "kolf". | **PASS** |
| S11 | F24: estimates dmat_cpm 9,596 s, dmat_pb 11,075 s, render 3,680 s; peak RAM 20 / 61 GiB | `configs/production.yaml` l.56-62 | **PASS** |
| S12 | F26: CD4T parked, "sign accuracy flat to down in all 4 cells" | `reports/marson_source_sweep.csv` `sign_acc_all`: Jurkat 0.5752 → 0.5709 / 0.5697; RPE1 0.5519 → 0.5521 / 0.5505. That is 3 down, 1 flat. | **PASS** |
| S13 | E2: `raw_metadata/` totals 1,027,539 B | The sum of file sizes is **1,028,225 B** today. The "≈1.0 MB" conclusion holds; the exact byte count does not reproduce (686 B gap). | **Minor FAIL** on the exact number; no consequence |

Net: 11 PASS, 1 UNCHECKABLE (S5, the access claim), 1 minor FAIL (S13).

---

## 2. Errors, overclaims, unsupported numbers, missing vetoes and caveats

### Overclaims

**R1. The access-state heading is stronger than its evidence (F19, E8, §9 Q1).**
- "Access state has changed since 2026-09-16" rests on one probe whose output was not saved.
- The S3 leg returned 403, which A1 itself calls inconclusive.
- The 302 target is a presigned URL with `X-Amz-Expires=10`. That is the same 10-second-expiry mechanism that
  defeated the 09-16 attempt (memory `kolf2-1j-blocked-access`).
- A1 correctly calls the audit's WAF statement stale. "Changed" should still be downgraded to "not reproduced
  in one unsaved probe; the S3 GET is untested".
- **My own report (A6 §4) repeats "blocked by WAF from this machine". That is also the dated 09-16
  observation, and I accept the correction to "status uncertain".**

**R2. The "strong" definition in the preprint does not match the released 1,655 set. A1 under-reports this.**
- A1's F13 says "Strong means ≥10–25 DEGs". It flags only `n` min = 2 (U-A4).
- My recount shows the mismatch is large: **680 of 1,655 (41 %) have `n` < 10, and 1,063 (64 %) have `n` < 25.**
- The preprint itself (v2, 2024-11-04) reports **1,332** strong perturbations ("perturbations with at least 10
  DEGs") for the genome-scale screen, not 1,655. The ≥25-DEG rule applies to the pilot figures.
- Consequence: the preprint's methods are not shown to describe the 2026 release (figshare, 1,655). This
  affects the response-based cell filtering (F13), the DEG definition and possibly the depth.
- Every "the released file is probably filtered/strong-by-≥10-DEGs" inference is therefore UNVERIFIED. A1's
  selection-bias veto (§5 A-6) is the right response; its premise is just weaker than stated.

**R3. "Drop the 46.7 GB strong file as a path" (§8 A) is stated unconditionally.**
- The 55/300 overlap is for the *validation* panel. A1's own U-A7 says D/E/F coverage is unknown until 10/22.
- The recommendation should read: conditional on the 10/22 three-list join.
- The direction is right: 1,655/11,691 ≈ 14 % of targets are "strong" (my arithmetic). Even so, the cutoff
  should not be pre-decided.

**R4. "Most panel targets are weak in KOLF" (§6 A (b)) is an inference, not a measurement.**
- Absence from the strong list can also mean <25 cells, failed KD or failed deviance filters, not only a weak
  response. Label it ESTIMATE.
- Historically the inference is plausible: LOCO sign accuracy is near chance in the weak-effect quartiles
  Q1–Q3 (0.48–0.60; `reports/loco_benchmark.md`). So a non-strong KOLF target would mostly add noise to the
  vote.

**R5. F23 "requires pooled counts" is partly overstated.**
- The project has already wired a **DE-result-based** source: CD4 log2FC + SE in LOCO and in the houji-cha
  build (`self_best_checksums.md` ~l.2615-2622, 1412-1450). K562 enters as a mean reconstruction.
- A summary-statistics route is therefore not unprecedented.
- A1's real point stands: viewer z-scores have **no NTC mean or SD**, so they cannot be turned into CPM
  log2FC amplitudes.

**R6. F25 under-reads the LOCO evidence for a pluripotent source.**
- +H1 barely moves K562/HCT116/HEK293T, but those held-out lines are not pluripotent.
- In the same LOCO, **+CD4 gave the clearest gain of any source on held-out H1**: cos 0.0694 → 0.0755,
  sign_acc 0.525 → 0.5475. A lineage-adjacent source can matter for a matched held-out line.
- The right analogue for KOLF is "does it help an H1-like held-out context", and that depends on the D/E/F
  cell types (unknown).
- It does not change the verdict, but "≤0.0015" should not be read as an upper bound for KOLF.

### Missing caveat

**R7. A sign-bias caveat at ~5k UMI.**
- The preprint states: "we did notice a **bias towards detecting downregulated genes at read depths of ∼5000
  UMIs**, likely due to dropout".
- For our direction metrics (REACH, FID, sign vote), that is a systematic sign-bias risk.
- A1 records the depth (E6) but not this author-reported directional bias.

### Missing hard vetoes (historical failure modes A1 does not list)

**R8. Evaluation-quality vetoes for A.**
- A local **PDS-only** gain with NMAE flat or worse is not evidence (CD4 09-11 pattern).
- A local PDS drop on either harness line means reject (CD4 RPE1 −0.0256 preceded houji-cha's LB −0.0072).
- Harness or LOCO gains driven by panel-coverage differences are invalid (the 6-source artefact).
- LOCO c_agg or render-free evidence alone is insufficient (0/2 against the LB).

**R9. A single-variable veto.** KOLF must not ship bundled with a B-style weight change (sukiyaki precedent;
standing rule).

**R10. Final-score visibility.** If D/E/F scores are not visible before the deadline (conflict between
`docs/chatgpt_consult_2026-10-13.md` and `docs/production_schedule.md`, my A6 U9), A cannot be validated on
D/E/F at all. A1's schedule veto should name this.

**R11. The LB-level CD4 precedent is missing.**
- A1's §6 cites CD4 only as "parked, sign accuracy flat/down".
- The strongest prior is the **real-LB loss of houji-cha (−0.0072, PDS −0.0194)**. Its build may have been
  confounded (consult doc §6).

### Process notes for the Coordinator

**R12.**
- A1's network probes (GET without redirect, HEAD-follow to S3) transferred no data bytes by its account.
  They are still beyond "metadata only", and nothing was saved for audit.
- A1 also stored a CC BY-NC-ND full-text XML inside the worktree. A1 itself flags this in Q8.

---

## 3. Agreement with A1's verdicts, and conflicts with my A6 report

| cand | A1 verdict | A6 verdict | agreement | note |
|---|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT (= ceiling, scoped down; only the 10/22 three-list join remains) | GO_METADATA_ONLY_PREFLIGHT + 9 vetoes | **Agree.** | Historical support: the one source-addition success (K562-GWPS) had large gains on PDS **and** NMAE on both lines and 271/300 coverage. The most recent attempt (CD4) lost on the LB. A1's 55/300 strong overlap further lowers A's expected magnitude, which is consistent with, and strengthens, my "prior 0.3–0.5, magnitude unknown". I would add R8–R10 to A1's veto list. |
| B | HOLD (= ceiling) | HOLD | **Agree.** | Same chain: B has nothing new to weight until a source qualifies. History adds that per-target reliability weighting has 0 clean LB wins (potato gratin −0.0013). |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY (= ceiling; "outside my focus") | **POST_FINAL** (stricter) | **Partial disagreement, low stakes.** | A1 gives no evidence on C. My stricter call rests on history: the control-derived per-context gain is already in the baseline (m_policy B/claim 0.95, +0.0010 when introduced); the per-target/per-context gains were flat or negative (komugiko −0.0052, ara-jiru −0.0004); learned transfer maps failed locally 3 of 3. The Coordinator should take the stricter of the two unless another analyst brings evidence for C. |

Conflicts with my own report:

1. **WAF status (R1).** My §4 states KOLF is "blocked by WAF from this machine". That is the 09-16
   observation. A1's unsaved probe suggests it may be stale. Treat my statement as dated; this does not change
   my verdicts.
2. **No numeric conflicts.**
   - 282/300 coverage, the file sizes (46.72 / 189.39 GB) and CC BY 4.0 match.
   - A1's GiB/GB correction of the older notes also applies to memory text I quoted only indirectly (I used
     the audit's decimal-GB figures).
3. **New fact my report lacked:** the 55/300 strong-list overlap. It moves A's expected value down. My A
   verdict is unchanged because it was already at the ceiling.

---

## 4. Items the Coordinator must resolve or ask the human

1. **Access re-test (A1 Q1).** F19 cannot be audited because no probe output was saved. If access matters,
   approve one recorded probe that saves headers only, or have the human retry in a browser. Until then,
   record access as "uncertain", not "changed" and not "blocked".
2. **Which strong definition the released data uses (R2).** Preprint: 1,332 at ≥10 DEGs. Release: 1,655,
   41 % with `n` < 10. Either the authors' release notes or notebook, or the file's `.obs`, must settle this
   before any filtered product is used. Until then, preprint methods should not be assumed to describe the
   released files.
3. **Make the 10/22 coverage join a pre-registered stop rule.** Combine A1's Q6 (coverage in manifest, viewer
   and strong; D/E/F cell types) with my historical bar: local gains on both PDS and NMAE on both harness
   lines, on final-panel-coverable targets only. The human sets the thresholds.
4. **Final-score visibility before 11/5 (my A6 U9).** This decides whether A, B or C can be validated at all.
5. **Housekeeping (A1 Q4, Q5, Q8).** What to do with the 0-byte local file; `datasets.yaml` and
   `cell_lines.yaml` entries (with p53 status for R3); and the CC BY-NC-ND XML kept out of any commit.
6. **Verdict for C.** Choose the stricter POST_FINAL (A6) unless contrary evidence arrives.
