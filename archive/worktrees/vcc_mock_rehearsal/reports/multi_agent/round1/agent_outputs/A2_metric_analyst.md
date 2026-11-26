# A2 — Metric & Scoring Analyst (Multi-agent Round 1, 2026-10-16)

Read-only and independent. I did not read the other analysts' outputs. I wrote only this file (scratch scripts live
in the session scratchpad and are not deliverables). I did no downloads, builds, renders, submissions or git operations.

Labels: **VERIFIED** = checked against a saved file or code (path given). **UNVERIFIED** = stated somewhere but not
checked by me, or not checkable now. **ESTIMATE** = my own inference or arithmetic on top of VERIFIED inputs,
with the assumptions stated.

---

## 1. Scope and method

**What I read**
- Brief: `reports/multi_agent/round1/ROUND1_BRIEF.md` (all of it).
- Frozen baseline: `evidence_pack/production-valcheck-v1/{BASELINE_FACTS.yaml, README.md, result/leaderboard_status_raw.json, result/production_valcheck_v1_result.md}`.
- Status JSONs on disk: `/home/user/vcc/reports/{tokis315,kimuraipu,arajiru,kaiun,igano_tennensui}_status_raw.json`,
  `/home/user/vcc/logs/vcc_status_pbamp0.2_wait.log` (the yakisoba JSON).
- Eight more verbatim `vcc status --json` objects, all with anchors `vcc2026-valA-r4+valB-r4+valC-r4`, recovered
  from the coordinator session transcript `/home/user/.claude/projects/-home-user-vcc/8866af2e-da7b-4b36-b4a0-758ca769d0f9.jsonl`:
  - katsudon `Lkvjvy1PLaFYM12ZsjNM`
  - yakisoba `aFpAA6bUgHaOTegLAvKD` (identical to the log file)
  - station hotel `aYbckEE3jAf29dMyrZ03`
  - initial d `dMmFXQezW5fMvoDovCxr`
  - oshiri `JBP6hDlsvS1FUbVhghLy`
  - mugi-cha `XDORMA5J8jckjs99lrxY`
  - houji-cha `5toJOoAR5cP3C2cGZokl`
  - socho `cucQTk1tarUbNmoSUt5V`

  Their raw values match the ledger tables (for example `self_best_checksums.md` L962-970, L1105). That gives **14 unique exact (raw, score) entries**.
- Ledgers:
  - `/home/user/vcc/reports/submissions_since_1005.md` (all of it)
  - `/home/user/vcc/reports/self_best_checksums.md` (grepped: L595-726, L727-900, L955-975, L1095-1112, L1622-1660, L2120-2135, L2707-2790)
  - `/home/user/vcc/reports/instructions_log.md` (L10-36, L273-330)
  - `/home/user/vcc/reports/v6_leaderboard_result.md`
  - `/home/user/vcc/reports/loco_benchmark.md`
- Docs:
  - `/home/user/vcc/docs/chatgpt_consult_2026-10-13.md` §1-§10 (L55-355)
  - `/home/user/vcc/docs/current_base_recipe.md` (L1-80)
- Memory notes in `/home/user/.claude/projects/-home-user-vcc/memory/`:
  - dual-moment-emitter
  - pseudobulk-amplitude-confirmed-working
  - cpm-amplitude-nmae-reach-tradeoff
  - moment-amplitude-search-concluded
  - reach-ordering-dead-end
  - reach-budget-sweep-rejected
  - npred-harness-vs-production-gap
  - hard-cap-rejected
  - k562-gwps-vote-underweighted
  - promoter-override-adopted
  - kolf2-1j-blocked-access
  - gse314342-cd4t-source
  - production-final-pipeline-state
- KOLF: `kolf_metadata_audit/KOLF_METADATA_AUDIT.md`.
- Production code, read-only:
  - `/home/user/vcc_mock_rehearsal/src/vcc2026/production/m_policy.py` (L1-20, L85-141)
  - `configs/production.yaml` (L5-61)
- Scorer source, read-only, cell_eval2 0.16.0 in `/home/user/vcc/.venv-ce/lib/python3.11/site-packages/cell_eval2/`:
  - `scales.py` L1-60, L285-456
  - `scoring.py` L161-235, L461-503
  - `catalog.py` L345-350, L429-433, L507
  - `competition.py` L276-416

**Method**
1. I checked that Overall equals the mean of the six component scores in all 14 entries.
2. For each metric I fitted `score ≈ α + β·raw` by least squares over the 14 entries. For MSE I used only the 10 entries with raw < 0.98, because MSE is clipped at 0 (see F3). I report the RMS and maximum residual, the leave-one-out range of β, and where the score crosses 0 and 1.
3. I checked the functional form against the cell_eval2 source.
4. I estimated how much DE metrics drift when nothing on the DE side was deliberately changed, using pairs of submissions whose only designed change was on the pseudobulk (pb) side.
5. I put together the real-leaderboard movement for each lever class.
6. I mapped each candidate onto the metrics it can reach in the pipeline, and bounded its likely movement using historical analogs and the scoring mechanics.

---

## 2. VERIFIED facts used

**F1 — Baseline.** VERIFIED, `BASELINE_FACTS.yaml`, `result/leaderboard_status_raw.json`.
- production-valcheck-v1, Overall 0.149434.
- Raw / component score:

  | metric | raw | score |
  |---|---|---|
  | PDS | 0.818242 | 0.705545 |
  | MSE | 0.919140 | 0.072356 |
  | NMAE | 0.953395 | 0.078111 |
  | FID | 0.504858 | −0.026390 |
  | REACH | 0.136674 | 0.065427 |
  | JAC | 0.030873 | 0.001557 |

- Against toki315: Overall +0.000803, of which REACH is 68.55 % of the summed component-score gain. MSE raw moved +0.000041.
- The gain cannot be attributed to any single change: the uniform cap, the calibrated m and the stable seeds changed together.

**F2 — Overall is the unweighted mean of the six scores.** VERIFIED.
- `|score_avg − mean(score_*)|` ≤ 6e-17 in all 14 status JSONs.
- `competition.py` L415: `"reducer": "unweighted_arithmetic_mean"`.
- So **∂Overall/∂score_m = 1/6 for every metric**.

**F3 — Scoring arithmetic and policies.** VERIFIED (cell_eval2 source).
- The score is `(u − b)/(a − b)`: `scales.py` L6, `scoring.py` L217-235 (`denominator`).
- The enrolled competition score takes b from a measured baseline and a from the replicate anchor (`scales.py` L380-L386 comment, "from_replicate").
- Per-metric policies:
  - **MSE**: lower is better, `clamp_low=0.0, clamp_high=1.0`, so the score is floored at 0 (`catalog.py` L345-350).
  - **NMAE**: `ERROR_LINEAR`, floor −6, no 0 floor (`catalog.py` L507, `scoring.py` L187).
  - **PDS, FID, REACH, JAC**: `BOUNDED_UNFLOORED`, no 0 floor (`scoring.py` L189-213, `catalog.py` L429-433). This is why the FID score can be −0.026.

**F4 — The scale is not a function of the aggregated raw value.** VERIFIED (arithmetic on two JSONs).
- 伊賀の天然水 and the baseline have *identical* PDS raw: 220189/269100 = 0.8182422891118543/4.
- Their score_pds still differs: 0.7054891 vs 0.7055452.
- So normalization is applied per context (or finer) and then averaged. The per-context b_c and r_c are not in the status JSON.

**F5 — PDS raw is a rank average.** VERIFIED.
- All 14 PDS raw values are integers divided by 269100 = 900 × 299, i.e. a mean over 900 target×context blocks of a rank fraction over 299 competitors.
- This matches `scales.py` L418, "PDS is 1 − rank/D", base 0.5.

**F6 — Fitted linear maps.** VERIFIED arithmetic; the maps are approximations, see U1.

| metric | n | β (slope) | LOO β range | raw at score 0 | raw at score 1 | RMS / max residual (score units) | raw range fitted |
|---|---|---|---|---|---|---|---|
| PDS | 14 | +2.2132 | 2.130–2.247 | 0.4994 | 0.9512 | 8.8e-4 / 2.8e-3 | 0.7798–0.8183 |
| MSE (raw<0.98) | 10 | −1.0528 | −1.0528 | 0.9879 | 0.0380 | 5.5e-6 / 1.2e-5 | 0.9191–0.9751 |
| NMAE | 14 | −1.8827 | −1.950 to −1.856 | 0.9950 | 0.4638 | 1.7e-4 / 5.4e-4 | 0.9516–0.9537 (narrow) |
| FID | 14 | +3.3490 | 3.349–3.431 | 0.5128 | 0.8113 | 2.7e-5 / 4.9e-5 | 0.4602–0.5049 |
| REACH | 14 | +1.1299 | 1.129–1.141 | 0.0789 | 0.9639 | 7.8e-5 / 1.7e-4 | 0.1296–0.1947 |
| JAC | 14 | +2.7913 | 2.723–2.791 | 0.0303 | 0.3886 | 7.1e-6 / 1.3e-5 | 0.0224–0.0311 |

Cross-checks on the fits:
- The FID zero point, 0.5128, matches the mean of the per-context FID baselines quoted in `competition.py` L329 (0.505647 / 0.522736 / 0.509365; mean 0.51258) to within 0.0002.
- The PDS zero point, ≈0.499, matches the policy base of 0.5 (`scales.py` L425).
- MSE entries above ~0.98 sit *above* the line: houji-cha 0.9825 scored 0.00837 against 0.00566 predicted, and katsudon 1.097 scored exactly 0. This fits a per-context clip at 0 (F3).

The arithmetic is shown here so the fits can be reused:
- FID: score = 3.3490·0.504858 − 1.71719 = −0.02643, observed −0.02639.
- MSE: score = 1.04003 − 1.0528·0.919140 = 0.07235, observed 0.072356.

**F7 — Marginal Overall per raw unit.** VERIFIED arithmetic, equal to β/6.

| metric | ΔOverall per +0.01 raw | raw change needed for +0.001 Overall | raw change needed for +0.002 Overall |
|---|---|---|---|
| FID | +0.00558 | +0.0018 | +0.0036 |
| JAC | +0.00465 | +0.0021 | +0.0043 |
| PDS | +0.00369 | +0.0027 | +0.0054 |
| NMAE (lower is better) | +0.00314 per −0.01 | −0.0032 | −0.0064 |
| REACH | +0.00188 | +0.0053 | +0.0106 |
| MSE (lower is better) | +0.00175 per −0.01 | −0.0057 | −0.0114 |

These match the consult doc's empirical table (`chatgpt_consult_2026-10-13.md` L134-143): 0.0055, 0.0046, 0.0037, 0.0027, 0.0019, 0.0019. My NMAE value is about 15 % higher, and NMAE is the weakest fit.

**F8 — DE metrics drift even when nothing on the DE side was designed to change.** VERIFIED arithmetic on exact JSONs.
- Nine pairs changed only the pb side by design:
  - katsudon→yakisoba
  - yakisoba→initial d
  - initial d→oshiri
  - yakisoba→mugi-cha
  - mugi-cha→houji-cha
  - mugi-cha→socho
  - 開運→伊賀
  - toki315→キムライプ
  - toki315→ara-jiru
- Across them, **REACH raw moved with RMS 0.0055 and maximum |Δ| 0.0108**. In Overall that is RMS 0.0010 and maximum 0.0021.
- NMAE, FID and JAC barely moved: Overall-equivalent RMS 0.00008, 0.00011 and 0.00002.
- The consult doc's own note says the same: "REACH は ±0.015 程度ぶれる" (L145).
- toki315→baseline is not in the list because it also changed the CPM-side neighbour cap and the seeds. In that pair REACH moved +0.00277 raw, about 0.5 × the RMS above.

**F9 — Calibration and the m_cap STOP.** VERIFIED: `m_policy.py` L85-96, `production.yaml` L38-44, BASELINE_FACTS `derived_m`.
- The calibration rule is m = calibration_m · sqrt(0.95 / (B/claim)). If m > m_cap = 1.7 the run STOPs with no clamping. Accepted B/claim range is [0.94, 0.96].
- Current derived m: D(A) 1.5354, E(B) 1.5910, F(C) 1.6597.
- So B(m=1) can drop by at most 18.4 %, 12.4 % and **4.7 %** respectively before m_cap trips. Derivation: q_min = (m/1.7)², e.g. (1.6597/1.7)² = 0.953.

**F10 — Real-leaderboard movement by lever.** VERIFIED as recorded. "exact" means both entries are exact JSONs. Other values are the ledger's 3–4 decimals.

| lever class | pair (base → change) | ΔOverall | main raw moves | source |
|---|---|---|---|---|
| Emitter | sukiyaki → nikujaga (dual-moment IPF) | +0.0079 | FID +0.026, JAC +0.007, REACH −0.061 | ledger L777-790, memory dual-moment |
| Emitter | yakisoba → station hotel (exact-moment bootstrap) | **−0.0303** (exact) | PDS −0.0264, MSE +0.0115, FID −0.0445, REACH +0.0543, JAC −0.0087 | exact JSONs |
| Emitter-adjacent | fire oneday black → nametake / nalgene / lunch pack (pairswap) | −0.0086 / −0.0010 / −0.0009 | FID −0.023 / … / −0.002; REACH +0.030 / … / +0.009 | instructions_log L13-15, L277-279 |
| pb amplitude | nikujaga → katsudon → yakisoba | +0.0005, +0.0047 | MSE 3.02 → 1.097 → 0.975 (first nonzero MSE score) | exact (katsudon, yakisoba) |
| pb amplitude overshoot | mugi-cha → komugiko (past the rho kink) | −0.0052 | MSE +0.014, REACH −0.014 | ledger L1622-1640 |
| CPM amplitude | yakisoba → cpm1.2 / cpm0.4 | −0.0117 / −0.0023 | cpm1.2: NMAE 0.952 → 1.028 (score −0.127), REACH 0.140 → 0.180 (score +0.044) | memory cpm-amplitude, moment-amplitude |
| Claim / collapse | fire → doctorpepper; 伊賀 → toki315 | +0.0051; +0.0003 (exact) | MSE −0.024; MSE −0.0077, REACH −0.0031 | consult §5, exact |
| Per-context m (B/claim 0.95) | otafuku → 伊賀 | +0.0010 | MSE −0.0066 | consult §5 |
| Allocation at constant B | toki315 → キムライプ / ara-jiru | +0.00007 / −0.0004 (exact) | MSE +0.0032 / +0.0061; REACH +0.0027 / +0.0041 | exact JSONs |
| Agreement-weighted amplitude | fire → potato gratin | −0.0013 | MSE +0.012, PDS +0.002 | instructions_log L322-327 |
| Source weights | masamichi → tempura (1:1:1 → 2:1:1) | **+0.0068** | NMAE improved (direction only recorded) | ledger L646-653 |
| Source weights, bundled | tempura → sukiyaki (3:1:1 + gate) | +0.0014 | NMAE 0.953 → 0.955, FID score −0.144 → −0.117 | ledger L708-716 |
| New source (CD4, pb only, context A, simplified build) | mugi-cha → houji-cha | **−0.0072** (exact) | PDS −0.0194, MSE +0.0076 | exact JSONs |
| Source processing | doctorpepper → posterior wall (no SVD-4 on pb) | −0.0211 | PDS −0.043, MSE +0.023 | consult §5 |
| Agreement shrink | punch → fire oneday black | +0.0002 | PDS +0.002 | ledger L2120-2130 |
| Caps / neighbours | soba → masamichi (promoter override); doctorpepper → otafuku (2–50 kb cap) | +0.0030; +0.0001 | PDS-driven; REACH +0.001 | memory promoter, consult §5 |
| Bundled production profile | toki315 → baseline | +0.0008 (exact) | REACH +0.0028 (69 % of the gain) | BASELINE_FACTS |

**F11 — Prior project findings, as documented.** VERIFIED in these sources: consult L132, L234, L244-247; memory reach-ordering-dead-end, npred gap; ledger L2732-2790.
- K562 and Orion HCT116 have near-zero same-target agreement: centred cosine 0.002 even for strong targets.
- Per-target delta norm rank is almost entirely the SE rank (ρ 0.966).
- The B/claim ≈ 0.95 amplitude route is described as nearly exhausted.
- REACH is limited by sign accuracy: model-significant genes are about 0.70 correct-signed, against a 0.9 purity floor.
- Production calls about 5,000–6,000 genes per target.
- Low-cell-count sources distort the vote's *magnitude* but not its *sign*: 0/18,102 sign flips, cosine 0.42–0.81, about 10–20 starved targets per source.

**F12 — KOLF metadata.** VERIFIED in the audit (V4, V8, V9).
- Validation-panel coverage is 282/300; the viewer covers 273/300.
- File sizes: strong subset 46.72 GB, full set 189.39 GB, viewer matrix 392.5 MB (int8).
- Figshare downloads are blocked by a WAF challenge (memory kolf2-1j).

---

## 3. UNVERIFIED claims, and how each could be verified

| # | claim | status | how to verify |
|---|---|---|---|
| U1 | The F6 maps are **approximate**. The exact score is a mean over contexts of `(u_c − b_c)/(r_c − b_c)`, with MSE clipped at 0 per context, and the per-context b_c, r_c are not exposed. Only MSE (raw < 0.98), FID and JAC fit to ≤5e-5. PDS (RMS 8.8e-4) and NMAE (narrow raw range) are rough. | UNVERIFIED (per-context constants) | Read the val anchor/baseline artifacts (`vcc2026-val{A,B,C}-r4`) if they are obtainable. Otherwise these maps are the best available. |
| U2 | Slopes measured on validation carry over to D/E/F. | UNVERIFIED and **not knowable before 11/5**: final contexts have their own b_c and r_c, and final scores are hidden until the deadline (consult L66-68). | None before the deadline. Treat every magnitude below as order-of-magnitude only. |
| U3 | Top-team raw values (PDS 0.849, MSE 0.638, NMAE 0.902, FID 0.520, REACH 0.271, JAC 0.029; Overall 0.2573). | UNVERIFIED: a user-collected 10/3 snapshot (consult L261-270), not a saved JSON. | Save a status/leaderboard JSON for the team. |
| U4 | FID definition. The consult (L101) says sign accuracy × min(1, n_pred/n_real); the npred memo says k/max(n_pred, n_conf). | UNVERIFIED, inconsistent between project notes | Read `cell_eval2/de.py` `de_direction_fidelity_yield_raw`. |
| U5 | In the linear regime (B < claim), MSE ≈ 1 − 2Σ⟨δ̂,δ⟩/ΣD, and our energy-weighted cosine is 0.06–0.07. | UNVERIFIED: the consult (L111-132) itself calls the cosine an estimate | Compute it offline against a held-out source (no submission). |
| U6 | Undesigned variation in PDS and MSE. | UNVERIFIED: no seed-only or replicate pair exists on the leaderboard | One identical-recipe re-render with a different seed would measure it. That costs a slot, so it is not recommended now. |
| U7 | KOLF: lineage match to D/E/F, final-panel coverage, the meaning of the viewer matrix values, knockdown efficiency. | UNVERIFIED (audit U1-U9) | 10/22 release plus data inspection (R1/R3). |
| U8 | LOCO numbers (adding H1 or CD4 changed held-out cosine by ≤0.002). | UNVERIFIED as evidence: a pseudocount bug was later found in `loco_benchmark.py` (ledger L2707) | Re-run LOCO with the fix (local only). |
| U9 | What "context-conditioned transfer gain" means in the top-team memo (consult L272-285). | UNVERIFIED: memo text only, not attributable to their score | None available. |
| U10 | Candidate C (scalar form) is a structural no-op on the pb side once m is re-derived. This holds only if the gain is applied **before** calibration and claim does not depend on pb amplitude. | ESTIMATE / UNVERIFIED | Read the render order in `scripts/production/render_contexts.py` and compare B/claim before and after in a dry calibration (local, no submission). |
| U11 | The CPM-amplitude optimum. Memory says ≈0.61; my refit of the same three Overall values (0.1339 / 0.136216 / 0.1245) gives 0.649. Either way the peak is < 0.0001 above 0.6. | ESTIMATE: three points, 4-decimal values, unknown noise | Not worth another slot. |

---

## 4. External data required

| candidate | item | size | access / approval |
|---|---|---|---|
| A | `KOLF_Strong_Perturbations.h5ad` | 46.72 GB | Figshare is blocked by WAF from this host. Needs a human browser download and transfer, plus explicit approval (heavy_download_allowed: false). Must be read in backed mode (R5). |
| A | `KOLF_Pan_Genome_QC_Filtered.h5ad` | 189.39 GB | Same; also close to the 200 GB disk stop rule (CLAUDE.md item 6). |
| A | Viewer matrix `docs/data/panel/all/chunk_*.bin` | 392.5 MB | GitHub raw, no WAF seen for metadata. Value semantics unknown (audit U3). Needs approval. This is the cheapest way to pre-check reliability. |
| B | None beyond A. Without a new source, B only re-weights the existing 3 sources. | — | — |
| C | None. Controls are already on disk; the D/E/F controls arrive 10/22. | — | — |
| This analysis | none | — | — |

---

## 5. Hard vetoes, from a metric standpoint

1. **Detectability floor (A, B, C).** Undesigned REACH drift alone reaches ±0.011 raw, about ±0.002 Overall (F8). PDS and MSE drift is unmeasured (U6).
   - So a candidate whose **pre-registered** expected effect is below about **0.002 Overall** cannot be confirmed with one submission under the single-variable rule.
   - Such a candidate should not use a 10/24–11/1 slot.
   - Likewise, a gain made only of REACH smaller than about 0.011 raw is not admissible evidence. ESTIMATE (assumes the F8 pairs represent drift).
2. **PDS drop or MSE rise (A, B).** Under the project rule, a local PDS drop means reject. On the validation leaderboard, a source or weight change that raises MSE raw by more than ~0.006 while PDS does not rise should stop the candidate. The 0.006 threshold is the largest MSE move seen from a constant-B reallocation (ara-jiru, F10). The precedents for stopping are CD4 (−0.0072), posterior wall (−0.021) and potato gratin (−0.0013).
3. **m_cap / B/claim window (A, B, C).** Any change that lowers pb delta energy B(m=1) by more than **4.7 % in the third validation context** (F(C) in the mock) trips m_cap 1.7, and the run STOPs (F9). Final D/E/F margins are unknown until calibration. Any change that cannot reach a final B/claim in [0.94, 0.96] also STOPs.
4. **NMAE cliff (any CPM-side change, including C).** NMAE has no 0 floor. At cpm1.2, NMAE raw 1.028 cost −0.127 of NMAE score, a net Overall loss of −0.0117 (F10). Veto any CPM-side gain predicted to push NMAE raw above ~0.99.
5. **Overshooting the pb kink (C, B).** Raising pb energy past B/claim = 1 is pure cost: komugiko lost −0.0052 (F10).
6. **Candidate A data gates.** No adapter before `inspect_dataset.py` (R1). The R3 knockdown check must pass (target log2FC strongly negative). Stop if disk would exceed 200 GB, or if the licence differs from CC BY 4.0. All from CLAUDE.md.

---

## 6. Estimated transfer value for D/E/F

### 6.1 Where the headroom is (validation scale; ESTIMATE using F6/F7 and U3)

| metric | current score | max if score → 1 (Overall) | gap to the 10/3 top-team raw, in Overall | share of that gap | own best score on record (Overall vs baseline) |
|---|---|---|---|---|---|
| MSE | 0.0724 | 0.155 | **+0.049** | 45 % | +0.00001 (toki315) |
| REACH | 0.0654 | 0.156 | **+0.025** | 23 % | +0.0109 (station hotel, but it lost −0.025 on FID) |
| NMAE | 0.0781 | 0.154 | +0.016 | 15 % | +0.0006 (oshiri) |
| PDS | 0.7055 | 0.049 | +0.011 | 10 % | 0 |
| FID | −0.0264 | 0.171 | +0.0085 | 8 % | 0 (we sit *below* the mean-response baseline 0.513) |
| JAC | 0.0016 | 0.166 | −0.0009 | −1 % | +0.0001 |

The linear decomposition sums to 0.1097, against an actual gap of 0.1079. So the linear maps stay adequate out to the top-team range (ESTIMATE).

Reading:
- The recoverable headroom is in **MSE** (direction alignment, since the amplitude and claim routes are used up per F11 and F10), then **REACH** and **NMAE**.
- REACH and FID have traded against each other in every emitter or call-set change (F10). Per raw unit FID is worth about 3× REACH, so a 1:1 raw trade loses.
- PDS is already 79 % of our Overall (0.1176 of 0.1494) and has never been above 0.8183 in the exact entries (0.820 at 3 decimals for potato gratin).

### 6.2 Which metrics each candidate can reach (pipeline structure; VERIFIED from consult L94-108 plus F8)

The pb side feeds PDS and MSE. The CPM side feeds NMAE, FID, REACH and JAC. pb-only changes also move REACH by about ±0.01 raw as undesigned drift.

| metric | A: KOLF as an extra source | B: reliability weights | C: scalar per-context gain | C′: per-target/per-gene control-derived gain |
|---|---|---|---|---|
| PDS | ± (direction) | ± (direction) | **0**: cosine-invariant, and m is re-derived (U10) | ± |
| MSE | ± (alignment, the largest headroom) | ± | **≈0**: B pinned at 0.95·claim (U10) | ± (ara-jiru analog: worse) |
| NMAE | ± | ± | ↔ trades against REACH (CPM-amplitude curve) | ± small |
| FID | ± (sign accuracy, the highest marginal value) | ± | ≈0 (cpm1.2 left FID flat) | ≈0 |
| REACH | ± (sign purity) | ± | ↔ (opposite to NMAE) | + small (allocation analogs +0.003 to +0.004 raw) |
| JAC | ≈0 | ≈0 | ≈0 | ≈0 |

### 6.3 Per-candidate estimates (all ESTIMATE; the D/E/F magnitudes also carry U2)

**A — KOLF2.1J as an additional source**
- **Direction:** unknown.
- **Band:** **−0.007 to +0.007 Overall** on contexts like the validation ones; central value ≈ 0.
- **Upside tail:** about **+0.005 to +0.01**, only if a D/E/F context shares KOLF's lineage (pluripotent).
- **Confidence:** low.
- **Assumptions:**
  - The band is the range of the two single-variable source-content moves on record: CD4 pb-only −0.0072 and the 2:1:1 reweight +0.0068 (F10).
  - Unmatched cell lines transfer at cosine ≈0 to 0.05 (F11; U8).
  - Upside arithmetic, MSE: in the linear regime, MSE credit (1 − raw) is ≈0.069–0.081. If alignment doubles in 1 of 3 contexts, that gives +0.0142/3 ≈ **+0.0047** (relies on U5).
  - Upside arithmetic, FID: +1 percentage point of sign accuracy in one context is +0.0033 aggregate raw, i.e. **+0.0019** (relies on U4).
- **Note:** KOLF does not add coverage on validation. Orion already covers 300/300; KOLF's 282/300 mostly matters for the 29 targets K562 does not cover. Final-panel coverage is unknown (U7).

**B — reliability-weighted integration**
- **Direction:** unknown.
- **Band:** **−0.002 to +0.003 Overall.** The median |Δ| is probably below the 0.002 detectability floor.
- **Confidence:** low.
- **Assumptions:**
  - Diminishing returns: 1:1:1→2:1:1 gave +0.0068, the bundled 3:1:1 step +0.0014, agreement shrink +0.0002, agreement-weighted amplitude −0.0013 (F10).
  - Reliability estimated from inter-source agreement carries little signal, because K562 and Orion agree at cosine ≈0 (F11).
  - SE- or cell-count-based weights mainly reach about 10–20 starved targets per source and are sign-robust (F11). So they move magnitude on fewer than 7 % of targets, which bounds the effect on PDS and MSE.
- **Value with A:** B is the integration mechanism for A, and its value cannot be separated from A's.
- **Value for D/E/F:** weights derived from data could generalize better than the validation-tuned 3:1:1, but there is no evidence either way.

**C — context-conditioned transfer gain**
- **(i) Scalar per-context gain:**
  - **PDS 0 and MSE ≈ 0** on the pb side, because the gain is cancelled by m re-derivation (U10).
  - On the CPM side it acts as a per-context CPM amplitude. From the three-point quadratic (curvature |a| ≈ 0.039 Overall per unit²), the gain is bounded by **|a|·δ²**: **+0.0004 / +0.0016 / +0.0035** if the per-context optima sit 0.1 / 0.2 / 0.3 (absolute amplitude) from 0.6.
  - **Downside:** about −0.014 if the gain is off by a factor of 2. The observed cpm1.2 loss was −0.0117.
  - On the pb side, a gain below 1 also eats the 4.7 % m_cap margin in context F(C) (F9).
- **(ii) Per-target or per-gene control-derived gain:**
  - **About ±0.001.** Analogs: ara-jiru (target-expression weighting) −0.0004 and キムライプ +0.00007, both MSE-worse and REACH-better.
- **Confidence:** moderate that |Δ| is small, low on its sign.
- **For D/E/F:** "control-derived" fits the project's rule of preferring rules derivable from controls. The per-context m calibration is an example of such a rule that worked (+0.0010). But the expected value is about 0.

---

## 7. Deadline risk per candidate

**A — high.**
- Data is blocked until a human transfers it; R1 inspect and R3 sanity have to come first.
- Final-panel coverage and lineage are only knowable on **10/22**.
- Each test costs about 8 h: D rebuild ~6 h, render ~1 h, prep 15–47 min, upload ~12 min (brief L47). Tests have to queue behind the 10/22–23 safety-net submission.
- Realistically there is room for at most one or two single-variable validation tests before the **11/2 freeze**, and those only measure validation, not D/E/F (U2).

**B — very high.**
- B depends on A passing reliability first, and then needs its own slot.
- In practice it lands after the 11/2 freeze unless A is validated by about 10/28.

**C — medium.**
- The code is light, but it touches the frozen m-policy and gate chain close to the 11/2 freeze.
- Its expected value is below the detectability floor, so a slot spent on it is almost certainly unreadable.

---

## 8. Verdict recommendation per candidate (≤ ceiling)

| candidate | ceiling | my recommendation | one-line reason |
|---|---|---|---|
| A | GO_METADATA_ONLY_PREFLIGHT | **GO_METADATA_ONLY_PREFLIGHT** (equal) | It is the only candidate that adds new information toward the largest headroom (MSE alignment, FID/REACH sign accuracy), but the sign of its effect is unknown. Any later step needs a pre-registered prediction of ≥ 0.002 Overall and reliability evidence from outside the leaderboard. |
| B | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | **HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY** (equal) | Re-weighting the 3 existing sources has diminishing returns, and the expected Δ is below the ~0.002 detectability floor. |
| C | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | **POST_FINAL** (stricter) | The scalar form is structurally ≈0 on PDS and MSE after B/claim calibration. The CPM-side upside is ≤ ~+0.002 with a −0.012 tail, and the per-target analogs are ≈0. At most, a desk check of U10 is worth doing. |

---

## 9. Open questions for the human

1. After 10/22, will the validation board stay open, and will it be the **only** feedback? Final scores are hidden until 11/5. If so, no candidate's transfer to D/E/F can be tested before the deadline.
2. Do you accept **~0.002 Overall** as the minimum pre-registered effect for spending a 10/24–11/1 slot? This rests on undesigned REACH drift (F8). And should the baseline's +0.0008 over toki315 be recorded as "within drift" rather than as an improvement? The REACH part, +0.0028 raw, is about 0.5 × the drift RMS.
3. Will the identities of the D/E/F contexts (specifically whether any is pluripotent) be known on 10/22? A's upside depends almost entirely on that.
4. Do you approve fetching the **392.5 MB viewer matrix**? It would let us check KOLF's agreement with VCC2025 H1 and K562 offline, without the 46.7 GB download, as a reliability preflight for A and B.
5. Should someone confirm the FID definition (U4) and the C invariance argument (U10) by reading code? Both are local, read-only, about 30 minutes each.
6. The m_cap headroom in validation context F(C) is only 4.7 %. Is m_cap = 1.7 meant to stay fixed for D/E/F, given that any source change that lowers pb energy could trip it?
