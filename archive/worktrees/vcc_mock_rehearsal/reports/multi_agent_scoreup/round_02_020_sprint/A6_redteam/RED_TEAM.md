# A6 Red Team — Round 2, 0.2 sprint (written 2026-10-19)

Scope: find what will make the sprint fail or mislead before any model result exists. Read-only; nothing run beyond
small read-only checks (npz zip headers, manifest folds, `ps`) and the score arithmetic in
`a6_score_arithmetic.py` (this directory, numpy-free, reproducible).
Labels: **VERIFIED** = read in a named file or recomputed from it; **UNVERIFIED** = stated somewhere, not checked;
**ESTIMATE** = my derivation from VERIFIED inputs.

Inputs: ROUND2_BRIEF; EP `BASELINE_FACTS.yaml` + `leaderboard_status_raw.json`; round-1 `COORDINATOR_SYNTHESIS.md`,
`A2_metric_analyst.md` (+ A1 review); `/home/user/vcc/reports/{loco_benchmark.md, self_best_checksums.md (grep),
submissions_since_1005.md, ridge_*.md, asym_ridge_transfer.md}`; memory notes; `docs/chatgpt_consult_2026-10-13.md`;
phase-1 outputs `A4_sealed/PROTOCOL.md` + `split_manifest.json` (sha 22a4950e…), `A5_integration/INTEGRATION_PLAN.md`,
`A3_data/DATA_REPORT.md`, `A1_state/STATE_AUDIT.md`, `A2_linear/linear_tensor_pb.py` (docstring).

## 0. Bottom line

1. The pre-registered scenario (MSE 0.75, REACH 0.22, FID 0.515, PDS 0.81) is worth **0.195-0.197**, not ~0.203
   (ESTIMATE, two score maps). Stage 1 alone tops out at **~0.176** even if MSE reaches 0.75.
2. MSE 0.75 at pinned PB energy needs ~**3.1x** the current alignment ⟨P,T⟩. No direction change has ever improved
   MSE by more than **0.0062**; the target is −0.169.
3. As frozen, 3 of the 4 improvement gates are **unreachable by construction** in at least 2 folds. The PB route is
   therefore pre-decided to STOP, or the gates get relaxed after results are seen.
4. The sealed evaluation has never been calibrated against the leaderboard. Every past cross-line pseudobulk proxy in
   this project disagreed with the leaderboard at least once.
5. STATE cannot be evaluated under the current label rule (one-hot perturbations). It cannot be trained locally either.

## 1. Score-target arithmetic

Maps (VERIFIED inputs): (a) A2's fitted slopes, anchored at Safe; (b) linear maps through Safe and the Coordinator's
baselines (PDS 0.383, MSE 0.991, NMAE 1.034, FID 0.515, REACH 0.076, JAC 0.029). All numbers below are ESTIMATE.

| case | Overall (a) / (b) |
|---|---|
| Safe | 0.149434 (VERIFIED) |
| User scenario (MSE .75, REACH .22, FID .515, PDS .81; NMAE and JAC at Safe) | **0.1974 / 0.1950** |
| Same, but PDS held at Safe 0.8182 | 0.2005 / 0.1972 |
| Stage 1 only (MSE .75, PDS .81) | 0.1761 / 0.1756 |
| MSE alone needed for 0.20 | 0.631 / 0.618 |
| REACH alone needed for 0.20 | 0.405 / 0.418 |
| Top-team raw (UNVERIFIED snapshot) reconstructed (actual 0.2573) | 0.2591 / 0.2437 |

Component gains in the scenario, map (a): MSE +0.178, REACH +0.094, FID +0.034, PDS −0.018 (score units; ÷6 = Overall).

**What else must hold.** NMAE ≤ 0.9534 and JAC ≥ 0.0309, with no floor on NMAE (cpm1.2 cost −0.127 score). PDS must
not fall: 0.81 alone costs −0.003. And there must be about +0.003-0.005 of margin above the scenario, e.g. MSE ≈ 0.73
or REACH ≈ 0.24, for "> 0.20" to hold. Undesigned REACH drift is ±0.011 raw, about ±0.002 Overall.

**What this project has achieved** (VERIFIED, ledger and consult §5).
- MSE went 3.02 → 0.919 entirely through amplitude and claim levers: pb amplitude 0.6→0.2, norm ×1.15, collapse
  k=100/200 + ×1.386, per-context m. A5 shows claim is now at the control-only cap and B is pinned.
- PB direction changes: initial d (anti_share 0.75) **−0.0062**, the only gain. The rest made MSE worse:
  - mugi-cha (pc 3e5) +0.0059
  - oshiri ±0.0004
  - CD4 in context A +0.0076
  - posterior wall (no donor SVD) **+0.023**, with PDS −0.043
- Reallocations at fixed B: +0.0032 and +0.0059.
- REACH: best 0.1947 (station hotel, FID −0.0445, Overall −0.030); 0.192 before dual-moment. FID has never exceeded
  0.5049. REACH and FID traded against each other in every emitter change.
- REACH is capped by sign accuracy: about 0.70 on model-significant genes, against a 0.9 purity floor.

**Is MSE ≤ 0.75 plausible from a PB direction change alone?**
- In the B < claim regime, 1 − MSE ≈ 2⟨P,T⟩/ΣD at fixed energy (consult §3.3; A5 §1.3).
- 0.919 → 0.75 needs ⟨P,T⟩ ×3.09; 0.785 needs ×2.66; the top team's 0.638 implies ×4.5.
- That is about 27× the best direction-driven gain ever recorded.
- It is not physically impossible: same-line inter-screen K562 agreement is 0.16 median and **0.41** in Q4 (centered,
  VERIFIED ledger L3017). But the sources the top teams list (CD4, VIP K562, 4-33 profiles, consult §8.2) are
  forbidden in this sprint.
- Verdict: **implausible inside this sprint** (ESTIMATE).

## 2. Ranked issues

### CRITICAL

**C1. The frozen hard gates are unreachable by construction, and they are inconsistent with the target they protect.**
- Evidence:
  - Past cross-line per-target **median centered cosine** (VERIFIED, `loco_benchmark.md`, post-fix):
    - HCT116 0.0155 and HEK293T 0.0155, with Q1-Q2 at 0.009-0.013 and Q4 at 0.04-0.05.
    - K562 0.049, Q4 0.134.
  - Gate +0.15 therefore needs about 0.165 on Orion and about 0.20 on F1. The same-cell-line, same-library K562 GW →
    Essential agreement is only **0.162** (Q4 0.41, VERIFIED). So the F1 gate asks cross-line transfer to beat a
    same-line replicate.
  - In F2/F3, 42-45 % of targets show no knockdown (self-lfc ≥ −0.5; A3 VERIFIED). Their truth is mostly noise, and
    the median target is close to a null target. F2/F3 hold 3,672 and 3,722 test targets (manifest, VERIFIED).
  - Top-100 sign +0.05: for near-null targets, the top-100 genes by |T| are noise, so agreement is ~0.5 for any model.
  - MSE proxy −20 %: A4's proxy with an optimal scale is 1 − c_E². A 20 % reduction needs c_E ≥ 0.45 whatever the
    analog's c_E (A5 N1 + my arithmetic).
  - **Inverse check:** a candidate that would reach the PROCEED line MSE 0.785 shows only a 1.5-14 % proxy reduction
    for an analog c_E of 0.05-0.15, so it **FAILS** the 20 % gate.
- Consequence: the PB route STOPs whatever the model's quality, or the gates get loosened after numbers are seen
  (forking paths).
- Mitigation:
  - Before any candidate is scored, re-register the gates with a new manifest hash:
    - the eval-target subset: KD-verified (`kd_self_lfc` < −0.5), n_cells ≥ 50, truth energy above the
      n_cells-expected noise;
    - thresholds relative to a per-fold ceiling (same-line replicate where one exists) and to the calibration in C2;
    - an MSE gate in the official linear form (Δ⟨P,T⟩ at fixed centered energy).
  - Alternatively, if the human keeps the gates, declare the PB route "expected STOP" now.
- **Kill:** any gate change made after a candidate's test result exists voids that result.

**C2. The sealed evaluation is uncalibrated against the leaderboard, on a record of repeated local-vs-LB reversals.**
- Evidence (VERIFIED as documented):
  - LOCO gave the opposite conclusion to the LB for agreement weighting and for donor SVD (consult §6).
  - The 10/03 LOCO MSE proxy failed 2 of 3 LB facts, each 4/4 lines the wrong way (ledger L2845-2905).
  - The sukiyaki NMAE harness prediction was reversed on the LB.
  - Harness n_pred is 7-8 %, against production's 62 %.
  - Render-free fusion won 3/3 locally and was rejected by the full harness.
  - Five "local PDS-only" wins did not transfer (MEMORY decision rule).
  - The ridge memo's gain was not reproduced.
- A4's proxy also departs from the official MSE in structure:
  - It uses an optimal scale; the official MSE has energy pinned (linear, not quadratic, in alignment).
  - It is raw; the official B is centered.
  - It has no noise correction.
  - It rewards the shared component; the official numerator penalises it (see M5).
- Consequence: a PASS may not move the LB, or may move it the wrong way, as posterior wall did. A FAIL may hide a
  real gain.
- Mitigation (cheap, pre-registered):
  - Reproduce known PB-only LB pairs with `safe_analog` knobs:
    - donor SVD 4→0 (posterior wall: PDS −0.043, MSE +0.023)
    - anti_share 0→0.75 (initial d: PDS +0.0034, MSE −0.0062)
    - pc 1e5→3e5 (mugi-cha: PDS +0.0052, MSE +0.0059)
  - Require the PDS-like and MSE-proxy deltas to match the LB **sign in at least 2 of 3, posterior wall
    mandatory**.
- **Kill:** if the calibration fails, the sealed gates are advisory, and no validation slot is spent on a sealed PASS
  without an explicit human waiver.

**C3. The target is mis-sized and needs unprecedented moves (§1).**
- Evidence: the scenario is 0.195-0.197. Stage 1 caps at about 0.176. MSE must move 27× the best direction gain on
  record. REACH ≥ 0.22 together with FID ≥ 0.515 has never been achieved.
- Consequence: a high probability of ending below 0.20. The pressure that creates leads to shortcuts: relaxing gates,
  Path B, bundling Stage 1 and Stage 2.
- Mitigation:
  - Restate the goal with an explicit prior.
  - Pre-register Stage-1 value bands: MSE ≤ 0.86 is informative (0.161); 0.175 needs MSE ≤ **0.767-0.773** (see M8).
  - Keep the single-variable rule.
- **Kill:** if the calibrated sealed-implied ΔMSE is above −0.05 (above 0.87), spend no slot.

**C4. STATE is not evaluable under the frozen label rule.**
- Evidence:
  - The STATE default `pert_rep: onehot` (VERIFIED in `fetched/repo__src_state_configs_data_default.yaml`).
  - A1 §10: a test target with no training cells keeps an untrained one-hot column, so its prediction is
    "arbitrary". `infer` silently maps unknown labels to control.
  - The only way STATE "uses" a target's source responses is as training labels in source contexts. A4 counts that
    as target-label leakage.
  - Also VERIFIED: cell types not listed go to TRAINING (README L148; A1 L58), a held-out-context leakage trap.
  - Public ST checkpoints were trained on Replogle K562/RPE1/Jurkat/HepG2 (`replogle_nogwps_v2` config), i.e. the
    F1/F4 held-out lines.
  - CPU training is infeasible (A1: 30 steps took 315 s; a 40k-step run is 32-159 h). About 45-90 T4-h of cloud
    compute is needed and is UNCONFIRMED.
- Consequence: the "STATE vs linear" comparison is void as specified. STATE either fails trivially or logs leakage > 0.
- Mitigation:
  - Before any STATE run, pre-register a **VCC-faithful rule for both models**: source-context labels of test targets
    are allowed; held-out-context perturbed cells are never allowed.
  - Re-run A2 under the same rule.
  - Train from scratch per fold; no pretrained checkpoints in the sealed eval.
  - Audit the dataloader at cell level: 0 held-out-context cells.
- **Kill:** no GPU confirmed by 10/20 12:00 JST → STATE leaves this round (linear only).

**C5. "Leakage 0" is vacuous for guides, and every fold has a same-lab, same-library partner.**
- Evidence:
  - The A3 npz files have no `guide_ids` key (VERIFIED zip listing, K562_essential/RPE1), so A4's guide check cannot
    run.
  - Fold inputs (manifest, VERIFIED):
    - F2 includes HEK293T, and F3 includes HCT116 (Orion, same platform; "effectively one source").
    - F1 includes RPE1, Jurkat and HepG2, and F4 includes K562 + Jurkat + HepG2. These are Replogle/Nadig contexts
      with the same dual-sgRNA library (A3 §5.5).
  - Ridge R² was +0.144 Orion↔Orion against −2.9 for K562→Orion (VERIFIED).
- Consequence: the sealed eval mostly measures within-lab transfer, including guide-specific and KD-efficiency
  structure. A learned model exploits this and Safe's fixed vote cannot. Deltas vs Safe-analog are inflated, and the
  effective number of independent folds is about 2.
- Mitigation:
  - Report guide leakage as **NOT_CHECKED**, never 0.
  - Add lab-blocked sensitivity folds: F2/F3 without the other Orion line; F1/F4 without the Replogle/Nadig inputs.
  - Require the sign of the gain to hold there as well.

### MAJOR

| id | issue | evidence | consequence | mitigation / kill |
|---|---|---|---|---|
| M1 | The strong-quartile metric selects the **noisiest** targets | A4 ranks by true raw norm. Norm rank ≈ SE rank ρ 0.966; SE vs cells ρ −0.995 (consult §7.3, VERIFIED as documented). RPE1 median is 72 cells | The gate measures low-n noise | Rank by noise-corrected energy, or restrict to n_cells ≥ 100 |
| M2 | Safe-analog is a strawman | 13 fidelity gaps (A4 §9). z-ramp, NTC clip and ctrl-cov are missing on the PB side. F1 drops K562's 60 % weight | Deltas inflated; α biased high | A5 parity check P1: median row cos ≥ 0.90 vs Safe `D_pb_render`, pre-registered. Add a re-weighted-vote reference and gate vs the stronger one |
| M3 | Eval regime ≠ production regime | F1/F4 are essential-only, with 0 panel targets and 5-6 covering sources. Panel targets have 2-3 sources (HCT116, HEK293T, K562 271/300) (A3) | F1/F4 passes don't describe production | Evaluate under the production source mask (HCT116, HEK293T, K562_gwps, H1). Report the panel-300 test subset of F2/F3 separately |
| M4 | Validation→final inflation | A = Jurkat and B = RPE1 (project inference, UNVERIFIED) are allowed training lines. There is no Jurkat fold. D/E/F are new cells | A validation gain may not transfer, and the final could regress | Pre-register a no-same-line ablation (drop Jurkat/RPE1/HepG2). Base D/E/F use on the ablated estimate |
| M5 | Shared energy | B is centered (A5 §1.3), so the predicted shared part is not cancelled by ρ·claim (ESTIMATE). Initial d (removing shared) is the only MSE-improving direction change (−0.0062). D_new is blended after `pb_final`, without anti-share | The proxy rewards what the official MSE penalises. Under R-N, more than ~6 % shared energy trips m_cap in F (A5) | Cap D_new shared-energy fraction at ≤ 3 % (Safe 1.5 %), pre-registered. Make A5's equal-energy linear metric the primary MSE metric |
| M6 | PB-only ≠ DE-invariant for large direction changes | Safe cos(pb, cpm) ≈ 0.91 (A5). Past PB changes moved REACH −0.0107 / +0.012. The IPF coupling is untested far from Safe | NMAE (no floor) and REACH can move, breaking attribution | Before prep: G2 IPF screen, plus a mock-render DE gate (\|ΔLFC\| p90 and sign flips ≤ the k100→200 reference, n_pred Δ ≤ 2 %). Kill if exceeded |
| M7 | PDS risk (79 % of Overall) | Low-rank transforms collapsed discrimination (pairwise cos 0.99, memory note). Ridge PDS split +0.013 / −0.023. Posterior wall −0.043 | −0.03 PDS ≈ −0.011 Overall | Check the validation-context PB pairwise row cosine ≤ Safe's (truth-free), plus same-target retrieval on the F2/F3 panel subset |
| M8 | A5's PROCEED line is arithmetically lenient | MSE 0.785 gives 0.1719-0.1730, not 0.175. 0.175 needs 0.767-0.773; with PDS 0.81, ≈ 0.75 (§1) | Wrong PROCEED call | Rewrite `plan.yaml` thresholds with the fitted maps |
| M9 | Linear-transfer record 0/3; covariate shift | Bidirectional ridge REJECTED; asymmetric ridge R² −2.9; assay low-rank collapse. CPM bases differ (axis_umi_fraction 0.68-0.74 vs 1.0; VCC normalisation and chemistry UNVERIFIED) | Learned weights and gates go out of distribution on the VCC controls | Rank/quantile-transform control features. Pre-register an OOD check of A/B/C control features vs the training range. Require beating the `mean` family |
| M10 | STATE human/licence items | Non-Commercial Entity required; prize ambiguity (A1 §2). The tutorial asks for disclosure in the description, which conflicts with the user's `-m` only memory rule. Output is HVG-only (2k genes) vs 18,533 (fill = R2). Artifacts are pickle-based (R5) | Late STOP on licence or schema | The human answers A1 Q1-Q4 before any GPU spend |
| M11 | Test reuse | Nothing prevents repeated test-split runs while iterating | Selection on test | A4 alone runs TEST, at most 2 per family, from a frozen code hash. Keep an evaluation ledger |
| M12 | Schedule vs safety net | Today is 10/19; release is 10/22; the backup operator deadline is 10/21; the `official_final` adapter is a placeholder; m_cap fallback for D/E/F is undecided (round-1 §7). Heavy stages need the whole machine. A non-sprint job was seen running (`ps`, 10/17) | The sprint delays the first D/E/F submission | No sprint heavy job after 10/21 12:00 JST until the first D/E/F safety-net submission is done |

### MINOR

- m1. A3 was rebuilding at 10/17 14:59: HCT116.npz was being written, HEK293T.npz was missing, and SHA256SUMS was
  stale. The manifest is now frozen (22a4950e…). A4 must confirm that the frozen hashes are the final files. If any
  npz differs, the freeze is void.
- m2. All npz files are deflate-compressed (VERIFIED), so A4's memmap path falls back to full loads. lfc+dcpm is about
  2.7 GB per Orion context, which risks the 6 GiB cap. Load `lfc` only.
- m3. The split is unsalted and global. Complex members are spread across val and test, and α is picked on held-out
  val truth. This is negligible with 4 α values.
- m4. The PDS map is uncertain: slope 2.21 (fit) vs 1.62 (anchored). D/E/F maps are unknown (U2), so Overall
  predictions carry ±0.002-0.005.
- m5. There is a Nadig union-mask bug upstream (A3, VERIFIED). Safe does not use Nadig, but any direct parquet
  consumer sees structural zeros.
- m6. Path A adds 15-20 GB to data/, which is already about 400 GB, over the 200 GB rule. The human must OK it.

## 3. A5's key claim — verdict

- **"Calibrated m pins PB energy":** VERIFIED for the *centered* B. It rests on Safe's claim proxy (claim =
  300·c_ctrl/(G−1)).
  - It does not pin shared or own-gene energy. Under R-N, own-gene energy scales with m′/m.
  - The official claim uses the truth-side C_p, which is not observable. Komugiko suggests the proxy sits near the
    official kink (ESTIMATE).
- **"A PB-only challenger changes only direction and energy distribution":** true for the PB moment. False as a
  guarantee for the DE metrics far from Safe (M6).
- **"PROCEED needs MSE ≲ 0.785":** too lenient by 0.012-0.035 (M8).

## 4. What would convince me (pre-registered; any one failing keeps my CRITICAL verdict)

1. **LB calibration (C2):** the sealed metrics reproduce the LB sign of ΔPDS and ΔMSE for posterior wall, initial d
   and mugi-cha (≥ 2/3, posterior wall mandatory). This is done before a candidate is scored, and the outcome is
   recorded with a hash.
2. **Feasible, ceiling-relative gates (C1):**
   - re-registered before results, on KD-verified, responsive targets;
   - the Safe-analog passes P1 parity (≥ 0.90);
   - an oracle or same-line replicate shows the thresholds are attainable in each fold.
3. **Robust gain (C5, M3, M4):** the candidate's Δ centered cosine is > 0 and Δ equal-energy ⟨P,T⟩ ≥ +100 % (needed
   for MSE ≈ 0.84) in **every** fold, and also in the lab-blocked, production-mask and no-same-line variants.
4. **Production safety (M5-M7):** shared energy ≤ 3 %; m within 3 % of Safe and ≤ 1.65; G2 PASS; mock-render DE
   drift ≤ the k100→200 reference; PB pairwise row cosine ≤ Safe's.
5. **STATE (C4):** GPU confirmed; the VCC-faithful label rule applied to both models; 0 held-out cells at cell level;
   from-scratch per-fold training; STATE beats linear by the brief's margins.

## 5. Schedule

- The 10/17 slot was not used. That was correct: no candidate existed, the gates were unreachable (C1), and Path A
  takes 7.5-10 h, Path B 2-2.5 h plus approvals.
- From 10/19, the critical path has 2 days before the 10/21 backup-operator deadline and the 10/22 release.
- Realistic plan:
  - linear sealed run + C2 calibration on 10/19-20;
  - at most one Stage-1 validation submission by 10/21 morning, only if §4 items 1-4 pass;
  - otherwise stop the PB route and protect the D/E/F safety net (M12).
- Stage 2 (CPM direction) cannot finish before 10/22 and should be planned as POST_10/22 research only (ESTIMATE).
