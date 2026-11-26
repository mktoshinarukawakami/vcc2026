# Virtual Cell Challenge 2026: handover document

Written 2026-10-05 for a new collaborator (human or LLM) who will continue the work.
Repo: `/home/user/vcc`. The master ledger is `reports/self_best_checksums.md` (about 2,900 lines, one entry per real-leaderboard submission). The instruction log is `reports/instructions_log.md`.

**Security:** no API keys or tokens appear in this file or in the repo. The CLI reads the token from the `VCC_TOKEN` environment variable. Never write it to a file or print it.

> **Revision 2 (2026-10-05, evening).** Additions and corrections from the advisor side of the project (the chat that designs experiments; it has no repo access). Everything new is in sections marked **[added]**; changed statements are marked **[corrected]**. Section 7 lists claims in this file that should be checked against the repo before anyone relies on them.
>
> Corrections to revision 1, in short:
> - Donor SVD: the four removed components do **not** generalise to A/B/C. Stripping them is correct (§2.4).
> - Pairswap: REACH went **up** and FID went down; the net was negative (§2.4).
> - PDS does not respond to per-target magnitude; it is scale-invariant per target (§5.1).
> - `rho` is one number per context, not per target (§1.2).
> - The K562 source description and the pb-direction pseudocount need checking (§7).

---

## 0. Read this first **[added]**

### 0.1 Dates and limits
Confirm all of these on the official site before planning around them.
- **2026-10-22:** final test set released. Contexts D/E/F with a **new** set of 300 targets (six tissues in total across validation and final).
- **2026-11-05:** final submission deadline. Final scores are not shown beforehand, so there is no leaderboard feedback on D/E/F.
- **Validation leaderboard:** 2 submissions per day, reset at 09:00 JST. Unused slots do not carry over.
- **Internal target, 2026-10-15:** the one-command final pipeline is finished and has reproduced the current base from a clean state (§5.4).

### 0.2 What the validation contexts are
- A = Jurkat, B = RPE-1, C = an unidentified male basal/squamous epithelial line.
- The validation leaderboard score does not count for the final. Its value is as a test bench: prefer changes whose parameters can be set by rule from control cells, because those carry over to D/E/F.

### 0.3 How the work is organised
- Three parties: the user, an advisor LLM in chat (designs experiments, reads leaderboard screenshots, writes instruction blocks), and Claude Code in the repo (implements, builds, reports).
- The user relays text between the two LLMs and prefers plain Japanese explanations. Instruction blocks are logged in `reports/instructions_log.md`; context compaction has lost instructions before, so log them when they arrive.
- The user picks the model name for each submission (food and drink names).
- Each candidate gets a **pre-registered prediction** (expected range per metric and the adoption rule) written down before submission. Check the result against it.

### 0.4 Where we stand
- Current base: otafuku sauce, Overall 0.1473. A top team is at 0.2573 (§1.5).
- About 0.118 of our 0.147 comes from PDS. The other five metrics together give about 0.03.
- Half of the gap to the top is the MSE term. FID and JAC are the same as theirs.

---

## 1. Competition overview and scoring

### 1.1 What the challenge asks
- The Arc Institute Virtual Cell Challenge 2026 asks for a prediction of single-cell gene expression after CRISPRi knockdown of each perturbation, for every cell context. Official site: https://virtualcellchallenge.org (the CLI endpoint). Check the official pages for rules and data terms before relying on details here.
- The submitted object is a single AnnData (`.h5ad`) with 360,000 cells: 300 perturbations × 400 cells × 3 contexts (A, B, C). Genes are 18,533 official symbols (`gene_names.csv`). The file is converted with `vcc prep` into a `.vcc` package and uploaded with `vcc submit`.
- Public challenge data is in `data/external/vcc_2026_controls/`:
  - `context_A.h5ad`, `context_B.h5ad`, `context_C.h5ad`: 18,400 real non-targeting control cells per context (46 NTC ids).
  - `gene_names.csv`: the 18,533-gene axis, **symbol-keyed**.
  - `pert_counts.csv`: the 300 official perturbations (`target_gene` column).
  - `manifest.json`: season 2026, partition `val`, panel `vcc2026-val-1`.
- Ground-truth cells are held out and are not in the repo.

### 1.2 Scoring (cell-eval2, metric names as used in our ledger)
Each submission is scored on the official panel. Metric names we track:
- **PDS** (`pds_cosine`): a rank/cosine retrieval score on perturbation deltas. Our current submissions sit near 0.82.
- **MSE** (`expr_mse_unbiased_capped_norm`): an unbiased, capped, normalised MSE on pseudobulk moments. Values above 1.0 score zero on this component. Our best values are about 0.93.
- **NMAE, FID, REACH, JAC** (DE-based): computed against real DE tables (`de_wilcoxon_*`).
- **Overall**: the leaderboard number, which we compare across submissions.

Known metric facts that changed how we work:
- **[corrected]** MSE is corrected by a budget `rho = min(1, B/claim)` (cell_eval2 `mse_unbiased_capped`). `rho` is **one number per context**, applied to every target's correction. While `rho < 1`, the squared-prediction term largely cancels and the MSE numerator is roughly `1 - 2*sum(ehat·e)/sum(D)`. So magnitude is capped by `claim`, and what matters locally is energy-normalised alignment. Details in §2.6.
- REACH ranks genes by significance first (adj p, then p, then |lfc|), and measures how far the top of that ranking stays sign-correct.
- FID is per target `sign-accuracy × min(1, n_pred/n_real)`. Under-calling costs more than over-calling.
- Real DE tables for the harness use the `pdex` backend. Both submission and bundle must use the same backend.

**[added]** More facts from the metric specification (`vcc2026-metrics.md`). These decide what a change can and cannot move:
- **Scaling.** Each metric is scaled as `(u − b)/(r − b)`: `b` is a mean-response baseline, `r` a split-half replicate. Overall is the mean of the six scaled values. A submission that only predicts the shared response scores about 0.
- **Which cells each metric reads.** PDS and MSE read the pseudobulk (sum of the 400 cells, CP50K, log1p). NMAE, FID, REACH and JAC read per-cell CPM (Wilcoxon rank-sum per gene, fold change from the mean of per-cell CPM). This split is why pseudobulk-only changes leave the four DE metrics untouched.
- **MSE is a ratio of sums:** `sum_p N_p / sum_p D_p`. It is not a mean over targets, so the few strong-response targets dominate it.
- **PDS is scale-invariant per target** (cosine). Rescaling one target's pseudobulk delta does not change PDS; potato gratin confirmed this (0.818 → 0.820).
- **Exclusions.** A target's own gene is excluded from all six metrics. PDS additionally removes all 300 panel target genes.
- **DE test universe.** A gene is tested only if its mean in the **control** exceeds 5 CPM (about 52–55% of the 18,533 genes). BH correction at 0.05 runs within each perturbation over the tested genes.
- **FID direction** is judged against the sign of the reference fold change for every called gene, including genes the reference does not call significant. Over-calling is not penalised; a coin-flip caller with full coverage scores 0.5, which is also the baseline.
- **JAC** counts an empty union (neither side calls anything) as 1. The FID cohort is 295–300 of 300, so 0–5 targets per context have an empty reference set.
- **NMAE** scores only targets whose reference has at least 10 significant genes: 209–261 of 300. So 40–90 targets per context are weak responders.
- **Reference groups** are downsampled to exactly 400 cells at a median depth of 20,000 UMI. The control-based stand-in for `C_p` is therefore close to the real value (§2.6).

### 1.3 Leaderboard results to date (Overall)
| submission (model name) | Overall | note |
|---|---|---|
| tempura (v3, K562 2:1:1) | 0.1217 | early baseline |
| nikujaga (dual-moment emitter) | 0.1310 | first clean emitter |
| yakisoba (pb amplitude 0.2) | 0.1362 | MSE crossed 1.0 |
| mugi-cha **[added]** | 0.1398 | pc 3e5, pb amp 0.2; MSE 0.9749 |
| socho **[added]** | 0.1383 | pc 1e6, pb amp 0.2; MSE 0.9869 |
| komugiko **[added]** | 0.1346 | pc 3e5, pb amp 0.30/0.32/0.32; rho saturated at 1, MSE 0.989 |
| houji-cha **[added]** | 0.1326 | regression; see ledger for the recipe |
| mamadooru | 0.1409 | hybrid: pb direction and pb per-target norm taken from different pseudocounts |
| pipeline punch | 0.1419 | norm × 1.15 |
| fire oneday black | 0.1421 | source-agreement vote, prior self-best |
| nalgene | 0.1411 | pairswap K=2000 |
| nametake | 0.1335 | pairswap K=500, regression |
| lunch pack | 0.1412 | pairswap f=0.2 |
| potato gratin | 0.1408 | source-agreement pb weighting |
| posterior wall | 0.1261 | donor SVD-4 step switched off on the pb side, regression |
| doctorpepper | 0.1472 | candidate X (untested-gene collapse k=100, pb × 1.386) |
| **otafuku sauce** | **0.1473** | 2–50 kb neighbour cap on doctorpepper; **current base** |

Pending at time of writing: slot A (k=200, per-context m) is built and prepped but not yet submitted.

### 1.4 Score anatomy of recent submissions (raw values) **[added]**
| submission | Overall | PDS | MSE | JAC | NMAE | FID | REACH |
|---|---|---|---|---|---|---|---|
| mamadooru | 0.1409 | 0.816 | 0.967 | 0.031 | 0.952 | 0.504 | 0.138 |
| pipeline punch | 0.1419 | 0.816 | 0.959 | 0.031 | 0.952 | 0.505 | 0.135 |
| fire oneday black | 0.1421 | 0.818 | 0.957 | 0.031 | 0.952 | 0.505 | 0.131 |
| nametake (pairswap K=500) | 0.1335 | 0.818 | 0.957 | 0.028 | 0.952 | 0.482 | 0.161 |
| nalgene (pairswap K=2000) | 0.1411 | 0.818 | 0.957 | 0.029 | 0.952 | 0.498 | 0.150 |
| lunch pack (pairswap f=0.2) | 0.1412 | 0.818 | 0.957 | 0.028 | 0.951 | 0.503 | 0.140 |
| potato gratin | 0.1408 | 0.820 | 0.969 | 0.031 | 0.953 | 0.504 | 0.135 |
| doctorpepper | 0.1472 | 0.818 | 0.933 | 0.031 | 0.952 | 0.505 | 0.135 |
| posterior wall | 0.1261 | 0.775 | 0.956 | 0.031 | 0.953 | 0.505 | 0.133 |
| otafuku sauce | 0.1473 | 0.818 | 0.933 | 0.031 | 0.953 | 0.505 | 0.136 |

Scaled values for otafuku sauce: PDS 0.706, MSE 0.058, JAC 0.002, NMAE 0.080, FID −0.026, REACH 0.064.

Approximate effect on Overall of a 0.01 change in a raw value (derived from pairs of our own submissions and the spec's spans):

| metric | Overall per 0.01 raw | direction |
|---|---|---|
| FID | 0.0055 | higher is better |
| JAC | 0.0046 | higher is better |
| PDS | 0.0037 | higher is better |
| NMAE | 0.0027 | lower is better |
| MSE | 0.0019 | lower is better |
| REACH | 0.0019 | higher is better |

Noise: REACH moves by about ±0.015 raw whenever the pseudobulk target changes, because the emitter rearranges cells. Treat Overall differences within ±0.005 as noise for such changes and judge them on the PDS and MSE columns.

### 1.5 Reference point: a top team **[added]**
Leaderboard entry "transfer-protocol-v23a" (seen 2026-10-03), Overall 0.2573:

| | PDS | MSE | JAC | NMAE | FID | REACH |
|---|---|---|---|---|---|---|
| top team, raw | 0.849 | 0.638 | 0.029 | 0.902 | 0.520 | 0.271 |
| us (otafuku), raw | 0.818 | 0.933 | 0.031 | 0.953 | 0.505 | 0.136 |
| contribution to the Overall gap | 0.012 | 0.052 | −0.001 | 0.014 | 0.009 | 0.026 |

Reading:
- MSE is about half the gap, REACH a quarter.
- FID and JAC are level. Their per-gene sign accuracy and gene selection are not much better than ours.
- The difference is concentrated where energy is: the strong targets' large-moving genes (§2.6).

---

## 2. Approach and history

### 2.1 Core idea (not a deep-learning model)
We do **not** train a foundation model (Geneformer, scGPT, GEARS, etc.). We never used one. The method is a knowledge-based synthesis:
1. **Delta sources** (per target, log2 fold change of the knockdown against NTC):
   - Orion HCT116 and HEK293T CRISPRi (`data/processed/orion/pseudobulk.parquet`, genome-wide pseudobulk).
   - K562 GWPS (`replogle` pseudobulk; a bulk-file reconstruction was rejected). **See §7, item 1: this sentence conflicts with the advisor's record.**
   - Pseudocount shrinkage toward the control CPM (`pseudocount_shrinkage.py`), pc = 3e5 for the current line.
2. **Vote D**: `combine_vote` (sign majority, magnitude from agreeing sources; weights 3:1:1 in the current line, K562:HCT116:HEK293T) followed by `anti_share(0.75)` (removes the across-target mean per gene), a self-gene zero, clip, then **z-ramp** (`zramp_inflation.py`).
3. **Promoter override** (`apply_promoter_override.py`): 66 neighbour pairs within 2 kb, gated by the real Orion sign (both HCT116 and HEK293T raw deltas negative; 19 of 66 were false positives).
4. **Render** (`build_v11_dualmoment_render.py`, `dual_moment_emitter.py`): counts for 400 cells per target, drawn to match a desired per-gene profile in two moments (per-cell mean and bulk), using pooled NTC cells. CPM side uses `D_cpm`; pseudobulk side uses `D_pb` scaled by `PB_RATIO = 0.2/0.6`.
5. **Post-render changes** (on the counts):
   - **Untested-gene collapse** (`collapse_test_contextA.py`): genes with control CPM < 5 are collapsed inside each target's 400 cells into groups; pseudobulk sums are exactly preserved.
   - **Neighbour cap 2–50 kb** (`neighbour_2_50_prepare.py`): from GTF protein-coding TSS, cap predicted log2 change at −0.22 (2–10 kb) and −0.12 (10–50 kb), only where the prediction is less negative than the cap, gated by the Orion real sign. 489 pairs mapped, 227 pass.
6. **vcc prep and submit**.

**[added]** Two design properties worth knowing before changing anything:
- The pseudobulk target and the per-cell CPM target are separate inputs with separate amplitudes (0.2 and 0.6 before later multipliers). The emitter fits both. This decoupling was the first breakthrough: pseudobulk-side changes move PDS and MSE and leave the DE metrics alone.
- The sign-vote construction discards magnitude across targets. Per-target pseudobulk norm has a max/median ratio of 2.5 before the final clip and 1.5 after it (fire oneday black). Real responses are far more unequal. See §5.3.

### 2.2 Evaluation tools we built
- **Harness-free ρ/B/claim check** (`mse_correction_rho_check.py`, `_tmp_rho_check_fireoneday.py`): B is the across-target budget, claim is `sum w·min(Ĉ_p, C_p)`, with the jackknife from cell_eval2 `moments.jackknife_correction`. C_p is stood in for by the median jackknife over 400-cell groups of real control cells (A 14.44, B 14.67, C 16.30).
- **Production-matched diff-space diagnostic** (`diag_*_diffcos.py`): cosine between realised pseudobulk minus control and desired profile minus control. The desired profile **must** replace the self-gene entry with the knockdown signal and apply the render's PB ratio. Leaving this out produced a false failure for a week.
- **Pairswap and collapse small tests** (`pair_swap_*`, `collapse_test_contextA.py`, `collapse_k200_400_test.py`, `bundle_test_contextA.py`): 20 targets, context A.
- **LOCO** (`loco_benchmark.py`, `loco_mse_proxy.py`, `loco_cagg_suite.py`): leave-one-cell-line-out on pseudobulk, with four held-out lines (K562, HCT116, HEK293T, H1). **Not validated.** See §2.4.

### 2.3 What worked
- **Dual-moment IPF emitter** (nikujaga, then yakisoba, katsudon): fixed the first under-dispersion problem and moved the MSE term.
- **Pseudobulk amplitude 0.2** (yakisoba): MSE crossed below 1.0 for the first time.
- **[added] Pseudobulk-side shrinkage and the hybrid** (mugi-cha, mamadooru): heavier pseudocount shrinkage gives a better pseudobulk *direction*; lighter shrinkage gives better per-target *norms*. Mamadooru combined the two.
- **Norm × 1.15 family** (pipeline punch) and the **source-agreement vote** (fire oneday black): small but real gains. Fire oneday black was self-best for a long time.
- **Untested-gene collapse, k=100, with pb × 1.386** (doctorpepper, 0.1472): the first clear gain on the MSE term. The predicted MSE of 0.933 was reached. **[corrected]** The pre-registered model was `MSE ≈ 1.002 − 0.045·m` (prediction 0.940, range 0.933–0.947). The observed slope is steeper: `1.002 − 0.0498·m`. Use the observed slope for the next step.
- **Neighbour cap 2–50 kb** (otafuku sauce, 0.1473): tied with doctorpepper. Harmless, adopted as base. **[added]** The predicted REACH gain did not appear: the capped genes move too little to rank near the top of our significance order.

### 2.4 What failed (and why, as far as we know)
- **[corrected] Pairswap variance injection** (K=500/2000, f sweep): calls fell from about 6,100 to 750 per target at K=500. REACH went **up** (0.131 → 0.161) and FID went **down** (0.505 → 0.482), because some targets then called fewer genes than the reference has. Net negative at every setting tried (K=2000: 0.498 / 0.150; f=0.2: 0.503 / 0.140). Line closed; implementation kept, since it is the tool that raises `claim`.
  - The f=1.0 reversal (f=0.5 gives fewer calls than f=1.0) has a likely explanation: swapping every pair makes cells bimodal (zero or doubled), and Wilcoxon picks up the rank imbalance in highly expressed genes.
  - After a full pairswap, about 60% of the remaining calls came from the *touched* genes, mostly highly expressed ones, and only 62% of the untouched top-500 were significant. We do not control which genes are called.
- **Mass concentration, hard caps, z-ramp clip order, confidence tilt, asymmetric ridge (K562 donor)**: rejected. Mostly broke PDS or REACH on one cell line while helping another (asymmetric transfer).
- **REACH ordering**: the rank of p-values barely matches the confidence rank (overlap about 0.09). **Bundling** the top-500 confidence genes (4 cells per group) moves the overlap only to 0.098 and lowers n_pred 1.7%. Abandoned. **[added]** Likely reason: the Wilcoxon statistic grows with expression level as well as with the shift, so expression decides the order more than the predicted fold change does.
- **Source-agreement pb weighting** (potato gratin, 0.1408): worse (MSE 0.957 → 0.969, about a quarter of the MSE gain lost at equal energy). LOCO said it was right, so LOCO's direction was wrong. **[added]** The build needed three symbol/Ensembl fixes first; a residual bug in the agreement values has not been ruled out.
- **[corrected] Donor SVD-4 switched off on the pb side** (posterior wall, 0.1261): much worse on both PDS (0.818 → 0.775) and MSE (0.933 → 0.956). The four components that the donor SVD strips hold about 68% of the Orion sources' energy (6% for K562) and do **not** transfer to A/B/C; putting them back hurts. Stripping them is correct. Production keeps DONOR_SVD_K = 4 (env `V11_DONOR_SVD_K`, default 4). LOCO predicted the opposite, its second miss.
- **CPM-side amplitude**: moved MSE and REACH in opposite directions. Not adopted. **[added]** An earlier uniform CPM amplitude of 1.2 broke NMAE.
- **[added] Amplitude past the kink** (komugiko): pb amplitude 0.30–0.32 with rho saturated at 1 gave MSE 0.989, worse than 0.975 at amplitude 0.2. Past `B = claim` every extra unit of energy is charged in full.
- **GSE314342 CD4+ T cells** as a fourth vote source: parked. **KOLF2.1J**: download blocked. **LINCS L1000 shRNA** (figshare): integrated, passes self-consistency but has chance-level held-out sign accuracy. Parked.
- **LOCO item 1 measures** (raw squared-error `mse_proxy`, and aggregate centred cosine `c_agg`): both disagreed with the leaderboard on the magnitude and on the agreement-weighting questions. Use LOCO only as a hint. Decide with the leaderboard. **[added]** A plausible cause: HCT116 and HEK293T come from the same platform, so holding one out and predicting from the other is much easier than predicting A/B/C.

### 2.5 Standing rules (from `CLAUDE.md` and the user)
- **One variable per real-leaderboard submission.** No bundling of changes.
- Keep rebuild recipes and sha256 for every submission in `reports/self_best_checksums.md`.
- Never pickle. Use parquet, zarr, or h5ad. Data under `data/raw/` is never committed.
- Deterministic seeds: use `numpy.random.default_rng(seed)`. Seeds are recorded per build.
- Centred evaluation for any cosine (across-target mean subtracted).
- Submissions use `vcc submit <file> -m "<model name>"`. **Never** `-d`.
- The daily submission allowance is limited. Check with `vcc whoami` ("ready to submit").

### 2.6 How the MSE term works, and what it implies **[added]**
This is the part of the scoring that took longest to understand and that produced the largest single gain.

**Formula (per context).**
```
N_p   = (1/G_p) * ( ||bhat_p - b_p||^2  -  rho * min(Chat_p, C_p)  -  C_p )
D_p   = (1/G_p) * ( ||b_p - b_ctrl||^2  -  C_p  -  C_ctrl )
MSE   = sum_p N_p / sum_p D_p
rho   = min(1, B / claim),   claim = sum_q (1/G_q) * min(Chat_q, C_q)
B     = across-target spread of the submitted pseudobulk profiles
```
`Chat_p` is the delete-one-cell jackknife of the submitted cells; `C_p` the same for the reference cells.

**Consequences.**
1. The total correction a submission receives is `min(claim, B)`.
2. While `B < claim` (`rho < 1`), the correction equals `B`, which cancels the squared size of the target-specific prediction. The numerator is then linear in the prediction: larger amplitude along a positively aligned direction keeps helping.
3. At `B = claim` the refund stops. Beyond it, extra energy is charged in full. With our alignment, any step past the kink loses.
4. `claim` is limited by our own cells' jackknife variance, and separately by `C_p`. The emitter's cells are under-dispersed (`Chat/C` about 0.48), so our `claim` was set by `Chat`.
5. `Chat_p` is a scalar summed over all genes. Genes below 5 CPM in control are never DE-tested, so raising their cell-to-cell variance raises `Chat_p` without touching any DE metric. That is the untested-gene collapse.

**Evidence, all from the real leaderboard.**
- Pseudobulk norm 13.5 → 18.4 → 21 → 24 improved MSE nearly linearly.
- Four pairswap submissions changed `Chat` by up to 3× and left MSE at exactly 0.957: the correction was already `B`-limited.
- komugiko went past the kink and got worse.
- doctorpepper raised `claim` by 1.71× with the collapse and raised amplitude by 1.386×: MSE 0.957 → 0.933, DE metrics unchanged.

**Numbers.**

| quantity | A | B | C |
|---|---|---|---|
| B, fire oneday black (m = 1) | 0.0941 | 0.0892 | 0.0911 |
| claim, fire oneday black | 0.1116 | 0.1244 | 0.1277 |
| B/claim, fire oneday black | 0.843 | 0.717 | 0.714 |
| B, k=100 collapse, m = 1.386 | 0.1805 | 0.1707 | 0.1749 |
| claim, k=100 collapse, m = 1.386 | 0.1898 | 0.2164 | 0.2198 |
| B/claim, doctorpepper | 0.951 | 0.789 | 0.796 |

- `B` scales as `m^2` (fitted exponent 1.99–2.00).
- Collapse sizes on 20 targets in context A: 2-cell pairs raise `claim` 1.01×, k=20 1.13×, k=100 1.71×. On the otafuku base, k=200 puts every target at or above `C_p` (`claim` ×1.23 over k=100); k=400 adds nothing, because `claim` is then capped by `C_p`.
- Rule for the amplitude: `m_ctx = sqrt(0.95 × claim / B(m=1))`. A top team's notes describe the same target of 0.95 for the same ratio (§2.8).

**Headroom.** With k=200 and per-context m the remaining gain is about 0.01 raw MSE (Overall +0.002). After that this lever is spent: the cap is the reference's own sampling noise, the same for every team.

**What the top team's 0.638 implies.** They cannot be inside the refund region at that value; they are past the kink with a prediction that is truly aligned. Rough estimates, from our own numbers and the spec's statement that true across-target spread is about 3× the sampling noise:
- our target-specific energy is already about 13% of the true energy (amplitude ratio about 0.37);
- our energy-weighted centred cosine with the truth is about 0.06–0.07;
- theirs has to be about 0.6.

These are inferences, not measurements. They say that the remaining MSE gap is alignment on the high-energy part of the response, not amplitude.

**Pseudocount sweep (pb amp 0.2), for reference.**

| build | pb direction | per-target norm | rho A/B/C | norm | MSE | gain per unit norm |
|---|---|---|---|---|---|---|
| socho | pc 1e6 | pc 1e6 | 0.21/0.18/0.18 | 13.5 | 0.9869 | 0.0011 |
| mugi-cha | pc 3e5 | pc 3e5 | 0.49/0.41/0.41 | 18.4 | 0.9749 | 0.0015 |
| initial_d | pc 1e5 | pc 1e5 | 0.68/0.57/0.57 | 21 | 0.9689 | 0.0016 |
| hybrid (mamadooru) | pc 1e6 | pc 1e5 | 0.55/0.47/0.48 | 21 | 0.967 | 0.0017 |
| fire oneday black | hybrid + agreement vote | × 1.15 | 0.84/0.72/0.71 | 24 | 0.957 | 0.0019 |
| potato gratin | + agreement weighting | same energy | — | 24 | 0.969 | 0.0014 |

Same direction, different per-target norms: 0.0011 vs 0.0017. How energy is split across targets matters a great deal.

### 2.7 Decision protocol and gates **[added]**
Before a build:
- State the single variable, the base it is compared with, and the predicted range for each metric that should move. State which metrics must stay identical.
- For pseudobulk-only changes: PDS and MSE decide. DE metrics should not move beyond noise.
- For emission-only changes that preserve group sums: PDS, MSE and NMAE must be identical to the base. Any difference is a bug.

Gates on a rendered build (the run should stop, not just print):
- `pb max diff = 0` for any post-render step that claims to preserve sums.
- Mean-of-CPM cosine against the pre-step counts ≥ 0.9999 for emission-only steps.
- `B/claim ≤ 1.0` in every context, aiming at 0.95. If one context exceeds it, lower m for that context and re-render only that context.
- Diff-space cosine: median ≥ 0.98 and at most 10 targets per context below 0.9. (A single-target minimum is too strict; it stopped a good build once.)
- n_pred change under 2% for steps that should not touch calls.

After the result: compare with the pre-registered ranges, record hit or miss, and say what the miss means for the model of the metric. Several advisor predictions have missed (the kink amplitude before the collapse existed, JAC after pairswap, the agreement weighting, the donor SVD, REACH after the neighbour cap). Predictions about MSE under the §2.6 model have held since doctorpepper.

### 2.8 Digest of top teams' public method notes **[added]**
Collected by the user from leaderboard entries. None of this is verified by us; scores are known only for the entry in §1.5.

Sources they name: K562 GWPS (Replogle 2022), X-Atlas/Orion HCT116 and HEK293T, CD4+ T-cell CRISPRi (Zhu 2026), KOLF2.1J iPSC (PC-cleaned), HipSci iPSC, VIPerturb-seq K562 (Zenodo 18460279), LINCS L1000 consensus signatures, VCC 2025 H1 training data (for calibration). One team states that all 300 validation targets have a measured response in at least one source. We use three sources.

Techniques, with our status:

| technique | their description | our status |
|---|---|---|
| Refund ratio target | emitter solves bulk amplitude so the sampling-refund ratio lands on 0.95 | done (doctorpepper), same target |
| Carrier cells | a fraction of cells carries the bulk shift; fraction raised when the target is out of reach | we use the untested-gene collapse for the same purpose |
| Per-target amplification | bounded by each target's predicted signal strength; uncovered targets not amplified | not done; we amplify uniformly |
| Agreement allocation | bulk amplitude × `A^1 × m^-0.875`, clip [0.33, 3], A = mean pairwise cosine of sources, m = debiased source magnitude; DE moment left unallocated | our version (A^0.75, clip [0.5, 2], three sources) made MSE worse |
| Target-expression gating | named by two teams | not used; survey done (§5.1) |
| Cis prior beyond 2 kb | cap at −0.22 (2–10 kb) and −0.12 (10–50 kb), calibrated on H1; 505 pairs | done (otafuku), no measurable effect for us |
| Shrinkage | James–Stein with a \|z\| gate; garrote with true SE for CD4 | ours is pseudocount shrinkage plus z-ramp |
| Common-mode removal, PC refinement | named by several | ours: anti_share 0.75, donor SVD-4, control-cov k=20 |
| Mean-preserving spread | 50% zero / 50% doubled on the top 40% of genes | our pairswap; net negative for us |
| Confidence split | 4-cell pooling on the top 20% DE genes, DE amplitude 1.2 | our bundling test did not move the order |
| Rank-class DE calibration | top 5% × 0.64, bottom 70% × 1.18 | not tried |
| Amplitudes | bulk about 0.8, DE about 1.2 | ours: bulk 0.2 × 1.15 × 1.386 ≈ 0.32, DE 0.6 |
| Local validation | sealed folds on H1 and Jurkat public data | ours: none that agrees with the leaderboard |
| Retrieval / neural | ESM-2 response memory, a pretrained virtual-cell model | not pursued |
| KnockTF / MSigDB sign constraints | affects 13 targets | not pursued |

### 2.9 Earlier rejected lines, for completeness **[added]**
From the advisor's record; the ledger has the details. Do not retry these without a new reason.
- Six-source vote: the essential-gene screens cover 0 of the 300 panel targets.
- H1 as a vote source: covers 25 of 300.
- CD4 (GSE314342) as a fourth source, and as a context-A-only pseudobulk source.
- H1 assay transform: two of three variants only reproduced the shared response; the third cannot change a sign.
- SVD deflation beyond the current setting; K562-primary weighting (v4); REACH budget; ridge transfer (symmetric and asymmetric); anti-share on the full delta; qmatch; bound_anchor; sigma injection; Gram ridge whitening of the pseudobulk; co-expression fallback for uncovered targets.
- Call-count reduction by changing means: hard cap, CPM zeroing, tilt scaling, floor coefficient, exact-moment emitter. All damaged PDS or NMAE.
- The full H1 harness: killed repeatedly by memory pressure. Only a render-free sign-accuracy check on H1 is usable, and only for changes to how the delta is built.

---

## 3. Current codebase and environment

### 3.1 Layout
```
configs/                 canonical_genes.yaml, datasets.yaml, cell_lines.yaml
data/external/           vcc_2026_controls/ (challenge controls), ensembl_gtf/ (GENCODE 110 GTF),
                         ensembl_gene_positions/ (GRCh38 table), depmap, dorothea, tf_lists
data/processed/          orion, replogle, vcc2025 pseudobulk.parquet and noise_model.parquet (canonical 18,102 axis)
data/interim/            D matrices (.npy), candidate h5ads (~19 GB each), logs in _logs/, prep temp in _preptmp/
reports/                 self_best_checksums.md (master ledger), instructions_log.md, loco_*, candidate_x_build.md,
                         neighbour_pairs_2_50kb*.csv, promoter_neighbour_pairs.csv, etc.
scripts/                 ~250 scripts (see below)
src/vcc2026/             harmonize/genes.py (resolve_active_axis, load_symbol_to_ensembl_reference), io, etc.
virtual_cell_challenge_handover.md   this file
```

### 3.2 Main scripts
| script | role |
|---|---|
| `build_vcc_submission_v11_topline.py` | builds the D matrices. Env flags: `V11_WEIGHTS=ratio`, `V11_WEIGHTS_RATIO=3:1:1`, `V11_NO_STRUCT=1`, `V11_SHRINK=0.6`, `V11_ZRAMP=1`, `V11_LFC_CLIP_MULT=1.0`, `V11_PSEUDO_COUNT=300000`, `V11_VOTE_AGREEMENT_SHRINK=0.5` (or 0), `V11_DONOR_SVD_K` (default 4), `V11_REPORT_NORM_STAGES`, `V11_ABLATE_ONLY=1` (save D only, no render). Output tag built from the flags. |
| `apply_promoter_override.py` | `V11_TAG_IN=<tag>` → writes `<tag>_prom.npy` (66 pairs, 2 kb rule) |
| `build_voteagree_punchnorm_and_norm13.py` | pb D: `build_D_pb_voteagree_punchnorm(ctx)` (anti_share 0.75, rescale to 1.15 × initial_d norm); `PB_RATIO = 0.2/0.6` |
| `build_v11_dualmoment_render.py` | `render_context` (the emitter), `control_moments`. Calls `dual_moment_emitter` |
| `dual_moment_emitter.py` | `dual_moment_counts`, `desired_profile`, `control_moments_from_ntc` |
| `collapse_test_contextA.py` | `collapse_untested` (k-group collapse), `chat_and_breakdown`, `cosine`, `cpm_mean_profile` |
| `neighbour_pairs_2_50kb.py` | GTF TSS pairs 2–50 kb |
| `neighbour_2_50_prepare.py` | Orion real-sign gate, caps, writes `v11_D_final_*_nb50.npy` and `v11_D_pb_*_nb50.npy` |
| `neighbour_build.py` | **current base render**: doctorpepper/otafuku recipe (pb × PB_RATIO × M, untested collapse, CPM from `_nb50`) |
| `slotA_k200_build.py`, `slotA_k200_retryB.py` | k=200 variant with per-context m (`MCTX`), gate stop on B/claim > 1; retry script re-renders one context (`ONLY_CTX`) |
| `slotB_reweight_build.py` | pb norm reweighting w = (n/median)² (energy-normalised), k=100, M=1.386. **Not run yet.** |
| `diag_nb50_diffcos.py`, `diag_slotA_diffcos.py`, `diag_dsvd0_diffcos.py` | production-matched diff-space diagnostic (self-gene term included) |
| `candidate_x_build.py`, `donor0_build.py` | earlier variants of the same recipe (doctorpepper, posterior wall) |
| `loco_cagg_suite.py`, `loco_mse_proxy.py`, `loco_benchmark.py` | LOCO measures (not validated) |
| `donor_svd_removal_report.py`, `donor0_pre_render_report.py` | donor SVD diagnostics |
| `target_expr_survey.py` | control CPM of the 300 targets per context |

The **prep** command needs `TMPDIR` on the big disk (`/tmp` is a 13 GB tmpfs): `TMPDIR=/home/user/vcc/data/interim/_preptmp`.

### 3.3 Environments
- Python environments: `.venv` (main, via `uv`; run with `uv run --no-sync python ...`), `.venv-ce` (cell_eval2 and `pdex`; required for anything that calls `compute_de` or `jackknife_correction`). `pdex` lives only in `.venv-ce`.
- Install and sync via `uv sync` and `pyproject.toml`. Don't `pip install` ad hoc.
- **Machine:** WSL2 Linux, 25 GB RAM, 48 GB swap, 1 TB disk (about 630 GB free at last check). No GPU is used anywhere in the pipeline.
- **[added]** The host is a Japanese-locale Windows PC with 31.5 GB of physical RAM. WSL limits are set in `C:\Users\<user>\.wslconfig` (`memory=26GB`, swap 48 GB). WSL has crashed under memory pressure before; after a crash, `wsl --shutdown` from PowerShell and restart.
- **vcc CLI:** `/home/user/.local/bin/vcc` (uv tool `vcc-cli`). Credentials come from `VCC_TOKEN` (inline per command). Profile name `default`, endpoint `https://virtualcellchallenge.org`.

### 3.4 Current best and how to rebuild it (otafuku sauce, 0.1473)
Chain:
1. D matrices (pc = 3e5, vote agreement 0.5, promoter override):
   ```
   V11_WEIGHTS=ratio V11_WEIGHTS_RATIO=3:1:1 V11_NO_STRUCT=1 V11_SHRINK=0.6 V11_ZRAMP=1 \
   V11_LFC_CLIP_MULT=1.0 V11_PSEUDO_COUNT=300000 V11_VOTE_AGREEMENT_SHRINK=0.5 \
   RENDERER_CTRLCOV_SOLVER=svds V11_ABLATE_ONLY=1 uv run --no-sync python scripts/build_vcc_submission_v11_topline.py
   V11_TAG_IN=ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5 uv run --no-sync python scripts/apply_promoter_override.py
   ```
   The `_prom` files used by pb D come from the same run.
2. Neighbour cap: `.venv-ce/bin/python3 scripts/neighbour_2_50_prepare.py` (needs `reports/neighbour_pairs_2_50kb.csv` from `neighbour_pairs_2_50kb.py`).
3. Render: `.venv-ce/bin/python3 scripts/neighbour_build.py` (about 1 hour; prints per-context B/claim, n_pred, diff-cos).
4. Diagnostic: `.venv-ce/bin/python3 scripts/diag_nb50_diffcos.py`.
5. Prep (detached, see §4.2): `TMPDIR=... vcc prep <h5ad> -g data/external/vcc_2026_controls/gene_names.csv --perts data/external/vcc_2026_controls/pert_counts.csv -o <name>.vcc`
6. Submit: `VCC_TOKEN=... vcc submit <name>.vcc -m "<model name>"`

The otafuku sauce package has sha256 `a8df046b…4deb2` (`pred_nb50.vcc`, entry `c5b0hdrajI58ydPa0qDn`).

Current candidate (not submitted): slot A, `slotA-k200-m-perctx` directory, `pred_slotA.vcc` sha256 `8df91938…c19bdf`.

**[added]** Timing per candidate on this machine: render about 1 hour, prep about 30 minutes, upload about 12 minutes. Two candidates a day fit only if they run back to back and nothing waits on a reply. Give builds a rule for proceeding on their own when the gates pass.

---

## 4. Operational pitfalls (learned the hard way)

### 4.1 Memory and disk
- `vcc prep` on a 360k-cell prediction needs about 57–62 GiB of RAM through swap on this 25 GB box. The estimate is from `vcc-cli`'s `sizing.py`: `2.2 × (bytes_per_nnz × nnz / 2^30) + 2`, with 12 bytes per nonzero once nnz exceeds 2^31. It's a sparse dtype-cast copy, not a dense expansion.
- DE on the full panel: batch targets in groups of 60 (`BATCH_TARGETS`) or it swaps into the ground.
- Never hold all six pc-variant genome-wide pseudobulks in memory at once. That drove the box to 41/48 GiB swap and was killed.
- Keep disk under control. Candidate h5ads are about 19 GB each. The rule: keep the post-render (and, when kept, pre-collapse) counts for the current self-best until replaced, and delete intermediates after a successful submit.
- **[added]** Never run a render, a prep and a LOCO job at the same time. The LOCO suite was OOM-killed (exit 137) when it overlapped with a build. A dense SVD over all genome-wide targets does not fit; subsample targets (2,000, stratified by effect size) first.

### 4.2 Background jobs
- **The harness reaper kills idle background shells under memory pressure.** Launch long jobs with `nohup ... & disown` (detached), then poll them from an active foreground command (`until grep -q ...; do sleep 30; done`). A run that is only `run_in_background` and left idle has been reaped twice.
- Foreground commands time out at 600 s and turn into background tasks. Use `timeout` and explicit polling.
- Don't use `pkill -f <pattern>` when the pattern appears in your own command line. It kills your shell. Use `ps aux | grep` and `kill <pid>`.
- **[added]** Fallback if the reaper still interferes: the user runs `vcc prep` by hand in a separate WSL terminal under `tmux`, with Claude Code idle.

### 4.3 Bugs we hit (check these first in any new code)
- **Symbol vs Ensembl.** `gene_names.csv` and `pert_counts.csv` are symbol-keyed. The canonical axis (`resolve_active_axis`, 18,102 genes) is Ensembl. Remap with `load_symbol_to_ensembl_reference`. Passing the symbol axis as `local_genes` gives all-zero output that looks like real coverage.
- **Self-gene term.** Any diff-space or desired-profile check must replace the target's own gene entry with `self_log2fc` before computing the profile. Without it, cosines fall for strongly knocked-down targets.
- **Pseudocount in log ratios.** A 1e-9 pseudocount in `log2((cpm+ε)/(ntc+ε))` turns a zero-count observation into a delta near −33 for genome-wide targets with few cells. Use the absolute pseudocount blend (`shrink_cpm_toward_control`, pc = 1e5 or 3e5).
- **Leftover `f`-variable NameError** in some diagnostic scripts runs after the numbers print. The numbers are real; the report file is not written. Check the log.
- **Negative sign check.** `pairswap` and `collapse` never change pseudobulk sums. `pb max diff = 0` is the sanity check.
- **`gene_names.csv` symbol axis vs `canonical` Ensembl axis** appears in `donor_svd` too. Donor SVD runs per source over the target list and the symbol axis.
- **[added] Full-profile cosine hides failures.** A cosine of 0.9999 between full profiles can coexist with a collapsed delta for small-effect targets. Always check in diff space (profile minus control).
- **[added] Scaled vs raw.** The leaderboard shows the scaled value on top and the raw value below it. They have been confused in reports before.
- **[added] Low-count collapse arithmetic.** For a gene with mean count μ per cell, grouping k cells raises the variance from μ to μ(1 + (k−1)μ). Pairs do nothing for genes below 5 CPM (μ < 0.25); that is why k has to be 100 or more.

---

## 5. Open problems and next steps

### 5.1 Current bottlenecks
- **[corrected] MSE near 0.93 and PDS near 0.82.** MSE falls linearly with pb × m while `B/claim < 1`; about 0.01 of that is left (§2.6). **PDS does not respond to magnitude** (it is a per-target cosine). PDS has moved only with changes to the pseudobulk *direction* (shrinkage level, common-mode removal, the agreement vote), and has not exceeded 0.820.
- **Alignment on the high-energy part of the response [added].** Estimated energy-weighted cosine about 0.06–0.07 against about 0.6 for the top team (§2.6). This is the main gap. We do not yet know which targets or genes we are missing.
- **[corrected] n_pred vs real.** Production calls about 6,100 significant genes per target. `n_real` is not observable; the working estimate is 50–240 for a typical target with a heavy tail (the FID loss at 750 calls and the partial recovery at 1,400 imply some targets above 1,000). The harness reproduces only about 7–8% of the calls. This is unexplained. JAC cannot rise while we over-call by this much, and it also did not rise when we cut calls to 750, so our choice of *which* genes to call is close to random with respect to the reference.
- **REACH ordering.** The p-value rank barely tracks the confidence rank (overlap about 0.09). Bundling doesn't fix it. Something upstream of the counts sets the p-value order (most likely expression level, §2.4).
- **Ground truth is held out.** Every decision is a real-leaderboard test. The local harnesses and LOCO have disagreed with the leaderboard repeatedly, so trust the leaderboard.
- **Target expression is not used by the pipeline.** Among the 300 targets, 1–2 have control CPM < 1 in A and B, 5–6 are below 5 CPM, and 70–72 below 20 CPM. S100A11, VIM, KIF21B, PSMB9 and EEF1A2 change expression strongly across contexts. Whether the pipeline should use target expression is an open question.
- **Clip bound.** About 4% of genes per target sit at the context clip bound (median 650–790 entries per target). Whether that is a problem is unknown.
- **[added] Flat per-target energy.** Max/median pseudobulk norm is 1.5. With `B` pinned at the cap, how the fixed energy is split across targets is the most sensitive remaining pseudobulk choice (§2.6, last table).

### 5.2 Queued or pending
- **Slot A** (k=200 collapse, otafuku base, per-context m = A 1.54, B 1.595, C 1.68): built, gates pass (B/claim 0.95 / 0.95 / 0.97, diff-space median 1.000), prepped, **not submitted**. Needs a model name and a submission key from the user. **[added]** Pre-registered: MSE 0.918–0.926, PDS 0.818 ± 0.003, DE metrics as otafuku. If it lands, it becomes the base.
- **Slot B** (pb norm reweighting w = (n/median)², energy-normalised, k=100, M=1.386): script ready, pre-build numbers computed (90/10 percentile ratio 1.64, above the 1.3 cutoff; no weight hit the clip). Not built. Run after slot A is submitted. **[added]** Pre-registered: PDS 0.818 ± 0.002, MSE 0.920–0.945, DE metrics unchanged. MSE below 0.930 means the current norm order is informative, so raise the exponent next. MSE above 0.936 means it is not, so switch the allocation signal (target expression, source coverage). Compare with otafuku (0.933), not with slot A.
- **Signal-strength table** (per-target effect size after removing noise, against pb norm): not done. Needs per-source z-scores, which are not in a cheap form.
- **Validation datasets** (item D): the Nadig et al. Jurkat/HepG2 essential CRISPRi set is already listed in `configs/datasets.yaml`. Replogle 2022 (GEO GSE146194) has K562 and RPE1 but no Jurkat. Not downloaded. **[added]** Purpose: held-out lines in the same cell types as contexts A and B, for validation only, never as a prediction source.
- **Production rehearsal:** the k=200 build's gates stop the run before concatenation, and m is re-derived from measured B and claim. Still manual: context re-renders, prep, and submission. A single prep-and-submit script is the next step.
- **[added] Unanswered requests.** The K562 audit numbers (`reports/gwps_raw_audit_and_replicate_check.md`: math audit, GWPS vs essential replicate cosine, GWPS vs Orion by effect-size quartile) were requested several times and never reached the advisor. The count of targets by number of covering sources (0/1/2/3) was reported to the user but is not in this file.

### 5.3 Hypotheses not yet tested
- Using the **target gene's own control expression** to scale the pb amplitude or to gate the vote (low-expression targets get no amplification). Survey done, rule not defined.
- **Per-target norm from source signal strength** instead of the fixed 1.15 × initial_d norm: needs the signal-strength table above.
- **K=4 vs K=8 donor SVD** (K=8 was cancelled: components 5–8 hold about 0.8% of energy).
- **Why n_pred is about 25× the real count**, and whether the dispersion, not the mean, drives the REACH gap.
- **Re-rendering the pre-collapse counts** of otafuku sauce, so the k-variants can be compared on identical base counts (currently only post-collapse counts are kept).
- **[added] No amplification for thinly covered targets** (0–1 sources), as one top team does.
- **[added] Per-target norms from a lighter pseudocount** (pc 3e4 or 1e4) with the direction unchanged. The trend 1e6 → 1e5 was strongly positive.
- **[added] The opposite of agreement weighting.** By linearity of the numerator, potato gratin's loss says the low-agreement targets carried more gain per unit energy. Check for a bug in the agreement values before reading anything into this.
- **[added] Calling nothing for targets with an empty reference set.** Each such target scores JAC = 1 if we emit pure control cells (about +0.0015 Overall each, at most 5 per context), and costs about 0.0009 if the guess is wrong. Needs a predictor for "no response"; unexpressed target genes are the first candidate (only 1–2 per context below 1 CPM, so the ceiling is small).
- **[added] Rank-class calibration of the DE amplitude** (top 5% × 0.64, bottom 70% × 1.18): a CPM-side single variable aimed at NMAE.
- **[added] More sources, properly cleaned.** Earlier attempts added sources raw. The top teams clean each one (PC removal, soft-thresholding) and weight by agreement. Without a trustworthy local measure this costs one leaderboard slot per source.

### 5.4 Plan for the final test (D/E/F) **[added]**
There is no feedback on the final contexts. The recipe must be frozen and mechanical before 2026-10-22.

Parameters that are derived by rule and carry over as they are:
- collapse size k (smallest k that puts at least 90% of targets at `Chat_p ≥ C_p` on a 20-target test);
- per-context `m = sqrt(0.95 × claim / B)`, re-derived from the rendered cells, with an automatic re-render of any context above `B/claim = 1`;
- the `C_p` stand-in from 400-cell control groups;
- the NTC-guide clip bound per context;
- promoter (≤ 2 kb) and neighbour (2–50 kb) pairs, recomputed from the GTF for the new 300 targets, with the Orion sign gate.

Parameters that were tuned on the validation leaderboard and need a decision on how to set them for unseen contexts (default: keep the validation value):
- pseudobulk amplitude 0.2 and CPM amplitude 0.6, norm × 1.15;
- pseudocounts (direction and per-target norm);
- `anti_share` 0.75, donor SVD K = 4, control-cov k = 20, vote weights 3:1:1, agreement shrink 0.5, z-ramp settings.

Things that change with a new target panel:
- source coverage (271 of the 300 validation targets are in K562 GWPS; the new panel will differ), and the rule for uncovered targets;
- the symbol/Ensembl mapping for the new target list;
- the file contract (`pert_counts.csv`, manifest partition and panel name).

Rehearsal checklist (target 2026-10-15):
1. One command from the three control files and the target list to a prepped `.vcc`, with gates that stop the run.
2. Reproduce the current base from a clean state and match its sha256, or explain every difference.
3. Time the whole chain for three contexts and write the schedule for 10-22 → 11-05, with at least two spare days.
4. A written fallback for each failure seen so far: reaper kill during prep, OOM, one context failing the `B/claim` gate, WSL crash.
5. Decide in advance what is submitted if nothing better than the current base exists on 11-01.

### 5.5 Suggested order of work **[added]**
1. Submit slot A (sure, small). Make it the base if it lands in range.
2. Slot B and its follow-up: find an allocation signal for the fixed pseudobulk energy. This is the largest unexplored pseudobulk lever.
3. Finish the rehearsal (§5.4). It outranks every experiment after 10-15.
4. Build a validation set that agrees with the leaderboard (Jurkat and RPE-1 public data as held-out lines; check that it reproduces at least the potato gratin and posterior wall outcomes) before spending slots on source expansion.
5. Leave REACH and FID emission tricks alone unless a new mechanism appears; four attempts have been neutral or negative.

---

## 6. Quick-start for a new collaborator
1. Read this file, then `reports/self_best_checksums.md` (the last ~300 lines cover the current line).
2. Check the account: `VCC_TOKEN=<your token> vcc whoami` should print "ready to submit".
3. Confirm the current self-best file is on disk (`pred_nb50.vcc` in the nb50 build directory) and its sha256 matches §3.4.
4. Don't rebuild anything expensive until you have a single-variable hypothesis and a pre-build report with the metrics in §2.2.
5. Launch long jobs detached and poll them actively (§4.2). Keep the heavy jobs sequential.
6. **[added]** Write the predicted range for each metric before you submit (§2.7), and log every instruction you receive in `reports/instructions_log.md`.

---

## 7. Statements to verify against the repo **[added]**
The advisor wrote the additions from chat history without repo access. Check these before relying on them.

1. **K562 source.** §2.1 says a bulk-file reconstruction "was rejected". The advisor's record says the K562 source in use *is* the reconstruction from the 374 MB `K562_gwps_raw_bulk_01.h5ad` (`replogle_k562_gwps_bulk_delta.parquet`, read by `load_gwps_bulk_k562`), covering 271 of 300 targets, and that the 65.8 GB single-cell file (Figshare+ item 20029387) was never downloaded. State which is true, and what was rejected.
2. **Pseudobulk direction pseudocount.** §3.4 builds D with pc = 3e5. Mamadooru's hybrid used a pc 1e6 direction with pc 1e5 norms. Confirm which pseudocount the current pseudobulk direction comes from.
3. **K562 vs Orion agreement.** An early figure of 0.0036 for the same-target cosine between the K562 source and Orion was never re-measured by effect-size quartile. If K562 carries weight 3 on a near-zero agreement, that matters.
4. **§1.4 values for mamadooru's JAC** and the pc-sweep rho values are from memory of screenshots and one table; the ledger is authoritative.
5. **Dates in §0.1** and the "final scores not shown" statement: confirm on the official site.
6. **Top-team notes in §2.8** are second-hand summaries of public leaderboard descriptions.
7. **The inferred quantities in §2.6** (energy fraction 13%, cosine 0.06–0.07, top team 0.6) are back-of-envelope estimates.
