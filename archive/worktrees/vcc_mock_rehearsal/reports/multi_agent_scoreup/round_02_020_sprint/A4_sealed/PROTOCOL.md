# A4 Sealed Validation Protocol — `a4-sealed-v1` (Round 2, 0.2-sprint), written 2026-10-17

Status: pre-registered **before any real data or model result was seen**. Every rule below is implemented in
`a4sealed/` (constants in `a4sealed/common.py`). Code was tested on synthetic data only (`tests/`).
The split manifest is NOT frozen yet: it is written by `freeze_split.py` once A3's registry exists. When it is
frozen, `freeze_split.py` records the SHA-256 of this file and of every code file, so a later edit is detectable.
Labels: VERIFIED = checked by code/test in this directory; UNVERIFIED = not checked; ESTIMATE = judgement.

## 1. Inputs (A3 contract, ROUND2_BRIEF)
`A3_data/pb/<context_id>.npz` with `targets, genes(18533, gene_names.csv order), lfc, dcpm, ctrl_cpm, detected,
n_cells` (NaN only where `detected` is False); `A3_data/source_registry.yaml`; `A3_data/SHA256SUMS.txt`.
Optional extras used if present: `total_umi` (per target; enables the production pseudocount), `guide_ids`
(per target, `;`-joined; enables the guide-leakage check), `ctrl_basis` (k x G control PC basis; enables Safe's
control-covariance deflation). A context is eligible only if its registry QC/provenance status contains `PASS`
(and not `FAIL`) and its npz matches SHA256SUMS. Role strings containing `train` / `eval` (or `both`/`any`/`all`)
decide whether it may be an input / a held-out fold (`--assume-roles both` overrides, recorded in the manifest).
Large matrices are memory-mapped read-only from uncompressed npz (R5); a compressed npz falls back to a full load.

## 2. Folds (entire-context hold-out)
| fold | held-out context (truth) | cell-line group excluded from inputs |
|---|---|---|
| F1 | K562-like: first eligible K562 context by priority replogle-GW > replogle-essential > nadig > other | ALL K562 contexts |
| F2 | HCT116 (Orion) | all HCT116 |
| F3 | HEK293T (Orion) | all HEK293T |
| F4 | RPE1 (Replogle essential), if eligible | all RPE1 |
Inputs of a fold (`train_contexts`) = every eligible training-role context whose normalised cell line
(upper-case alphanumerics) differs from the held-out one. Two contexts of the same line for F2-F4, a tie in the
K562 priority, or fewer than 3 folds -> `freeze_split.py` stops (exit 3, human decision; `--fold-map` resolves).
A fold is never re-assigned after freezing.

## 3. Target-block split (declared before data)
- Shared targets = non-control symbols (`non-targeting`, `ntc`, `control`, ... excluded) with a row
  (`n_cells >= 1`) in **>= 2 eligible contexts**.
- `u = int(sha256(symbol.strip().encode("utf-8")).hexdigest()[:16], 16) / 16**16` (no salt).
  **test: u < 0.20; val: 0.20 <= u < 0.40; train: u >= 0.40** (expected 20/20/60 %; VERIFIED within 1 % on
  20,000 synthetic symbols). The split is global: a target has the same split in every fold and context.
- Evaluation targets of fold f and split s = members of s that have `n_cells >= 25` in the held-out context
  and a row in >= 1 input context of f (VCC-like: a panel target always has some source data).
- Use: **train** = the only targets allowed as training labels (any input context). **val** = may be used as
  validation labels inside input contexts (model selection by the modelers) and, on the held-out context, ONLY
  by A4 for the single global alpha (section 8). **test** = gates only; never a label, never used for selection.

## 4. Gene mask
`gene_mask` = genes with `detected == True` in EVERY held-out fold context (one mask for all folds; stored as
indices + SHA-256 of the bool array). Per target, the own gene is removed from all metrics (`feat_i`); the
retrieval metrics additionally remove every evaluation target's gene from the feature set (`panel_feat`,
cell-eval2 `exclusion_scope="panel"`, issue #343). Genes whose truth is non-finite are dropped per row.

## 5. Leakage definitions (all counted by `data.audit_leakage`; the total must be 0 in every fold)
| type | definition |
|---|---|
| context | an input context is the held-out context or in its cell-line group |
| cell | any perturbed-cell-derived array of the held-out context reaches the predictor (only `ctrl_cpm`, `detected` and control-only extras are exposed), or a declared training label comes from the held-out group |
| target (label) | a test target (or val target) appears in the predictor's declared `label_pairs_used` in any context |
| guide | a guide id of the held-out context also occurs in an input context (needs `guide_ids`) |
| file duplicate | an input npz has the same input SHA-256 as the held-out context |
| content duplicate | an input context whose rows reproduce the held-out truth: median row Pearson of `lfc` over shared targets (>= 5; up to 200 sampled with a fixed seed) > 0.95 — catches renamed/re-processed copies of the same cells |
Allowed inputs: all rows (train/val/test targets) of input contexts as FEATURES — test targets' source responses
are model inputs, as in VCC; the held-out context's control summary (and optional control-only extras) for the
context embedding. Forbidden: any held-out-context perturbed row, any test/val target as a training label, any
held-out-context truth for model selection, the VCC validation leaderboard, forbidden sources (CD4/Marson, VIP
K562, hidden VCC truth, KOLF). Predictors must declare their training labels; under-declaration and direct data
access outside `FoldInputs` cannot be detected by code and are a Red Team review item.

## 6. Evaluation space, amplitude rule, blend
- Truth: `y = log1p(0.05 * CPM_t) - log1p(0.05 * CPM_ntc)`, `CPM_t = ctrl_cpm + dcpm` clipped at 0 — the
  VCC-like pseudobulk delta (log1p of CP50K, as read by `pds_cosine` / `expr_mse_unbiased_capped_norm`).
- Prediction: a log2 D (production D space). Rendered analytically on the held-out control:
  `CPM = ctrl_cpm * 2**D`, renormalised per row to the control total (production analytic bulk-match target),
  then the same `y` transform. An all-zero D row renders exactly 0.
- Amplitude rule (gate mode `ref`): before rendering, every candidate row is rescaled to the Safe-analog row
  L2 norm, because production `neighbors.pb_final` overwrites PB row norms with 1.15 x the CPM-side norm — Stage 1
  changes only the PB direction. Own-norm results are reported as `cand_own_amp` (diagnostic only).
- Blend: `D_pb(alpha) = (1-alpha) D_safe + alpha D_new'`, `D_new'` = D_new rescaled per row to ||D_safe_i||;
  the result is renormalised per row to ||D_safe_i||. alpha = 0 is Safe exactly (VERIFIED).

## 7. Metrics (per fold, on the fold's evaluation targets; `a4sealed/metrics.py`)
Centering (standing rule, memory note `centered-delta-transform-evaluation`): `center(X) = X - mean over the
evaluation targets` (per gene), applied to BOTH prediction and truth within the fold's evaluation set.
Zero-norm vectors have cosine 0. Per-target metrics are summarised by the **median** over targets.
| metric | definition | gate use |
|---|---|---|
| centered cosine | median_i cos(center(P)_i, center(T)_i) over feat_i | improvement |
| strong-quartile cosine | same, restricted to the ceil(N/4) targets with the largest TRUE raw norm ||T_i|| over feat_i (centering over the full set) | improvement |
| top-100 sign | per target, among feat_i genes with center(T) != 0, the 100 with largest |center(T)|: fraction sign(center(P)) == sign(center(T)); 0 counts as wrong | improvement |
| MSE proxy | `min_{s>=0} sum_i sum_{feat_i} (s P - T)^2 / sum_i sum_{feat_i} T^2` — ratio of sums (energy-weighted like the official sum N_p / sum D_p), ONE non-negative global scale per fold standing in for the per-context m; zero prediction = 1.0 | improvement (relative) |
| same-target retrieval | centered, PDS-style: d_ij = 1 - cos(center(P)_i, center(T)_j) over panel_feat; 0-based midrank of the true j=i; score 1 - rank/(N-1); mean over targets | not worse |
| PDS-like | identical but UNcentered (effects vs the real control) — mimics cell-eval2 `pds_cosine` vcc2026 profile: cosine distance, `rank_denominator="n-1"`, `tie_policy="midrank"`, `exclusion_scope="panel"`, `control_source="real"` (read from `.venv-ce/.../cell_eval2/metrics/discrimination.py`, `config.py`). Approximation: pseudobulk deltas from source-context truth, N = fold eval targets instead of the 300 panel | guard (-0.01) |
| NaN/Inf | count of non-finite entries in the raw predicted D | integrity |
| axis/mask exact | gene list + order == manifest, row targets/order == query, shape, gene-mask SHA-256 == manifest | integrity |
| leakage | section 5 total | integrity |
Diagnostics (reported, not gated): raw cosine, raw top-100 sign, unit-scale MSE, centered MSE, energy-weighted
cosine, top-1 rates, own-amplitude results.

## 8. Decision procedure, gates, alpha, STATE vs linear (`a4sealed/gates.py`, `a4sealed/evaluate.py`)
1. Verify the manifest SHA-256 and every npz SHA-256 (`evaluate.load_manifest/load_contexts`).
2. VAL split, all folds: Safe-analog and the candidate blended at alpha in {0.25, 0.5, 0.75, 1.0}.
   **Alpha rule**: eligible if integrity holds in every fold, PDS-like delta >= -0.01 in >= ceil(0.75 n) folds,
   median-over-folds delta of centered cosine >= 0 and of strong-quartile cosine >= 0, and median MSE relative
   reduction > 0. Choose the max median MSE relative reduction; within 0.005 of the best prefer larger median
   d centered cosine, then larger d strong-quartile, then larger d PDS-like, then the smaller alpha. None
   eligible -> alpha = None -> FAIL (Safe retained). One alpha for all contexts; frozen into plan.yaml.
3. TEST split at the selected alpha: **hard gates vs Safe-analog**, each in >= ceil(0.75 n_folds) folds
   (3 of 4; 3 of 3 if F4 is unavailable; < 3 folds = invalid evaluation):
   centered cosine d >= +0.15; strong-quartile cosine d >= +0.20; top-100 sign d >= +0.05;
   MSE proxy (safe - cand)/safe >= 0.20; same-target retrieval d >= 0 (1e-12 float tolerance);
   PDS-like d >= -0.01. Integrity gates (NaN/Inf = 0, axis/mask exact, leakage = 0) must hold in **every**
   fold (stricter than 3/4). Gates are counted per gate; the number of folds passing all gates jointly is
   reported too. alpha = 1.0 test gates are reported for information only.
4. STATE vs linear (`compare_state_vs_linear`): STATE only if its gates PASS, median-over-folds MSE proxy >= 10 %
   better than linear, median d centered cosine >= +0.05 over linear, resources fit, Red Team critical = 0;
   otherwise linear. If the chosen model's gates FAIL -> route STOP (both fail -> the PB route stops).

## 9. Reference predictors (`a4sealed/predictors.py`)
(a) `zero` — D = 0 (MSE proxy 1.0, PDS-like 0.5 exactly; VERIFIED).
(b) `mean_of_other_contexts` — gene-wise nanmean of contract `lfc` over every input context with the target;
uncovered target -> mean of covered rows; own gene 0.
(c) `safe_analog_v0` — the production PB direction chain re-implemented on source contexts:
sources -> (pseudocount) log2 delta, NaN -> 0, own gene 0 -> donor SVD-4 per source -> weighted sign vote with
source-agreement shrink 0.5, weights K562:HCT116:HEK293T = 3:1:1 renormalised over the available sources ->
own gene 0 -> [ctrl-cov deflation if `ctrl_basis`] -> clip(0.6 D, -3, 3) -> pb_final (anti-share 0.75, rescale to
1.15 x ||anti-share(CPM-side D)||, CPM side = same chain with pseudocount 1e5 and plain vote).
Parity of the re-implemented `donor_svd`, `combine_vote`, `combine_vote_agreement_shrink`, `anti_share` and
`pb_final` (empty 2-50 kb table) with the production functions: VERIFIED on random data (read-only import).

### Fidelity table — every known difference from production Safe (production-valcheck-v1)
| # | step | production | safe_analog_v0 | impact (ESTIMATE) |
|---|---|---|---|---|
| 1 | K562 source | K562-GWPS-bulk reconstruction (`load_gwps_bulk_k562`) | A3's K562 npz by priority (replogle GW first) | medium; different reconstruction |
| 2 | Orion sources | `pseudobulk.parquet` via `load_source_delta` (kd_quality pass/fail) | A3 npz (A3's own row filtering) | low-medium |
| 3 | target set for SVD / vote template / anti-share | 300 VCC panel targets | the fold's evaluation targets | low-medium |
| 4 | pseudocount | 3e5 (PB) / 1e5 (CPM) absolute, using `total_umi`, then log2(+1e-9) | same if npz has `total_umi`; else contract lfc (log2(+1 CPM)), flagged in `info.fidelity` | medium if missing |
| 5 | gene axis | symbol -> Ensembl -> canonical, unresolved zero-filled | native 18533 axis, undetected -> 0 | low |
| 6 | weights | 3:1:1 (all three present) | 3:1:1 renormalised; F1 = HCT116:HEK293T 1:1; F2/F3 = 3:1 | inherent to hold-out |
| 7 | ctrl-cov deflation k=20 | held-out (VCC) control cells, log1p CPM, top-20 right SVs (svds) | SKIPPED unless `ctrl_basis` provided | medium |
| 8 | z-ramp | on (zramp_inflation, keyed RNG) | SKIPPED (needs control cells / n_pred model) | medium on amplitudes, low on direction |
| 9 | NTC inter-guide bound clip (mult 1.0) | on | SKIPPED (needs control cells) | medium: caps large entries |
| 10 | promoter override (<= 2 kb, Orion sign gate) | on | SKIPPED (needs pairs table) | low (few genes / target) |
| 11 | 2-50 kb cap | on | SKIPPED | low |
| 12 | render / amplitude | stochastic cells, k=200 collapse, dual-moment emitter, m by B/claim 0.95, self-gene KD | analytic pseudobulk render, one optimal global scale in the MSE proxy, no self-gene KD | proxy only; official MSE has noise corrections |
| 13 | control used for render | VCC context control cells | held-out source context NTC mean CPM | inherent |
Steps 7-11 also apply to the CPM-side reference norm. Items 7-11 can be closed later if A3 supplies control-cell
extras; the analog is then re-labelled `safe_analog_v1` BEFORE any candidate is evaluated (never after).

## 10. Freezing
`freeze_split.py` (not run on real data in phase 1): verifies SHA256SUMS, reads only light arrays, applies
sections 2-4, writes `split_manifest.json` (sorted-key JSON: folds[{fold_id, held_out_context, train_contexts,
excluded_same_group, eval_targets{val,test}, n_eval}], targets{train,val,test}, gene_mask{indices,n,sha256,rule},
genes, split_rule, inputs incl. all hashes, code_sha256 incl. this file) and `split_manifest.json.sha256`, and
refuses to overwrite either. Nobody changes them afterwards; `load_manifest` rejects a modified manifest (VERIFIED).

## 11. Code and tests
`a4sealed/common.py` (constants, split hash), `data.py` (contract, memmap, fold inputs, eval space, leakage),
`metrics.py`, `gates.py`, `predictors.py`, `evaluate.py`; `freeze_split.py`; `tests/` (synthetic generator
`synth.py`; 34 tests: every metric incl. hand cases and the shared-response / target-gene-spike canaries, gate
thresholds and fold counting, alpha rule incl. ties and no-eligible, blend, STATE-vs-linear, freeze immutability /
tamper / SHA mismatch / ambiguity, memmap, contract NaN rejection, eval-space round trip, leakage canaries
(declared test label, smuggled held-out context, renamed duplicate copy, perturbed rows through the control door,
file duplicate), integrity failures, production parity, end-to-end: Safe vs itself FAIL, oracle PASS, cheater FAIL).
Run: `PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv/bin/python -m pytest -q -p no:cacheprovider
--basetemp=<scratch dir> tests/`. Real-data evaluation: run under
`systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G --` (brief resource rule).

## 12. Open points for the Coordinator (do not block phase 1)
1. Registry role semantics and QC field names are not yet known; the parser accepts common spellings and stops
   on ambiguity. 2. Asking A3 for `total_umi` (and, if cheap, `ctrl_basis` per fold context) would close fidelity
   items 4 and 7. 3. ESTIMATE: the shared-target universe is mostly the Orion genome-wide targets (HCT116 and HEK293T share most
   of them), but F4 (RPE1 essential) and any essential-only K562 truth evaluate essential genes only, whose
   effect-size mix differs from the VCC panel; fold results should be read with that in mind.
