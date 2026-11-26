# linear_tensor_pb_v1 — A2 Linear/Tensor Modeler, Round 2 (phase 1: design + code only)

Status 2026-10-17: code and synthetic tests only. **No model has been fitted or evaluated on real
data**: the sealed split does not exist yet, `A3_data/` does not exist yet, and the validation
leaderboard was not used. Every number below is labelled VERIFIED (measured here, on synthetic
data unless stated), UNVERIFIED or ESTIMATE.

Files (all in this directory): `linear_tensor_pb.py` (module + CLI), `test_linear_tensor_pb.py`
(20 synthetic tests), `grid_v1.json` (pre-registered hyperparameter grid), this file, `SHA256SUMS.txt`.

## 1. Task as coded

For fold f with held-out context c\* and training contexts S (both taken verbatim from the manifest),
predict for every query target t (manifest `val` or `test`) the pseudobulk response
y\_{c\*}[t, :] on the 18,533-gene VCC axis. Allowed inputs:

* y\_s[t, :] for s in S (the query target's own responses in the training contexts: model INPUTS);
* labels y\_s[t', :] for s in S and t' in `train` only;
* control-only quantities of c\* (`ctrl_cpm`, `detected`), as in VCC where a new context has controls only.

Not allowed and structurally impossible in the code: any response row of c\*, any `val`/`test` row as a
label in any context, a held-out context listed among the training contexts (raises `LeakageError`).

### 1.1 Data contract usage
* `A3_data/pb/<context_id>.npz`: `targets`, `genes`, `lfc` (or `dcpm`), `ctrl_cpm`, `detected`, `n_cells`.
  2-D members are streamed by row (`npz_rows`, works for stored and deflated npz), so only the rows of
  manifest targets and the columns of `gene_mask` are ever held in RAM (CLAUDE.md R5).
* Gene axis: every file must equal the held-out file's axis, and when it has 18,533 genes it must equal
  `/home/user/vcc/data/external/vcc_2026_controls/gene_names.csv` exactly (VERIFIED: the guard fired
  on a synthetic 18,533-gene file with the wrong names).
* Manifest: `folds[{held_out_context, train_contexts, name?}]`, `targets{train,val,test}` (pairwise
  disjoint, else `LeakageError`), `gene_mask` (None | bool/0-1 vector | index list | symbol list |
  file path | dict keyed by held-out id or `default`).
* NaN policy (R2): non-finite values where `detected` is False are zeroed and counted. Non-finite values
  where `detected` is True violate the contract and **raise** (`--allow-contract-nan` turns this into a
  logged count). Per-context counts go into `<out>.meta.json` → `log.contexts`.
* Outputs: `<out>.npz` = `targets`, `genes` (full axis), `lfc`, `dcpm` (float32 [Q, 18533]), `pred_mask`
  (= gene_mask), `n_sources` (per target). Columns outside the mask are exactly 0 and flagged by `pred_mask`.
  `<out>.meta.json` = params, fold, manifest SHA-256, input-file SHA-256s, code SHA-256, model fingerprint,
  content SHA-256 of every output array, held-out members read (always ⊆ {genes, ctrl_cpm, detected}),
  targets with no source (they get the mean term only, listed and counted).

### 1.2 Shared preprocessing (identical for all families)
1. **Common scale** (hyperparameter κ ∈ (0, 1]). With x = ctrl CPM of the context of that row,
   ℓ = log2(((x+1)·2^lfc − 1 + κ)/(x + κ)); outputs are mapped back with the held-out context's own
   controls: lfc\* = log2((x\*·2^ℓ + 1)/(x\* + 1)). κ = 1 is the exact identity. κ < 1 undoes the +1-CPM
   pseudocount, so a fold change measured on a highly expressed gene in a source is damped automatically
   where the gene is weakly expressed in c\*. Uses controls only.
2. **Centering**: each source is centred by its mean over its `train` targets only (μ\_s). Centred inputs
   remove the shared response that matches the brief's centered metrics and the standing rule in memory
   `centered-delta-transform-evaluation`.
3. **Mean (common-response) term** μ̂\_{c\*} = γ · Σ\_s softmax(τ·sim(c\*, s)) μ\_s, where
   sim = Pearson correlation of log2(1+ctrl CPM) (controls only). `mean_mode`: `zero` (γ=0), `avg` (γ=1),
   `avg_fit` (γ fitted by leave-one-training-context-out least squares). It affects MSE only, never the
   centered metrics.
4. **dcpm** = (x\*+1)(2^lfc − 1), the exact identity implied by the contract's lfc definition
   (VERIFIED in `test_output_contract_and_transforms`). `response="dcpm"` fits directly in dcpm (κ must be 1).

## 2. Models (simplest first)

All families learn by **leave-one-training-context-out pseudo-tasks**: each c' in S in turn plays the
held-out context, with S∖{c'} as sources and the `train` targets of c' as labels. That is the only way to
learn a source→new-context map when c\* has no labels, and it mirrors VCC exactly. Each pseudo-task gets
equal total weight (rows weighted 1/T\_{c'}), so genome-wide contexts do not swamp the essential screens.
Missing source rows are zeros; available sources are scaled by 1/n\_avail(t)^ρ (ρ = 1 gives a mean).

**M0 `mean` (baseline inside A2):** ŷ = γ\_0 · (1/n\_avail) Σ\_s x\_s[t], with one fitted ridge scalar
γ\_0. This is the coverage-weighted-average family (note: not Safe's sign vote; A4 owns the Safe-analog).

**(a) `ridge_stack`, the per-gene / per-target feature-gated ridge.**
ŷ\_{c}[t,g] = Σ\_s x\_s[t,g]/n\_avail^ρ · ( Σ\_{a,b} θ\_{s,a,b} · a(g; s, c) · b(t; s) + δ\_s(g) )
* gene features a (control-derived and target-context aware): `bias`, `expr_tgt` (log2(1+ctrl) of the
  target context), `expr_src`, `expr_absdiff`, `ctx_sim` (sim(s, c) − mean pairwise sim). At prediction
  c = c\*, so these are the "control-derived context embedding" of the held-out context.
* target features b (from the query target's own SOURCE rows, i.e. inputs): `one`, `energy` (robust
  z-score of the row energy within the source), `ncells` (robust z of log n\_cells). These let the
  coefficient grow with source signal strength, i.e. target-wise shrinkage.
* θ\_s = θ\_shared + θ\_dev,s (hierarchical ridge, λ\_shared, λ\_dev; λ\_dev = None means shared only).
  δ\_s(g) is a true per-gene, per-source ridge (λ\_gene, relative to that gene's moment trace), shrunk
  toward the feature model by one exact backfit step.
* Fitted from per-gene sufficient statistics: M[g] = Σ\_t w x x^T (over source × target-feature
  columns) and N[g] = Σ\_t w x y, per pseudo-task. One data pass, then every (λ, feature subset) of the
  grid is a small solve. VERIFIED: the moment normal equations equal an explicit (task, target, gene)
  design to rtol 1e-9, θ equals an independent augmented-lstsq ridge, and δ equals an explicit per-gene
  ridge (`test_ridge_stack_moments_match_bruteforce`).

**(b) `rrr`, reduced-rank regression.** A gene-program basis V (G×r) is built from **train-target label
rows of training contexts only**: a merge of per-context truncated SVDs, each context weighted 1/√T\_c,
using a Gram eigendecomposition for small blocks and a seeded randomized SVD for large ones. Projected
sources P\_s[t] = V^T x\_s[t] are stacked as [P\_s/n\_avail^ρ]\_s, optionally with a
[(sim(s,c) − s̄) P\_s/n\_avail^ρ]\_s block (`sim_interaction`, the control embedding again). The fit is
ridge B = (X^TWX + λI)^{-1} X^TWY on pseudo-tasks, then rank-k truncation B\_k = B Q\_k Q\_k^T, with
Q\_k the top eigenvectors of B^T X^TWX B. Prediction: ŷ = V B\_k^T x\_{c\*}[t].

**(c) `tensor`, masked Tucker-2 factorisation over (context × target × gene).**
V^T y\_c[t] ≈ A\_c u\_t, using the gene factor V above (fixed, low rank), the target factor u\_t (k) and
the context factor A\_c (r×k). The context factor is tied to control features in one of two ways:
* `kernel`: A\_c is free per training context, and A\_{c\*} = Σ\_c softmax(τ·sim(c\*, c)) A\_c.
* `linear`: A\_c = A\_0 + Σ\_j e\_c[j] A\_j, where e\_c is the PCA embedding of log2(1+ctrl) profiles
  across S ∪ {c\*} (controls only; the A\_j penalty is λ\_A·emb\_pen).

Masked weighted ALS starts from a deterministic init (top eigenvectors). The fit uses train targets only.
Query targets are **folded in** from their source rows (u\_t = ridge LS given the fitted A\_s), and then
ŷ = V A\_{c\*} u\_t. The tensor ignores the pseudo-task structure; τ / mapping / rank are chosen on val.

### 2.1 Predicting a VCC context (A/B/C or D/E/F; controls only)
`make-production-manifest --controls-id <ctx> --train-contexts <all allowed sources> --panel <300 targets>`
writes one fold whose held-out "context" is a controls-only npz (`genes`, `ctrl_cpm`, `detected`, built
from `vcc_2026_controls/context_X.h5ad` in backed mode with the **same** ctrl\_cpm function A3 uses for
sources; A3/A5 own that file). Labels = every source target **not** on the panel. Panel targets are
treated exactly like sealed test targets: inputs only, never labels, so the production fit is the same
protocol that was validated. Then `fit-predict --fold PROD --predict test` with the frozen config. Panel
targets missing from every source get the mean term only and are listed in the meta (R2).
VERIFIED on synthetic data (`test_production_manifest_treats_panel_as_test`).

## 3. Leakage control and how it is tested

| leakage | prevention in code | synthetic test (all VERIFIED passing) |
|---|---|---|
| test-target labels | `fit()` gets a `DataView` over the `train` set only; any other row raises `LeakageError`. Basis, μ\_s, target statistics and moments all come from that view. | (b) test rows corrupted in every training context: fitted fingerprint and label fingerprint bit-identical, val predictions bit-identical, test predictions change (the canary is live) |
| val-target labels | same view (val is held out of the fit for unbiased selection) | (c) val rows set to 1e3 everywhere: state and test predictions bit-identical |
| injected target | n/a | (d) `ZZLEAKCANARY` in test with lfc = 15 everywhere: fitted state bit-identical |
| held-out context responses | the held-out npz is opened for `genes`, `ctrl_cpm`, `detected` only; the reads are audited | (a) every held-out lfc/dcpm set to NaN: predictions bit-identical; audited members ⊆ CONTROL\_MEMBERS |
| held-out test labels during selection | `load_eval_labels` reads val rows only and refuses `split != "val"` | held-out test rows set to NaN (which would raise if read): `select` runs |
| canary sensitivity | n/a | mutation test: a deliberately leaky view (query rows visible to fit) flips the fingerprint for all 4 families |
| guide leakage | the code works on target-level pseudobulk only; guide-level splitting is A3/A4's responsibility (UNVERIFIED here) | n/a |
| context leakage via the same cell line under a different id (e.g. two K562 sources) | the manifest's `train_contexts` must exclude it; A4 owns this (UNVERIFIED here) | n/a |

## 4. Hyperparameters, chosen ONLY on the val targets of the sealed folds
`grid_v1.json` (pre-registered now, before any fit) expands to 166 configs: mean 6, ridge\_stack 96,
rrr 32, tensor 32 (VERIFIED by `expand_grid`; every config constructible). The grid covers κ ∈ {1, 0.25},
ρ, feature sets, λ's, r ∈ {64, 256}, k ∈ {8, 32}, kernel τ ∈ {0, 20} vs linear embedding (1–2 dims).

`select` fits every config on each sealed fold, scores **val targets of the held-out context only** with
A2-internal proxies (A4's metrics are authoritative), and applies `choose_config` (rule fixed in code):
per fold, rank configs on {centered-cosine median ↑, strong-quartile centered-cosine median ↑, top-100
centered sign agreement ↑, energy-weighted relative MSE ↓}; average the ranks; score = median over folds;
the lowest score wins; ties go to lower median MSE, then config\_id. **One global config is frozen**
(no per-fold or per-context tuning, because a VCC context has no labels to tune on). The Coordinator's
blend α with Safe is a separate, later step. The A2 code never scores test targets.

## 5. Compute and RAM
VERIFIED, synthetic full axis (18,533 genes; 4 sources × 1,600 targets; 3,132 label rows; 4,880 rows
loaded; 437 val queries; MemoryMax=6G scope, 8 BLAS threads):

| family | load | fit + predict | peak RSS |
|---|---|---|---|
| mean | 2.0 s | 9.0 s | 0.84 GiB |
| ridge\_stack (all features, λ\_gene) | 1.9 s | 11.1 s | 0.84 GiB |
| rrr (r=128, k=16, sim-interaction) | 2.0 s | 37.8 s | 0.69 GiB |
| tensor (r=128, k=16, 30 ALS iterations) | 1.8 s | 34.7 s | 0.69 GiB |

(An earlier wide-SVD basis took about 270 s; it was replaced by a Gram eigendecomposition, and the tests
were re-run.)

ESTIMATE for the real folds (not measured; depends on A3's target counts): resident data
≈ rows\_loaded × |gene\_mask| × 4 B. If HCT116 and HEK293T (~18k targets each) are both sources with
all splits loaded at the full axis, that is ≈ 56k rows → ≈ 4.2 GB, which is too close to 6G. The
mitigations are built in: run `--predict val` and `--predict test` separately (halves the query rows),
use the sealed `gene_mask`, and/or `--max-label-per-context N` (deterministic hash subsample of label
rows, logged). With 7 sources, ridge moments add ≈ 7 × 18.5k × 21² × 8 B ≈ 0.46 GB per ρ value.
Runtime ESTIMATE: ridge moments scale with label rows × (|S|·3)² → minutes per fold per ρ; the full
166-config `select` takes ≈ 1–3 h per fold on 16 cores. No GPU is needed.

## 6. Risks (honest priors; none measured on real data yet)
1. **Weak cross-context same-target signal.** The earlier LOCO benchmark (`reports/loco_benchmark.md`,
   vote + anti_share) found median centered cosine of only 0.015 (HCT116/HEK293T held out) and 0.049
   (K562), with 0.13 in the strongest K562 quartile. The brief's hard gate is **+0.15 centered cosine
   over Safe-analog in ≥ 3/4 folds**. I see no strong reason to expect a linear model to clear that gate
   (prior, not a number). The most plausible gains are in the MSE proxy (calibrated shrinkage) and in the
   strong quartile.
2. **Global-amplitude gains may be cancelled downstream.** Ridge shrinkage lowers amplitude, and Safe's
   per-context m is calibrated to B/claim ≈ 0.95. Round 1 showed that a per-context pb-side scalar is
   cancelled by that calibration. **Request to A4:** also report a scale-optimal MSE proxy (best single
   scalar per fold), so that a pure global shrink is not credited.
3. **Target-population mismatch.** Label rows are dominated by mostly-null genome-wide KDs, while VCC
   panels may be enriched for strong effects. The `energy` target feature and per-task weighting reduce
   this, but under-prediction of strong targets is possible. Check the strong-quartile metrics.
4. **Few contexts.** There are 4–7 training contexts per fold, so context-level parameters (τ, A\_j,
   θ\_dev, sim interaction) have only a handful of pseudo-tasks behind them. They are heavily ridged, and
   `linear` mode is capped at emb\_dim ≤ 2.
5. **Assay/platform shifts** (10x Flex for H1, and possibly the VCC contexts, vs 3′ for the sources).
   Only partly captured by the control features.
6. **Per-target noise.** Small-n Orion targets produced spurious ±33 lfc in the LOCO work. The contract's
   +1-CPM lfc bounds this; κ < 1 re-opens it (clipped at ±20). If κ = 0.25 wins, A4 should check its
   tails.
7. **Self-KD gene.** It is transferred like any other gene (each source carries it); there is no
   dedicated self-gene term in v1.

## 7. Analogies to past rejected transfers and how this differs
* **asym-ridge K562→Orion (rejected pre-harness: same-target cosine ≈ 0, held-out R² −2.9 to −3.7)**
  used an unconstrained rank-128 map fitted on one donor/recipient pair, and probably a weak K562 source
  (a bulk reconstruction). Here, maps are fitted across all leave-one-context-out pseudo-tasks
  (the generalisation target is a *new* context, not one pair), the free parameters are tiny for (a), and
  the strong ridge shrinks toward 0 or the source mean. Its HCT116↔HEK293T control R² of +0.144 is the
  kind of signal (a) and (b) can exploit. The failure mode remains possible if A3's K562 is again weak:
  per-source θ\_dev can down-weight a bad source, but only as far as val shows.
* **SVD source deflation (rejected: opposite NMAE splits across lines; rank 16 catastrophic)** *removed*
  shared directions from predictions. Here, low-rank bases are used to *predict* in program space,
  centering is done on inputs (train-target means), and the fitted models are judged on centered metrics.
  Deflation-like behaviour is not imposed; whether rank truncation helps is decided on val (r, k grid).
* **Coverage-weighted fusion (rejected on the full harness after a render-free win)** is essentially M0.
  Its failure came from amplitude changes interacting with z-ramp/emitter, so render-free direction
  wins do not prove harness wins. Hence risk 2 and the scale-optimal MSE request. Any adoption still
  needs A5's harness/production check.
* **npred harness-vs-production gap:** this model only changes D\_pb. Calling-rate effects must be
  checked on production-scale controls by A5, not inferred from PB metrics.
* **Centered-evaluation rule:** built in (input centering, centered selection metrics, and the mean term
  kept separate so it can never inflate the centered scores).

## 8. Verification record
`/home/user/vcc/.venv/bin/python -m pytest -q test_linear_tensor_pb.py` gives **20 passed** (VERIFIED
2026-10-17, numpy 2.0.2, in a MemoryMax=6G scope). Also runnable as `linear_tensor_pb.py selftest`.
* (i) planted exact recovery: tensor (kernel map, rank 4×3, test targets folded in from random source
  subsets), relative max error 3.9e-8. rrr (identical-context world, rank 4) 5.3e-8. mean / ridge\_stack
  (bias only) 6.8e-8, all at float32 output precision. ridge\_stack moments are also checked against a
  brute-force design.
* (ii) leakage canaries (a)–(d) for all four families, the select-time canary, the guards, and the
  mutation test.
* (iii) determinism: two in-process runs per family give identical array SHA-256s and fingerprints, and
  two CLI subprocess runs (deflated npz input) give identical output-array SHA-256s and model fingerprint.
  All randomness is `numpy.random.default_rng(stable_seed(seed, context))` (R4).
* Also tested: npz row streaming equals a full load (stored and deflated); κ < 1, dcpm response, gene-mask
  exactness (outside-mask columns exactly 0), and the dcpm identity.

## 9. Phase-2 commands (only when the Coordinator says; MemoryMax scope mandatory)
```
PY=/home/user/vcc/.venv/bin/python; M=../A4_sealed/<manifest>.json; PB=../A3_data/pb
systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- \
  $PY linear_tensor_pb.py select --pb-dir $PB --manifest $M --grid grid_v1.json --out-dir select_v1
systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- \
  $PY linear_tensor_pb.py fit-predict --pb-dir $PB --manifest $M --fold F2 --model <winner family> \
  --params @select_v1/frozen_params.json --predict test --out pred/F2_test
```
(`frozen_params.json` = the `winner.params` of `select_v1/selection.json`, copied verbatim and hashed
before any test prediction.)

## 10. Phase-2 amendments (2026-10-19; all decided BEFORE any real-data metric was computed)
The phase-1 files are frozen unchanged in `phase1_frozen/` (SHA-256s verified against the phase-1 `SHA256SUMS.txt`).
The split manifest was frozen at 2026-10-19 07:46:07 JST. `grid_v1a.json` was written at 07:57:40 and the module changes
below were made between 07:50 and 08:05. The first real-data computation (cache build, no metrics) ran at 08:02, and the
first real-data metric (smoke run of 3 ridge configs on inner task F1/HCT116, VAL of an input context) at about 08:21 (log closed 08:21:53).
1. **Data path.** A3's npz files are deflated, so A4's memmap would fall back to full loads (about 8 GB, over 6G).
   `a2_sealed.py prep-cache` writes ZIP_STORED copies to `_tmp_uncompressed/` (deleted at the end). Each member's CRC-32
   and size equal the original's, and each original's SHA-256 equals the frozen manifest and A3's `SHA256SUMS.txt`.
   A4's own `load_context_npz` then memory-maps them.
2. **`FoldProblem.from_fold_inputs`** builds the model from A4's `FoldInputs`. The held-out context comes in as a
   `ControlOnlySource` that raises on any non-control access.
3. **Undetected genes are missing, not zero.** Replogle/Nadig/GWPS detect about 8k genes, Orion 18.1k. ridge_stack now
   normalises by per-(target, gene) source availability. rrr/tensor project each source onto the gene basis with a
   masked ridge least squares (`proj_ridge` = 1e-2). The brute-force test was updated and passes.
4. **`kd_gate`** (A3: filter TRAINING LABELS on `kd_self_lfc`; HEK293T R3 weak). It is a FoldProblem parameter: label
   rows with kd_self_lfc > gate are not used as labels or fit rows, while inputs are never gated.
   `grid_v1a.json` = grid_v1 × kd_gate ∈ {None, −0.5} (332 configs).
5. **Selection protocol** (A4 PROTOCOL §3/§5: held-out-context truth is never used for model selection). The selection
   is nested. For outer fold f, each evaluable training context c′ (K562_essential, HCT116, HEK293T, RPE1) is an inner
   held-out context. Sources are f's training contexts minus c′'s cell-line group, labels are the train split, and the
   score is on VAL targets of c′ (a deterministic hash subsample of ≤ 1000). The 4 pre-registered selection metrics are
   computed by A4's functions under A4's gate amplitude rule (rows rescaled to the inner Safe-analog norms, rendered on
   c′'s control). The rank rule is unchanged (`choose_config`). The result is one config per outer fold and family,
   plus a pooled winner ("best"), frozen in `selection_frozen.json` before any outer metric.
6. `choose_config` takes metric names; the tensor ALS loss is computed from its sufficient statistics (same value,
   cheaper).
