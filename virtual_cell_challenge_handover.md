# Virtual Cell Challenge 2026: handover document

Written 2026-10-05 for a new collaborator (human or LLM) who will continue the work.
Repo: `/home/user/vcc`. The master ledger is `reports/self_best_checksums.md` (about 2,900 lines, one entry per real-leaderboard submission). The instruction log is `reports/instructions_log.md`.

**Security:** no API keys or tokens appear in this file or in the repo. The CLI reads the token from the `VCC_TOKEN` environment variable. Never write it to a file or print it.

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
- Per-target MSE is corrected by a budget `rho = min(1, B/claim)` (cell_eval2 `mse_unbiased_capped`). While `rho < 1`, the squared-prediction term largely cancels and the MSE numerator is roughly `1 - 2*sum(ehat·e)/sum(D)`. So magnitude is capped by `claim`, and what matters locally is energy-normalised alignment.
- REACH ranks genes by significance first (adj p, then p, then |lfc|), and measures how far the top of that ranking stays sign-correct.
- FID is per target `sign-accuracy × min(1, n_pred/n_real)`. Under-calling costs more than over-calling.
- Real DE tables for the harness use the `pdex` backend. Both submission and bundle must use the same backend.

### 1.3 Leaderboard results to date (Overall)
| submission (model name) | Overall | note |
|---|---|---|
| tempura (v3, K562 2:1:1) | 0.1217 | early baseline |
| nikujaga (dual-moment emitter) | 0.1310 | first clean emitter |
| yakisoba (pb amplitude 0.2) | 0.1362 | MSE crossed 1.0 |
| mamadooru | 0.1409 | |
| pipeline punch | 0.1419 | norm × 1.15 |
| fire oneday black | 0.1421 | source-agreement vote, prior self-best |
| nalgene | 0.1411 | pairswap K=2000 |
| nametake | 0.1335 | pairswap K=500, regression |
| lunch pack | 0.1412 | pairswap f=0.2 |
| potato gratin | 0.1408 | source-agreement pb weighting |
| posterior wall | 0.1261 | donor SVD-4 removed on pb side, regression |
| doctorpepper | 0.1472 | candidate X (untested-gene collapse k=100, pb × 1.386) |
| **otafuku sauce** | **0.1473** | 2–50 kb neighbour cap on doctorpepper; **current base** |

Pending at time of writing: slot A (k=200, per-context m) is built and prepped but not yet submitted.

---

## 2. Approach and history

### 2.1 Core idea (not a deep-learning model)
We do **not** train a foundation model (Geneformer, scGPT, GEARS, etc.). We never used one. The method is a knowledge-based synthesis:
1. **Delta sources** (per target, log2 fold change of the knockdown against NTC):
   - Orion HCT116 and HEK293T CRISPRi (`data/processed/orion/pseudobulk.parquet`, genome-wide pseudobulk).
   - K562 GWPS (`replogle` pseudobulk; a bulk-file reconstruction was rejected).
   - Pseudocount shrinkage toward the control CPM (`pseudocount_shrinkage.py`), pc = 3e5 for the current line.
2. **Vote D**: `combine_vote` (sign majority, magnitude from agreeing sources; weights 3:1:1 in the current line) followed by `anti_share(0.75)` (removes the across-target mean per gene), a self-gene zero, clip, then **z-ramp** (`zramp_inflation.py`).
3. **Promoter override** (`apply_promoter_override.py`): 66 neighbour pairs within 2 kb, gated by the real Orion sign (both HCT116 and HEK293T raw deltas negative; 19 of 66 were false positives).
4. **Render** (`build_v11_dualmoment_render.py`, `dual_moment_emitter.py`): counts for 400 cells per target, drawn to match a desired per-gene profile in two moments (per-cell mean and bulk), using pooled NTC cells. CPM side uses `D_cpm`; pseudobulk side uses `D_pb` scaled by `PB_RATIO = 0.2/0.6`.
5. **Post-render changes** (on the counts):
   - **Untested-gene collapse** (`collapse_test_contextA.py`): genes with control CPM < 5 are collapsed inside each target's 400 cells into groups; pseudobulk sums are exactly preserved.
   - **Neighbour cap 2–50 kb** (`neighbour_2_50_prepare.py`): from GTF protein-coding TSS, cap predicted log2 change at −0.22 (2–10 kb) and −0.12 (10–50 kb), only where the prediction is less negative than the cap, gated by the Orion real sign. 489 pairs mapped, 227 pass.
6. **vcc prep and submit**.

### 2.2 Evaluation tools we built
- **Harness-free ρ/B/claim check** (`mse_correction_rho_check.py`, `_tmp_rho_check_fireoneday.py`): B is the across-target budget, claim is `sum w·min(Ĉ_p, C_p)`, with the jackknife from cell_eval2 `moments.jackknife_correction`. C_p is stood in for by the median jackknife over 400-cell groups of real control cells (A 14.44, B 14.67, C 16.30).
- **Production-matched diff-space diagnostic** (`diag_*_diffcos.py`): cosine between realised pseudobulk minus control and desired profile minus control. The desired profile **must** replace the self-gene entry with the knockdown signal and apply the render's PB ratio. Leaving this out produced a false failure for a week.
- **Pairswap and collapse small tests** (`pair_swap_*`, `collapse_test_contextA.py`, `collapse_k200_400_test.py`, `bundle_test_contextA.py`): 20 targets, context A.
- **LOCO** (`loco_benchmark.py`, `loco_mse_proxy.py`, `loco_cagg_suite.py`): leave-one-cell-line-out on pseudobulk, with four held-out lines (K562, HCT116, HEK293T, H1). **Not validated.** See §2.4.

### 2.3 What worked
- **Dual-moment IPF emitter** (nikujaga, then yakisoba, katsudon): fixed the first under-dispersion problem and moved the MSE term.
- **Pseudobulk amplitude 0.2** (yakisoba): MSE crossed below 1.0 for the first time.
- **Norm × 1.15 family** (pipeline punch) and the **source-agreement vote** (fire oneday black): small but real gains. Fire oneday black was self-best for a long time.
- **Untested-gene collapse, k=100, with pb × 1.386** (doctorpepper, 0.1472): the first clear gain on the MSE term. The predicted MSE of 0.933 was reached (linear model: MSE ≈ 1.002 − 0.045·m).
- **Neighbour cap 2–50 kb** (otafuku sauce, 0.1473): tied with doctorpepper. Harmless, adopted as base.

### 2.4 What failed (and why, as far as we know)
- **Pairswap variance injection** (K=250/500/2000, f sweep): REACH moved the wrong way. The f=1.0 reversal was documented but not resolved. Line closed; implementation kept.
- **Mass concentration, hard caps, z-ramp clip order, confidence tilt, asymmetric ridge (K562 donor)**: rejected. Mostly broke PDS or REACH on one cell line while helping another (asymmetric transfer).
- **REACH ordering**: the rank of p-values barely matches the confidence rank (overlap about 0.09). **Bundling** the top-500 confidence genes (4 cells per group) moves the overlap only to 0.098 and lowers n_pred 1.7%. Abandoned.
- **Source-agreement pb weighting** (potato gratin, 0.1408): worse. LOCO said it was right, so LOCO's direction was wrong.
- **Donor SVD-4 removal on the pb side** (posterior wall, 0.1261): much worse. Removed components carry signal that generalises across A/B/C. Production keeps DONOR_SVD_K = 4 (env `V11_DONOR_SVD_K`, default 4).
- **CPM-side amplitude**: moved MSE and REACH in opposite directions. Not adopted.
- **GSE314342 CD4+ T cells** as a fourth vote source: parked. **KOLF2.1J**: download blocked. **LINCS L1000 shRNA** (figshare): integrated, passes self-consistency but has chance-level held-out sign accuracy. Parked.
- **LOCO item 1 measures** (raw squared-error `mse_proxy`, and aggregate centred cosine `c_agg`): both disagreed with the leaderboard on the magnitude and on the agreement-weighting questions. Use LOCO only as a hint. Decide with the leaderboard.

### 2.5 Standing rules (from `CLAUDE.md` and the user)
- **One variable per real-leaderboard submission.** No bundling of changes.
- Keep rebuild recipes and sha256 for every submission in `reports/self_best_checksums.md`.
- Never pickle. Use parquet, zarr, or h5ad. Data under `data/raw/` is never committed.
- Deterministic seeds: use `numpy.random.default_rng(seed)`. Seeds are recorded per build.
- Centred evaluation for any cosine (across-target mean subtracted).
- Submissions use `vcc submit <file> -m "<model name>"`. **Never** `-d`.
- The daily submission allowance is limited. Check with `vcc whoami` ("ready to submit").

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

---

## 4. Operational pitfalls (learned the hard way)

### 4.1 Memory and disk
- `vcc prep` on a 360k-cell prediction needs about 57–62 GiB of RAM through swap on this 25 GB box. The estimate is from `vcc-cli`'s `sizing.py`: `2.2 × (bytes_per_nnz × nnz / 2^30) + 2`, with 12 bytes per nonzero once nnz exceeds 2^31. It's a sparse dtype-cast copy, not a dense expansion.
- DE on the full panel: batch targets in groups of 60 (`BATCH_TARGETS`) or it swaps into the ground.
- Never hold all six pc-variant genome-wide pseudobulks in memory at once. That drove the box to 41/48 GiB swap and was killed.
- Keep disk under control. Candidate h5ads are about 19 GB each. The rule: keep the post-render (and, when kept, pre-collapse) counts for the current self-best until replaced, and delete intermediates after a successful submit.

### 4.2 Background jobs
- **The harness reaper kills idle background shells under memory pressure.** Launch long jobs with `nohup ... & disown` (detached), then poll them from an active foreground command (`until grep -q ...; do sleep 30; done`). A run that is only `run_in_background` and left idle has been reaped twice.
- Foreground commands time out at 600 s and turn into background tasks. Use `timeout` and explicit polling.
- Don't use `pkill -f <pattern>` when the pattern appears in your own command line. It kills your shell. Use `ps aux | grep` and `kill <pid>`.

### 4.3 Bugs we hit (check these first in any new code)
- **Symbol vs Ensembl.** `gene_names.csv` and `pert_counts.csv` are symbol-keyed. The canonical axis (`resolve_active_axis`, 18,102 genes) is Ensembl. Remap with `load_symbol_to_ensembl_reference`. Passing the symbol axis as `local_genes` gives all-zero output that looks like real coverage.
- **Self-gene term.** Any diff-space or desired-profile check must replace the target's own gene entry with `self_log2fc` before computing the profile. Without it, cosines fall for strongly knocked-down targets.
- **Pseudocount in log ratios.** A 1e-9 pseudocount in `log2((cpm+ε)/(ntc+ε))` turns a zero-count observation into a delta near −33 for genome-wide targets with few cells. Use the absolute pseudocount blend (`shrink_cpm_toward_control`, pc = 1e5 or 3e5).
- **Leftover `f`-variable NameError** in some diagnostic scripts runs after the numbers print. The numbers are real; the report file is not written. Check the log.
- **Negative sign check.** `pairswap` and `collapse` never change pseudobulk sums. `pb max diff = 0` is the sanity check.
- **`gene_names.csv` symbol axis vs `canonical` Ensembl axis** appears in `donor_svd` too. Donor SVD runs per source over the target list and the symbol axis.

---

## 5. Open problems and next steps

### 5.1 Current bottlenecks
- **MSE floor near 0.93 and PDS near 0.82.** Both respond to magnitude (MSE falls linearly with pb × m under a fixed claim cap), but PDS hasn't moved above 0.82 in any submission.
- **n_pred vs real.** Production calls about 6,100 significant genes per target; the real DE calls about 50–240 (median 241). The harness reproduces only about 7–8% of the calls. This is unexplained. It probably matters for FID and REACH.
- **REACH ordering.** The p-value rank barely tracks the confidence rank (overlap about 0.09). Bundling doesn't fix it. Something upstream of the counts sets the p-value order.
- **Ground truth is held out.** Every decision is a real-leaderboard test. The local harnesses and LOCO have disagreed with the leaderboard repeatedly, so trust the leaderboard.
- **Target expression is not used by the pipeline.** Among the 300 targets, 1–2 have control CPM < 1 in A and B, 5–6 are below 5 CPM, and 70–72 below 20 CPM. S100A11, VIM, KIF21B, PSMB9 and EEF1A2 change expression strongly across contexts. Whether the pipeline should use target expression is an open question.
- **Clip bound.** About 4% of genes per target sit at the context clip bound (median 650–790 entries per target). Whether that is a problem is unknown.

### 5.2 Queued or pending
- **Slot A** (k=200 collapse, otafuku base, per-context m = A 1.54, B 1.595, C 1.68): built, gates pass (B/claim 0.95 / 0.95 / 0.97, diff-space median 1.000), prepped, **not submitted**. Needs a model name and a submission key from the user.
- **Slot B** (pb norm reweighting w = (n/median)², energy-normalised, k=100, M=1.386): script ready, pre-build numbers computed (90/10 percentile ratio 1.64, above the 1.3 cutoff; no weight hit the clip). Not built. Run after slot A is submitted.
- **Signal-strength table** (per-target effect size after removing noise, against pb norm): not done. Needs per-source z-scores, which are not in a cheap form.
- **Validation datasets** (item D): the Nadig et al. Jurkat/HepG2 essential CRISPRi set is already listed in `configs/datasets.yaml`. Replogle 2022 (GEO GSE146194) has K562 and RPE1 but no Jurkat. Not downloaded.
- **Production rehearsal:** the k=200 build's gates stop the run before concatenation, and m is re-derived from measured B and claim. Still manual: context re-renders, prep, and submission. A single prep-and-submit script is the next step.

### 5.3 Hypotheses not yet tested
- Using the **target gene's own control expression** to scale the pb amplitude or to gate the vote (low-expression targets get no amplification). Survey done, rule not defined.
- **Per-target norm from source signal strength** instead of the fixed 1.15 × initial_d norm: needs the signal-strength table above.
- **K=4 vs K=8 donor SVD** (K=8 was cancelled: components 5–8 hold about 0.8% of energy).
- **Why n_pred is about 25× the real count**, and whether the dispersion, not the mean, drives the REACH gap.
- **Re-rendering the pre-collapse counts** of otafuku sauce, so the k-variants can be compared on identical base counts (currently only post-collapse counts are kept).

---

## 6. Quick-start for a new collaborator
1. Read this file, then `reports/self_best_checksums.md` (the last ~300 lines cover the current line).
2. Check the account: `VCC_TOKEN=<your token> vcc whoami` should print "ready to submit".
3. Confirm the current self-best file is on disk (`pred_nb50.vcc` in the nb50 build directory) and its sha256 matches §3.4.
4. Don't rebuild anything expensive until you have a single-variable hypothesis and a pre-build report with the metrics in §2.2.
5. Launch long jobs detached and poll them actively (§4.2). Keep the heavy jobs sequential.
