# A1 STATE Engineer: STATE audit (Round 2, 0.2-sprint), 2026-10-17

**Labels:** VERIFIED = read from an official source file saved under `fetched/`, or measured here. UNVERIFIED = not checked (or not checkable from the allowed sources). ESTIMATE = derived by arithmetic from VERIFIED numbers, with the assumption stated.
**Data used:** SYNTHETIC only. No production data, no challenge data, and no pretrained weights or checkpoints were downloaded.

## 0. Bottom line

| Item | Result |
|---|---|
| Licence/AUP verdict | **NOT STOP. CONDITIONAL GO.** Arc permits using STATE *outputs* "for any purpose". Arc's own VCC tutorial invites challenge use. Running the model must be a Non-Commercial Purpose by a non-commercial entity; a natural person qualifies. 3 human confirmations are needed (§2, §10). |
| Install (CPU torch) | 587 MB download, 152 pkgs; 2.2 GB venv on disk; 21 s. Under the 3 GB cap (VERIFIED). |
| Smoke test (synthetic) | preprocess → train 300 steps → predict → infer → reload → resume all work. Same seed gives bitwise-identical weights and predictions on CPU. Gene order and labels are preserved. 0 held-out perturbed cells in train (VERIFIED). |
| Defects found | (1) `tx infer` and train-resume cannot reload their own checkpoint under torch 2.14 (`weights_only`). Env workaround: `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1`. (2) After a resume, `final.ckpt`/`last.ckpt` are stale. (3) `tx predict` writes no gene names. (4) With no val split, the test split is used for `best.ckpt` selection. (5) `infer` silently falls back to the control vector for unknown perturbations. All VERIFIED. |
| Learnability | Within 300-500 toy steps, no per-perturbation signal was learned (cosine about 0). Learnability on real data is **UNVERIFIED**. |
| Local training | **Infeasible.** CPU runs at 0.07-0.35 it/s versus 1.25 it/s on the official T4, which means 32-159 h per 40k-step run. RSS is 5.4-5.7 GiB at the 6 GiB cap, even with 2.5k cells. |
| Cloud | 5 runs (4 sealed folds + 1 production) are about 45 T4-GPU-hours (ESTIMATE). The human must confirm Colab, cloud or HPC availability. |

## 1. Provenance (official sources only)

- Repository: https://github.com/ArcInstitute/state. Not a fork, not archived, default branch `main` (VERIFIED `fetched/gh_repo.json`).
- Current `main` HEAD: **`9bbfe78a434a55205e4de834e1ea99f85f7a3add`** (2026-07-24, "Merge PR #274 raw-count-normalization-h5ad"), with `pyproject.toml` version **0.11.3** (VERIFIED `fetched/gh_commits_main.json`, `fetched/repo__pyproject.toml`).
- Latest tag and release: `v0.11.1` → `cc22e694f9d16b2a817fc91d115d58650b69c745` (2026-06-29) (VERIFIED `gh_tags.json`, `gh_releases.json`).
- PyPI: package **`arc-state`**, latest **0.11.1**. Wheel `arc_state-0.11.1-py3-none-any.whl` has sha256 `087a8c12ac4931dd5cb5275cf0eaef8b6d660cf2b422ec769a86859fcd463bf2` (VERIFIED `pypi_arc-state.json`). Publishing uses a GitHub Actions trusted-publishing workflow (VERIFIED `repo__.github_workflows_release.yml`). PyPI returns **no provenance attestation** for this wheel (VERIFIED `pypi_provenance_whl_0.11.1.json`). Main (0.11.3) is **not on PyPI**.
- Official VCC tutorial: the README links Colab `1QKOtYP7bMpdgDJEipDxaJqOchv7oQ-_l` ("Train STATE for the Virtual Cell Challenge"); I saved the text as `fetched/colab/`. Its metadata says T4 GPU with a high-memory runtime (VERIFIED). The Replogle-Nadig ST tutorial `1Ih-KtTEsPqDQnjTh6etVv_f-gRAA86ZN` is saved too.
  - Caveat: the VCC tutorial was written for **VCC 2025** (H1 data; the wandb run is dated 2025-10-01). No VCC 2026-specific STATE tutorial is linked from the repo (VERIFIED: the README lists only these).
- Hugging Face org `arcinstitute` (used by the official Colab):
  - Model repos `SE-600M`, `SE-100M`, `ST-HVG-Replogle`, `ST-SE-Replogle`, `ST-HVG-Tahoe`, `st-x-replogle-full`, `st-se-replogle-full` are all public, ungated, with **no HF `license:` tag** (VERIFIED `fetched/hf/api_model_*.json`). Only file listings, licence texts, README and one `config.yaml` were fetched; **no weights**.
  - ST repos have no README (404) but ship `MODEL_LICENSE.md` and `MODEL_ACCEPTABLE_USE_POLICY.md`. These are identical to the GitHub ones except for whitespace and curly quotes (VERIFIED by diff).
  - We do **not** need any HF checkpoint: the plan trains from scratch. Checkpoints are ~0.47-1.1 GB each, and repo totals are 39-514 GB.

## 2. Licence / AUP verdict

**Code.** `LICENSE` = **"Attribution-NonCommercial-ShareAlike 4.0 International"** (CC BY-NC-SA 4.0). GitHub reports SPDX `NOASSERTION` (VERIFIED `repo__LICENSE`, `gh_license.json`).

**Model.** "Arc Research Institute State Model Non-Commercial License" (Last Updated June 23, 2025) plus the "Arc Research Institute State Model Acceptable Use Policy" (June 23, 2025). The README says: "The model weights and output are licensed under the ... Non-Commercial License and subject to the ... Acceptable Use Policy" (VERIFIED).

Key clauses (all VERIFIED, quoted from `fetched/repo__MODEL_*.md`):
- **Outputs.** AUP: *"Although the State Model may only be used for non-commercial purposes, you are free to use any outputs you create for any purpose."* The for-profit prohibition says *"For clarity, Outputs ... are not subject to this Section 1."* Licence §2.1(c)(ii) allows distributing "any Output".
- **Who and why.** §1.3: a natural person counts as a Non-Commercial Entity if they are not owned or controlled by, and not acting with or on behalf of, a Commercial Entity. §1.4: a Non-Commercial Purpose is *not* "undertaken for direct or indirect monetary compensation". Research sponsored by a Commercial Entity is excluded.
- **Attribution.** Anyone who redistributes an Output must cite *Adduri, A. et al. (2025) Predicting cellular responses to perturbation across diverse contexts with State* (Licence §3, AUP "Attribution"). The AUP also prohibits "Claiming Endorsement".
- **Licensor's intent for VCC.** The official VCC tutorial says: *"If you use STATE to participate in the Virtual Cell Competition, we ask that you mention it in your model description (and if you are a finalist you'll be required to share this information)."* Arc runs the VCC and publishes this tutorial, so challenge use is explicitly contemplated, including by prize finalists (VERIFIED).

**Verdict: CONDITIONAL GO, not STOP.** Using STATE-derived predictions in a VCC 2026 submission is compatible with the licence and AUP, provided that:
1. The user participates as an individual or non-commercial entity, not on behalf of or sponsored by a for-profit (UNVERIFIED: human must confirm).
2. Any prize money is acceptable under §1.4. The licensor's tutorial strongly suggests yes, but the text alone is ambiguous (UNVERIFIED). If a prize is at stake, check the VCC 2026 rules or FAQ, or ask legal@arcinstitute.org.
3. STATE use is disclosed in the model description as Arc requests. This **conflicts with the user's standing rule "vcc submit -m only, never -d"**, so the user must decide.

Also: no forks and no third-party checkpoints. If we ever redistribute modified STATE code, ShareAlike applies (we don't plan to). The VCC 2026 rules on external models were **not** checked: they are outside the allowed sources and no local copy exists (UNVERIFIED).

## 3. Version / commit to use

- **Recommended: `arc-state==0.11.1` from PyPI**, with the hash-pinned lock `smoke_artifacts/requirements_cpu_hashes.lock.txt` (CPU). It resolved to torch 2.14.1+cpu, lightning 2.6.6, cell-load 0.10.4, cell-eval 0.8.2, transformers 5.20.1, anndata 0.12.19, numpy 2.4.6, Python 3.11.16. The upstream repo has no `uv.lock`, so dependencies float.
- Alternative: `main@9bbfe78` (0.11.3) adds `model.kwargs.log1p_from_raw_counts` and `counts_target_sum` (raw-count input normalised inside the model) (VERIFIED diff of `state.yaml`). It is unreleased, so it would need a git-pinned install. It does not fix the `weights_only` defect (`_infer.py:440` is unchanged; VERIFIED).
- **Config drift (VERIFIED).** In 0.11.1, `model=state` is hidden 768, `cell_set_len` 512, 8 layers. The VCC tutorial's `model=state` printed hidden 672, `cell_set_len` 128, 4 layers, 162M params, which equals today's `model=state_sm`. Always pass `model=state_sm` (or explicit overrides) and archive the resolved `config.yaml`.

## 4. Required input schema (cell-load 0.10.4 + state 0.11.1; VERIFIED from source and the smoke test)

- **Files.** TOML `[datasets] name = "<dir>"`, where the directory holds `*.h5`/`*.h5ad` files (globs and brace expansion are allowed). `[training] name="train"`. Optional `[zeroshot] "name.<celltype>" = "val"|"test"` and `[fewshot."name.<celltype>"] val=[...] test=[...]`. Cell types not listed go to training.
- **obs columns** (names configurable through Hydra):
  - `data.kwargs.pert_col`: perturbation label (tutorial: `target_gene`; default `gene`).
  - `data.kwargs.cell_type_key`: the context (tutorial: `cell_type`).
  - `data.kwargs.batch_col`: batch (tutorial: `batch_var`; default `gem_group`).
  - `data.kwargs.control_pert`: the control label (tutorial: `"non-targeting"`; default `DMSO_TF`).
  - These are read from h5 `obs/<col>/categories`, so store them as **categoricals**.
- **X.**
  - With `embed_key=null` and `output_space=all` (the VCC tutorial setup), the model reads and predicts full-gene `adata.X`. The basal encoder is `Linear(n_genes→hidden)`.
  - With `embed_key=X_hvg` and `output_space=gene`, it uses `obsm['X_hvg']` (the Replogle preprint setup).
  - Version 0.11.1 expects log1p-normalised X. `uns['log1p']` switches on `is_log1p` mode, and mixing files with and without it raises an error under `output_space=all`.
  - Raw counts are only handled by main 0.11.3.
- **Gene axis.** Positional, equal to `var_names` of the files. `var_dims.pkl['gene_names']` records it. Every file must share **one identical var order**; for us that is `gene_names.csv`, 18,533 genes, with a separate mask for genes missing in a source (CLAUDE.md R2).
- **Perturbation encoding.**
  - Default: one-hot over the **union of perturbation categories in all files, test files included** (`_setup_global_maps`).
  - Alternative: `data.kwargs.perturbation_features_file` (the tutorial uses `ESM2_pert_features.pt` from the official 6.69 GB VCC-2025 support set; not downloaded).

## 5. Commands (official CLI; as run here)

```bash
state tx preprocess_train --adata raw.h5ad --output pre.h5ad --num_hvgs 2000   # normalize_total(target_sum=None→per-file median) + log1p + obsm['X_hvg']; full in-memory load
state tx train data.kwargs.toml_config_path=split.toml data.kwargs.pert_col=target_gene \
  data.kwargs.cell_type_key=cell_type data.kwargs.batch_col=batch_var data.kwargs.control_pert=non-targeting \
  data.kwargs.output_space=all model=state_sm training.max_steps=40000 training.batch_size=16 \
  training.train_seed=42 use_wandb=false output_dir=/abs/runs name=<run>
state tx predict --output-dir /abs/runs/<run> --checkpoint final.ckpt [--predict-only]   # held-out split from the TOML
TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 state tx infer --model-dir /abs/runs/<run> \
  --checkpoint /abs/runs/<run>/checkpoints/final.ckpt --adata ctrl_template.h5ad --pert-col target_gene \
  --all-perts --virtual-cells-per-pert N --seed 42 --output pred.h5ad      # or a template with labelled rows
```

The run directory contains `config.yaml`, `data_module.torch`, `var_dims.pkl`, `pert_onehot_map.pt`, `cell_type_onehot_map.torch`, `batch_onehot_map.torch`, `checkpoints/{best,last,final}.ckpt`, and `version_0/metrics.csv`. Several of these are pickle-based (VERIFIED).

## 6. Smoke result (SYNTHETIC; details in `smoke_report.json`)

**Setup.**
- Data: 2,250 cells × 400 genes. Three contexts (ctA, ctB, ctC), 15 targets plus `non-targeting`, integer NB counts, median 2,995 UMI, seed 20261017.
- Split: ctC is a zero-shot test context (the whole context is held out); SG0013 and SG0014 in ctA are few-shot val.
- Model: `state_sm` shrunk to 2.25M params; `output_space=all`; CPU, 4 threads.
- Every job ran under `systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G`.

| Step | Wall | Peak RSS | Result (VERIFIED) |
|---|---|---|---|
| preprocess_train | 6.8 s | 0.67 GiB | log1p X + `X_hvg` (200) |
| train A/B (seed 42, 300 steps) | 30 s each | 0.70 GiB | train loss 17.2 → 7.4; val loss 12.3 → 8.7 |
| train C (seed 7) / D (seed 42, 500 steps, lr 1e-3) | 30 s / 68 s | 0.70 GiB | D: train 7.2 → 2.3, val 5.0 → 2.4 |
| predict (test split) | 6.9 s | 0.78 GiB | 750 ctC cells, labels intact; **no gene names**; X clipped to [0, 14] |
| infer ×4 | 6-8 s | 0.74 GiB | 750 × 400; gene order = input; 15 targets × 40 + 150 controls; 0 NaN/Inf |
| resume 300 → 400 | 15 s | 0.70 GiB | works with the env workaround; stale `final.ckpt` (below) |

**Determinism (VERIFIED, CPU only).**
- Same seed: 42/42 weight tensors bitwise equal, identical loss curve, bitwise-equal infer output (both for the same checkpoint run twice and for a retrained same-seed run).
- Different seed: max |Δparam| 0.48, max |Δpred| 5.76.
- Checkpoint *file* sha256 differs across same-seed runs because of embedded run paths. GPU determinism is UNVERIFIED (`set_float32_matmul_precision("medium")`, non-deterministic CUDA kernels).

**Split / leakage (VERIFIED: rebuilt the saved data module, mapped indices to obs).**
- Train: ctA 520 perturbed + 150 ctrl; ctB 600 + 150; **ctC 0 perturbed** + 150 ctrl.
- Val: ctA SG0013/SG0014, 80 cells + 150 ctrl.
- Test: ctC 600 + 150.
- Leakage counts: held-out-context perturbed cells in train = **0**; few-shot val perts in their own context's train = **0**.
- By design: (a) **all controls of a zero-shot context go into train**, which matches the brief's "held-out-context CONTROL data may be used"; (b) few-shot val/test perturbations are still trained in *other* contexts (80 ctB cells here); (c) controls are shared across train, val and test.
- If no val split exists, cell-load uses the **test** split as validation, and `best.ckpt` (monitor `val_loss`) would then be chosen on test. Use `final.ckpt` at a fixed step and always define a val split.

**Checkpoint reload.**
- Reloading through the official class gives an identical `state_dict`; `predict` reloads fine.
- `infer` and train-resume **fail** on their own checkpoint: `UnpicklingError` from torch 2.14's `weights_only=True` default (numpy scalar global). Fixed by `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1`; use it only for our own checkpoints.
- After a resume, Lightning writes `last-v1.ckpt`/`best-v1.ckpt` (step 400) while `final.ckpt`/`last.ckpt` stay at step 300.

**Signal (informational, toy).**
- In the training context ctB and the held-out ctC, the median cosine of predicted vs. true pseudobulk Δ is 0.004-0.017, with centred cosine about 0.
- Predicted target-gene knockdown is about 0, against a real -1.0. Predictions do differ per perturbation (spread 0.21), and no control fallback occurred.
- So the loss decrease is dominated by the basal/context distribution. Whether STATE learns perturbation effects is untestable within the allowed 500 steps.

**CPU throughput probe (VERIFIED; not training).**
- Model: VCC-tutorial size, `state_sm` (163M params, 142M trainable).
- Data: SYNTHETIC 2,560 cells × **18,533 genes**; batch 16, 8 threads.
- 1.747e12 FLOPs/step, which matches the official log's 1.727e12/batch.
- 0.35 it/s at load 6-12 (30 steps; 315 s total; 5.38 GiB peak). 0.07 it/s at load 14-21 (20 steps; 562 s; 5.69 GiB).
- Checkpoint with optimizer state: 1.8 GB. Probe checkpoints were deleted.

**Disk.** Sandbox 2.6 GB total (venv 2.2 GB, smoke runs 176 MB).

## 7. Resource projection

- **Official GPU number (VERIFIED, from the VCC Colab log).**
  - Hardware: T4, high-RAM runtime. Model: 162M params (650 MB). Data: about 400k cells × 18,080 genes, 213 steps/epoch.
  - Speed: **1.10-1.29 it/s (typically 1.25)**, MFU about 2-5.5% of the 60 TFLOP callback setting. Planned `max_steps=40000`, checkpoint every 20,000; the authors interrupted the run at about epoch 108.
  - Data download: 6.69 GB support zip. The cell-eval prep output was 8.1 GB, compressing to a 4.1 GB `.vcc`.
  - Separately, the official Replogle ST config (HF `ST-HVG-Replogle/fewshot/hepg2/config.yaml`) uses hidden 328, `cell_set_len` 64, 8 layers, batch 64, lr 1e-3, `max_steps` 100,000, HVG space.
  - GPU memory use and the paper's compute numbers are **UNVERIFIED** (not logged; paper not fetched).
- **Per run (ESTIMATE).**
  - T4: 40k steps ÷ 1.25 it/s ≈ **8.9 h** (8.6-10.1 h).
  - A100 or L4: UNVERIFIED. Assuming 2-5× T4 given the low MFU, about 2-4.5 h.
  - CPU (this machine): 40k ÷ 0.35-0.07 it/s = **32-159 h per run (1.3-6.6 days)**, about 3.6-18× slower than a T4. That needs at least 5 runs, so roughly 7-33 days, while holding ~6 GiB of the shared 25 GB and 8 cores.
  - The current `model=state` (`cell_set_len` 512, 8 layers) would be several times slower still. **CPU training is infeasible** by both time and memory.
- **Runs needed (ESTIMATE).**
  - 4 sealed folds (F1 K562-like, F2 HCT116, F3 HEK293T, F4 RPE1; zero-shot context plus the A4 target-block split), then 1 production run on all approved sources: **5 runs ≈ 45 T4-h**.
  - With 2 seeds (recommended, since GPU determinism is unverified): 10 runs ≈ 89 T4-h, or about 20-45 A100-h.

## 8. Cloud / Colab / HPC plan (the human must confirm availability and budget)

1. **Where.**
   - (a) Colab Pro/Pro+, as in the official notebook (T4, or A100/L4, high-RAM).
   - (b) A cloud VM with 1 GPU (≥16 GB VRAM, ≥64 GB RAM, ≥100 GB disk; ESTIMATE).
   - (c) HPC with Singularity (the repo ships `singularity.def`; VERIFIED).
   - Cost = GPU-hours × the provider's rate. Rates are UNVERIFIED; confirm on the provider page. Budget about 45-90 T4-h or 20-45 A100-h, plus about 10% for preprocessing and inference.
2. **Environment.** `uv venv --python 3.11` → `uv pip install arc-state==0.11.1` with a CUDA torch backend. Regenerate the hash lock with `--torch-backend cu12x`; the CUDA install size is UNVERIFIED (the CPU install was 2.2 GB). Set `WANDB_MODE=disabled` and `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` (own checkpoints only).
3. **Upload (A3 must produce it).**
   - Cell-level h5ad per approved source context: Replogle/Nadig K562, Orion HCT116 and HEK293T, Replogle RPE1, Nadig Jurkat and HepG2, plus vcc2025 H1 if QC passes. The pseudobulk npz contract is **not** enough, because STATE consumes cells.
   - Each file:
     - obs `target_gene` (symbol, VCC panel naming), `cell_type` = context id, `batch_var`, control `non-targeting`, all categorical;
     - X = log1p(counts × 1e4 / total) with a **fixed `target_sum`** for every file, not `preprocess_train`'s per-file median;
     - `uns['log1p']` set;
     - var = exactly `gene_names.csv` order (18,533), with a separate `detected` mask file;
     - cells capped per (context, target) with a recorded seed.
   - Plus the VCC context A/B/C control h5ads (about 0.66 GB total) for inference templates and context embedding. Expected upload 5-10 GB (ESTIMATE, scaled from the official ~400k-cell 6.69 GB set).
   - Plus TOMLs generated from A4's sealed split manifest (with its SHA-256), our wrapper scripts, and the lock.
4. **Run.** One fresh `output_dir` per run (avoids the resume trap). Fixed `max_steps`, `train_seed` in {42, 7}, a few-shot val split from source contexts, and `final.ckpt` only. Log the resolved config, `metrics.csv`, and the sha256 of every input.
5. **Bring back (small).**
   - Do not download cell-level predictions. On the cloud, reduce `infer` outputs to pseudobulk per (context, target): average expm1 per cell, then convert to A3-contract `lfc` and `dcpm` against predicted controls.
   - Write `A1_state/pb/<run>/<context>.npz`, about 22 MB per context × 300 targets, plus logs, configs and SHA256SUMS. Optionally keep a weights-only checkpoint (≈0.65 GB) in cloud storage.
6. **Gate.** Hand the results to A4 for the sealed comparison against linear. The adoption rule follows the brief: hard gates, ≥10% better MSE proxy, and ≥ +0.05 centred cosine over linear.

## 9. Risks

1. **Licence.** Commercial-sponsor or prize ambiguity, plus the disclosure request versus the user's no-description rule (§2).
2. **Checkpoint reload defect** in `infer`/resume (0.11.1 and main) under torch ≥2.6. Use the env workaround; never load third-party checkpoints or pickles with it.
3. **Checkpoint selection leakage.** `best.ckpt` is chosen by `val_loss`, and val falls back to the test split when none is defined. **Stale `final.ckpt` after resume.** Mitigation: fixed-step `final.ckpt` and fresh run directories.
4. **Unseen-target behaviour.**
   - The one-hot map includes every perturbation found in any file, test files included.
   - A target with zero training cells keeps an untrained one-hot column. The prediction is then arbitrary, not "no effect" (ESTIMATE from code).
   - `infer` maps labels missing from the map to the control vector with only a print.
   - Both must be counted and logged (R2). This directly collides with the A4 rule "test targets are never training labels in any context" (§10, Q6).
5. **Gene axis.** `predict` outputs have positional var names, so re-attach `var_dims.pkl['gene_names']`. `predict` also clips to [0, 14]. Use `infer` for production and assert var order equals `gene_names.csv`.
6. **Normalisation.** `preprocess_train` uses a per-file median `target_sum` (scales differ between files), fully loads the h5ad, and densifies `X_hvg`. This violates CLAUDE.md R5 at scale, so do our own streamed normalisation.
7. **Learnability unknown.** The smoke test shows no perturbation signal within budget, and the tutorial itself says STATE "was not designed specifically" for transcriptome-wide or unseen-perturbation prediction. The GPU spend may yield nothing better than linear; the brief's rule handles that.
8. **Determinism on GPU** is UNVERIFIED, so run 2 seeds and report the spread.
9. **Pickles.** STATE writes pickle-based artifacts (`var_dims.pkl`, `*.torch`, `.ckpt`). Keep them as run artifacts only, never as pipeline intermediates (CLAUDE.md R5).
10. **Supply chain.** Dependencies float upstream and the PyPI wheel has no provenance attestation. Use the hash lock.
11. **Memory and shared host.** The CPU probe peaked at 5.7 GiB with 2.5k cells. Nothing realistic can run locally under the 6 GiB rule.

## 10. Open questions (for the human / Coordinator)

1. Is the user participating as a private individual, with no employer or commercial sponsor involved? (Licence §1.3/§1.4)
2. Prize money versus "Non-Commercial Purpose": accept based on Arc's VCC tutorial, or check the VCC 2026 rules or legal@arcinstitute.org first?
3. Disclosure: Arc asks STATE users to mention STATE in the model description. Will the user allow `-d` (or another disclosure route) for a STATE-based entry, overriding the standing "never `-d`" preference?
4. Which of Colab Pro/Pro+, a cloud GPU account, or an HPC allocation is available, and with what budget?
5. Approve or deny the large official download of the VCC-2025 support set (6.69 GB, includes `ESM2_pert_features.pt`), needed only if we want feature-based perturbation encoding.
6. A4/Coordinator: for STATE, source-context cells of a test target *are* training labels; that is the only way STATE "uses them as inputs". Confirm the sealed-eval rule means "no held-out-*context* perturbed cells in train". Excluding test targets everywhere leaves their one-hot columns untrained and makes STATE meaningless for them.
7. Version: PyPI 0.11.1 (recommended) or main `9bbfe78` (0.11.3, raw-count input)?

## Files

- `STATE_AUDIT.md`, `smoke_report.json`, `SHA256SUMS.txt` (covers every file in `A1_state/`).
- `fetched/` holds the official texts (untrusted data; read with plain tools or `python3 -I`), with its own `fetched/SHA256SUMS`.
- `smoke_artifacts/` holds scripts, TOMLs, locks, `wheel_sizes.json` and `results/` (timings, verify and determinism JSON, resolved configs).
- Sandbox: `/home/user/vcc_state_sandbox/` (venv, synthetic data, smoke runs; probe checkpoints deleted).
