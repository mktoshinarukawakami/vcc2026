# 0.2 Sprint — Multi-agent Round 2 brief (read first) — 2026-10-17

Goal (user, 2026-10-17): validation Overall > 0.20 (needs +0.050566 over Safe). Requires a new cross-context
response-direction model, not incremental tuning. Stage 1 changes ONLY the PB direction generator (target MSE);
Stage 2 (only if Stage 1 proceeds) changes ONLY the CPM direction generator (target REACH/FID).
Target scenario (pre-registered by the user): MSE <= 0.75, REACH >= 0.22, FID >= 0.515, PDS >= 0.81 -> Overall ~0.203.

## Frozen Safe (never changed)
production-valcheck-v1, Overall 0.149434 (PDS 0.818242, MSE 0.919140, NMAE 0.953395, FID 0.504858, REACH 0.136674,
JAC 0.030873). Worktree /home/user/vcc_mock_rehearsal at git 2745444, cache data/interim/production_cache/mock_def_full,
resolved spec b99746de…. Evidence: reports/multi_agent/round1/evidence_pack/production-valcheck-v1/. Forbidden on Safe:
code/config/D/seed/m changes, artifact overwrite, cache sharing, challenger dependencies. Challengers live in a
separate worktree, cache and output (created later by the Coordinator, not in this phase).

## Candidates and order
1. state_pb_v1 (primary) — STATE (official ArcInstitute/state only) PB deltas into the Safe dual-moment emitter.
2. linear_tensor_pb_v1 (mandatory baseline) — ridge / reduced-rank / masked tensor factorisation.
3. state_cpm_direction_v1 / linear_cpm_direction_v1 (Stage 2, conditional).
4. MORPH transfer model (optional third line, research only).
STATE and linear are compared on the SAME sealed evaluation. STATE is chosen only if all hard gates PASS AND median
MSE proxy >= 10 % better than linear AND centered cosine >= +0.05 over linear AND resources fit AND Red Team critical
issues = 0. Otherwise linear. Complexity is never a reason to adopt STATE.

## Hardware (hardware_preflight.json)
No NVIDIA GPU / CUDA (Intel integrated graphics only), 16 CPU cores, 25 GB RAM (+48 GB swap), ~467 GB free disk,
data/ ~400 GB (over the CLAUDE.md 200 GB line: do not add large data). PyTorch not installed in project venvs.
=> no local STATE training; linear first; STATE -> cloud/HPC plan; a CPU-only STATE smoke test is allowed.

## Roles and file ownership (write ONLY inside your own directory; everything else read-only)
| id | role | own directory (under this round dir) |
|---|---|---|
| A1 | STATE Engineer | A1_state/ (+ sandbox venv /home/user/vcc_state_sandbox/, A1 only) |
| A2 | Linear/Tensor Modeler | A2_linear/ |
| A3 | Data Adapter & Provenance | A3_data/ |
| A4 | Sealed Validation | A4_sealed/ |
| A5 | Production Integration | A5_integration/ |
| A6 | Red Team | A6_redteam/ |
| Coordinator | synthesis, gates, plan.yaml, approvals | round root |
Initial analyses are independent (do not coordinate; read only files the Coordinator points to).

## Shared data contract (A3 produces; A2/A4 code against it before it exists)
`A3_data/pb/<context_id>.npz` per source context, plus `A3_data/source_registry.yaml` and `A3_data/SHA256SUMS.txt`:
- `targets` (str[n_t], gene symbols), `genes` (str[18533], exactly the order of
  /home/user/vcc/data/external/vcc_2026_controls/gene_names.csv without its header), 
- `lfc` (float32[n_t,18533]) = log2((CPM_target + 1) / (CPM_ntc + 1)) on the pseudobulk, `dcpm` (float32[n_t,18533]) =
  CPM_target - CPM_ntc, `ctrl_cpm` (float32[18533]) NTC mean CPM, `detected` (bool[18533]) gene present in the source,
  `n_cells` (int[n_t]); NaN only where `detected` is False (and recorded).
- registry fields per context: dataset id, cell line, assay, file path + SHA-256 of the input, provenance/QC status
  (incl. the R3 KD check), allowed role (training / evaluation), exclusions.
Allowed sources: Replogle/Nadig K562, Orion HCT116, Orion HEK293T, Replogle RPE1 essential, Nadig Jurkat/HepG2, vcc2025
H1 (only if provenance/QC PASS). FORBIDDEN without new human approval: CD4 (Marson GSE314342), VIP K562, any hidden VCC
perturbation truth, KOLF (separate track).

## Sealed evaluation (A4 fixes BEFORE any model result exists)
- Folds = entire context hold-out: F1 K562-like, F2 HCT116, F3 HEK293T, F4 RPE1 (if available).
- Target-block hold-out: shared targets split by a fixed hash (sha256 of the symbol) into train/val/test. Test targets
  are never training labels in any context (they may be model INPUTS through source contexts, as in VCC). No guide
  leakage; no held-out-context cells in training; held-out-context CONTROL data may be used for the context embedding.
- Metrics vs a Safe-analog reference: centered cosine (subtract the across-target mean response per context first),
  strong-response-quartile cosine, top-100 sign agreement, pseudobulk MSE proxy (energy-weighted), same-target
  retrieval, PDS-like retrieval; NaN/Inf count; gene-axis/mask exactness; leakage count.
- Hard gates (vs Safe-analog, in >= 3/4 folds): centered cosine >= +0.15; strong-quartile cosine >= +0.20; top-100
  sign >= +0.05; MSE proxy >= 20 % lower; same-target retrieval not worse; PDS-like not worse by > 0.01; NaN/Inf 0;
  axis/mask exact; leakage 0. Both STATE and linear FAIL -> the 0.2-sprint PB route stops.
- Blend alpha in {0.25, 0.5, 0.75, 1.0} for D_pb = (1-alpha) D_safe + alpha D_new is chosen on sealed folds only
  (energy-weighted MSE proxy, centered cosine, PDS-like retrieval, strong quartile), then frozen in plan.yaml.
- The split manifest + its SHA-256 are written before any model is evaluated; nobody may change it afterwards.

## Allowed now / forbidden without new human approval
Allowed: hardware audit, licence audit, STATE smoke test (100-500 steps, small/synthetic data, CPU), linear model
development, sealed lightweight pseudobulk evaluation, plan.yaml draft.
Forbidden: full STATE training, large external downloads (STATE checkpoints/pretrained weights included; package
installs for the smoke test are OK in the sandbox if < ~3 GB total — report the size), full render, prep, submit, any
Safe change, git commits, edits outside your directory, the validation leaderboard as a training/tuning signal.

## Resource rule (25 GB RAM shared by everyone)
Run any job expected above ~1 GB RSS as
`systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- <cmd>` (A3 may use 10G for data extraction).
Never full-load large parquet/h5ad (CLAUDE.md R5): stream by row groups / columns / backed mode.
Label every claim VERIFIED / UNVERIFIED / ESTIMATE; never invent numbers.
